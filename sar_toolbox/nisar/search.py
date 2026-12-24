import argparse
import re
from dataclasses import dataclass
from datetime import UTC, datetime

import polars as pl
from shapely import wkt
from shapely.geometry import shape
from shapely.geometry.polygon import orient

from sar_toolbox.nisar.config import (
    NISAR_DATA_MATURITY,
    NISAR_DATASET,
    NISAR_DEFAULT_PROCESSING_LEVEL,
    NISAR_DOWNLOAD_WORKERS,
    NISAR_GRANULE_CSV_PATH,
    NISAR_H5_PATH,
    NISAR_PROCESSING_LEVELS,
)
from sar_toolbox.nisar.download import download_scenes
from sar_toolbox.providers import asf
from sar_toolbox.providers.asf import (
    ASF_API_BASE,
    ASF_OUT,
)
from sar_toolbox.utils.geometry import unwrap_antimeridian
from sar_toolbox.utils.results import (
    AoiInput,
    BaseSearchResult,
    is_box,
    query_geometry,
    resolve_aoi,
)
from sar_toolbox.utils.variables import (
    REQUEST_DATE,
    SEARCH_AOIS,
)

# A NISAR granule name, e.g. NISAR_L2_PR_GCOV_033_057_A_175_2005_DHDH_A_20261016T045426_20261016T045500_P05023_N_F_
# J_001; the 4th field is the product type (GCOV)
GRANULE_RE = re.compile(r"NISAR_L\d_[A-Z]{2}_[A-Z0-9]{4}_\w+")
# Granule names per ASF request in from_ids, which keeps each request URL a few KB long
NAMES_PER_REQUEST = 20


def add_footprints(df: pl.DataFrame, features: list[dict]) -> pl.DataFrame:
    """
    ASF's CSV results with a "Footprint WKT" column from the same results as GeoJSON features (matched on the
    granule name), since ASF's CSV has no NISAR footprints, and "Ascending or Descending?" renamed to "Orbit
    Direction". Says how many granules have no footprint.
    """
    footprints = pl.DataFrame(
        [
            {
                "Granule Name": f["properties"]["sceneName"],
                "Footprint WKT": unwrap_antimeridian(shape(f["geometry"])).wkt,
            }
            for f in features
            if f.get("geometry")
        ],
        schema={"Granule Name": pl.String, "Footprint WKT": pl.String},
    ).unique("Granule Name")
    df = df.join(footprints, on="Granule Name", how="left", maintain_order="left")
    # Same name as the other sensors' tables (ASF calls it "Ascending or Descending?")
    if "Ascending or Descending?" in df.columns:
        df = df.rename({"Ascending or Descending?": "Orbit Direction"})
    no_footprint = df.filter(pl.col("Footprint WKT").is_null()).height
    if no_footprint:
        print(f"{no_footprint} granules have no footprint from ASF")
    return df


def print_summary(df: pl.DataFrame) -> None:
    """Print the main columns of every granule."""
    print(
        df.select(
            [
                "Granule Name",
                # "Platform",
                "Processing Date",
                "Processing Level",
                "URL",
                "Size (MB)",
            ]
        )
    )


@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class SearchResult(BaseSearchResult):
    """NISAR granules found by search or looked up by ID, with how they were found."""

    dataset: str
    processing_level: str  # e.g. GCOV or GSLC; from IDs, the product types found (e.g. "GCOV+GSLC" if mixed)
    data_maturity: (
        str | None
    )  # None for granules looked up by ID, which aren't limited to one release

    row_noun = "granules"

    def acquisition_date(self) -> pl.Expr:
        # ASF's Start Time, e.g. 2026-09-29T00:45:42Z (its Acquisition Date column is empty for NISAR)
        return pl.col("Start Time").str.slice(0, 10).str.to_date("%Y-%m-%d")

    def download(self, workers: int = NISAR_DOWNLOAD_WORKERS) -> "SearchResult":
        """
        Download every granule's whole .h5 (several GB each) to the data folder, up to `workers` at a time with a
        progress bar; needs EARTHDATA_TOKEN. Returns a new result whose .scenes has a "File" column with each
        granule's .h5 (already there or just downloaded; empty if it failed), and .files lists them.
        """
        downloaded = set(download_scenes(self.scenes, workers=workers))
        files = {}
        for name in self.scenes["Granule Name"]:
            path = NISAR_H5_PATH / f"{name}.h5"
            if path in downloaded:
                files[(name,)] = {"File": path}
        return self._with_files(files, ["File"])

    @property
    def label(self) -> str:
        return f"{self.dataset} {self.processing_level}"


def from_aoi(
    aoi: AoiInput,
    start: str,
    end: str,
    url_base: str = ASF_API_BASE,
    dataset: str = NISAR_DATASET,
    processing_level: str = NISAR_DEFAULT_PROCESSING_LEVEL,
    request_info: str = REQUEST_DATE,
    data_maturity: str = NISAR_DATA_MATURITY,
    out: str = ASF_OUT,
    location: str | None = None,
) -> SearchResult:
    """
    Search ASF for NISAR granules intersecting aoi (a SEARCH_AOIS name, a bbox string or tuple, or a shapely
    geometry in lon/lat), save the results to NISAR_GRANULE_CSV_PATH and print a summary. location labels the
    CSV's name (defaults to the AOI's name, if given by name). ASF's CSV has no NISAR footprints, so they come
    from the same search as GeoJSON and are added as "Footprint WKT". Returns a SearchResult: the granules
    (.scenes) and the search's settings.
    """
    geom, name = resolve_aoi(aoi)
    location = location or name
    # A rectangle goes as a bbox, as before; any other shape as counter-clockwise WKT, which ASF expects
    if is_box(geom):
        area = {"bbox": ",".join(f"{v}" for v in geom.bounds)}
    else:
        query = query_geometry(geom)
        if query.geom_type == "Polygon":
            query = orient(query, sign=1.0)
        area = {"bbox": None, "intersects_with": query.wkt}
    search = dict(
        dataset=dataset,
        processing_level=processing_level,
        **area,
        start=start,
        end=end,
        data_maturity=data_maturity,
        url_base=url_base,
    )
    df = add_footprints(
        asf.search_granules(**search, out=out), asf.search_features(**search)
    )
    if not is_box(geom):
        # A detailed AOI may have been sent as its hull or bbox: drop granules whose footprint misses the AOI
        df = df.filter(
            pl.col("Footprint WKT").map_elements(
                lambda w: w is not None and wkt.loads(w).intersects(geom),
                return_dtype=pl.Boolean,
            )
        )

    location_part = f"_{location}" if location is not None else ""
    NISAR_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    csv_path = (
        NISAR_GRANULE_CSV_PATH
        / f"{dataset}_{processing_level}{location_part}_granules_{start}-{end}_requestMade{request_info}.{out}"
    )
    df.write_csv(csv_path)
    print_summary(df)

    return SearchResult(
        scenes=df,
        aoi=geom,
        start=start,
        end=end,
        location=location,
        csv_path=csv_path,
        n_found=df.height,
        dataset=dataset,
        processing_level=processing_level,
        data_maturity=data_maturity,
    )


def from_ids(
    names: list[str],
    url_base: str = ASF_API_BASE,
    request_info: str = REQUEST_DATE,
    location: str | None = None,
) -> SearchResult:
    """
    The NISAR granules with these names (a file name or URL containing one also works), from ASF, oldest first:
    the same columns as from_aoi, footprints included. Product types are those from_aoi offers
    (NISAR_PROCESSING_LEVELS), of any release (no data maturity filter, since the name already says which).
    Names ASF doesn't have are listed. Also saved as a CSV in NISAR_GRANULE_CSV_PATH, which nisar.download can
    read; location labels its name. Returns a SearchResult with no AOI.
    """
    wanted, not_names = [], []
    for value in names:
        m = GRANULE_RE.search(value)
        if m is None:
            not_names.append(value)
        elif m.group(0) not in wanted:
            wanted.append(m.group(0))
    if not_names:
        raise ValueError(
            "these aren't NISAR granule names (like NISAR_L2_PR_GCOV_...): "
            + ", ".join(not_names)
        )
    if not wanted:
        raise ValueError("give at least one granule name")
    unsupported = [n for n in wanted if n.split("_")[3] not in NISAR_PROCESSING_LEVELS]
    if unsupported:
        raise ValueError(
            f"only {', '.join(NISAR_PROCESSING_LEVELS)} granules are supported (see the note on RSLC in "
            "nisar/config.py), not: " + ", ".join(unsupported)
        )

    parts, features = [], []
    for i in range(0, len(wanted), NAMES_PER_REQUEST):
        batch = wanted[i : i + NAMES_PER_REQUEST]
        parts.append(asf.granules_by_name(batch, url_base=url_base))
        features += asf.features_by_name(batch, url_base=url_base)
    df = add_footprints(pl.concat(parts, how="diagonal_relaxed"), features).sort(
        "Start Time"
    )

    location_part = f"_{location}" if location is not None else ""
    NISAR_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    csv_path = (
        NISAR_GRANULE_CSV_PATH
        / f"{NISAR_DATASET}{location_part}_from_ids_requestMade{request_info}.csv"
    )
    df.write_csv(csv_path)
    missing = [n for n in wanted if n not in set(df["Granule Name"])]
    if missing:
        print(
            f"{len(missing)} of {len(wanted)} names aren't at ASF: "
            + ", ".join(missing)
        )
    print_summary(df)
    # The product types found, in the order NISAR_PROCESSING_LEVELS lists them (e.g. "GCOV", or "GCOV+GSLC")
    found_levels = {n.split("_")[3] for n in df["Granule Name"]}
    return SearchResult._from_ids(
        df,
        csv_path=csv_path,
        dataset=NISAR_DATASET,
        processing_level="+".join(
            p for p in NISAR_PROCESSING_LEVELS if p in found_levels
        ),
        data_maturity=None,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Query ASF API to return csv file of scene granules."
    )
    parser.add_argument(
        "--dataset",
        default=NISAR_DATASET,
        help=("ASF Dataset Name. Currently anything other than NISAR will break."),
    )
    parser.add_argument(
        "--processing-level",
        default=NISAR_DEFAULT_PROCESSING_LEVEL,
        choices=NISAR_PROCESSING_LEVELS,
        help=(
            f"NISAR product type ({NISAR_DEFAULT_PROCESSING_LEVEL} default). GSLC = Geocoded Single Look Complex, level 2. GOFF = Geocoded Pixel Offsets, level 2. GCOV = Geocoded Polarimetric Covariance Matrix, level 2. GUNW = Geocoded Unwrapped Interferogram, level 2. SME2 = Soil Moisture, level 3."
        ),
    )
    parser.add_argument(
        "--data_maturity",
        default=NISAR_DATA_MATURITY,
        help=(
            "Calibration maturity; PROVISIONAL is only valid option right now. VALIDATED has no granules yet."
        ),
    )
    aoi_group = parser.add_mutually_exclusive_group(required=True)
    aoi_group.add_argument(
        "--bbox",
        help=("A bounding box defined as: 'min_lon,min_lat,max_lon,max_lat'"),
    )
    aoi_group.add_argument(
        "--aoi",
        choices=sorted(SEARCH_AOIS),
        help=(
            "Named AOI from SEARCH_AOIS in sar_toolbox/utils/variables.py; its bbox is used."
        ),
    )
    parser.add_argument(
        "--sd",
        "--start",
        "--s_date",
        dest="start",
        required=True,
        help=("Start Date: YYYY-MM-DD"),
    )
    parser.add_argument(
        "--ed",
        "--end",
        "--e_date",
        dest="end",
        required=True,
        help=("End Date: YYYY-MM-DD"),
    )
    parser.add_argument(
        "--out",
        default=ASF_OUT,
        help=(
            "ASF Output Format, how to preseve granule data. Anything other than csv will probably break"
        ),
    )
    parser.add_argument(
        "--location",
        default=None,
        help="Optional location label added to the output filename. Defaults to the --aoi name if given.",
    )

    args = parser.parse_args()

    request_date = datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ")

    from_aoi(
        dataset=args.dataset,
        processing_level=args.processing_level,
        request_info=request_date,
        data_maturity=args.data_maturity,
        aoi=args.aoi or args.bbox,
        start=args.start,
        end=args.end,
        out=args.out,
        location=args.location,
    )


if __name__ == "__main__":
    main()
