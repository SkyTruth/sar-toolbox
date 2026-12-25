import argparse
import re
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import polars as pl
from shapely import wkt
from shapely.geometry import shape
from shapely.geometry.polygon import orient

from sar_toolbox.nisar.config import (
    NISAR_DATA_MATURITY,
    NISAR_DATASET,
    NISAR_DEFAULT_PROCESSING_LEVEL,
    NISAR_DOWNLOAD_WORKERS,
    NISAR_GEOTIFF_PATH,
    NISAR_GRANULE_CSV_PATH,
    NISAR_H5_PATH,
    NISAR_PROCESSING_INFO,
    NISAR_PROCESSING_LEVELS,
)
from sar_toolbox.nisar.download import download_scenes
from sar_toolbox.nisar.pipeline import (
    SCENE_ERRORS,
    ConvertOptions,
    read_remotely,
    scene_to_geotiffs,
)
from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.providers import asf
from sar_toolbox.providers.asf import (
    ASF_API_BASE,
    ASF_OUT,
)
from sar_toolbox.utils.geometry import unwrap_antimeridian
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.results import (
    AoiInput,
    BaseSearchResult,
    is_box,
    query_geometry,
    resolve_aoi,
)
from sar_toolbox.utils.variables import SEARCH_AOIS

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
    csv_folder = NISAR_GRANULE_CSV_PATH

    def acquisition_date(self) -> pl.Expr:
        # ASF's Start Time, e.g. 2026-09-29T00:45:42Z (its Acquisition Date column is empty for NISAR)
        return pl.col("Start Time").str.slice(0, 10).str.to_date("%Y-%m-%d")

    def csv_name(self, request_info: str) -> str:
        if self.aoi is None:
            return f"{self.dataset}{self.location_part}_from_ids_requestMade{request_info}.csv"
        return (
            f"{self.dataset}_{self.processing_level}{self.location_part}_granules_{self.start}-{self.end}"
            f"_requestMade{request_info}.csv"
        )

    def download(
        self,
        convert: bool = True,
        clip: bool = False,
        bbox: list[float] | None = None,
        frequency: str = "B",
        polarizations: list[str] | None = None,
        db: bool = False,
        speckle: SpeckleFilter | None = None,
        crs: str | None = None,
        out_dir: Path | str = NISAR_GEOTIFF_PATH,
        overwrite: bool = False,
        keep_source: bool = False,
        workers: int = NISAR_DOWNLOAD_WORKERS,
    ) -> "SearchResult":
        """
        Get the result's granules as GeoTIFFs, as nisar-access does, up to `workers` at a time with a progress
        bar; needs EARTHDATA_TOKEN.
        - convert: True (default) writes one GeoTIFF per polarization of frequency ("B", the default: lower
          resolution, much smaller; or "A"), optionally in dB, with a speckle filter (both GSLC/GCOV only) and in
          crs (default: the granule's own), to out_dir. False downloads each granule's whole .h5 (several GB)
          instead.
        - polarizations: e.g. ["HHHH", "HVHV"] (GCOV) or ["HH", "HV"] (GSLC); None: each product's default.
        - clip: crop the GeoTIFFs to the AOI (or to bbox, [min_lon, min_lat, max_lon, max_lat], which a result
          from from_ids needs). A small enough read (see pipeline.read_remotely) comes straight from the .h5 at
          ASF, so only those bands of that area are downloaded; otherwise the whole .h5 is downloaded and cropped.
        - keep_source: keep a downloaded .h5 after converting (default: delete it).
        - overwrite: reconvert GeoTIFFs that already exist (default: keep them, and skip the .h5 if none is needed).
        Returns a new result whose .scenes has one column per polarization (e.g. "HHHH GeoTIFF"; with
        convert=False, "File") holding each granule's file (empty if it failed); .geotiffs (or .files) lists them.
        """
        if not convert:
            if clip:
                raise ValueError(
                    "clip=True needs convert=True: clipping reads just the AOI and converts it to a GeoTIFF; "
                    "original files are only downloaded whole"
                )
            return self._download_originals(workers)
        if workers < 1:
            raise ValueError("workers must be at least 1")
        asf.check_earthdata_token()
        crop_bbox = self.clip_bbox(clip, bbox)
        options = ConvertOptions(
            frequency=frequency.upper(),
            polarizations=tuple(p.upper() for p in polarizations)
            if polarizations
            else None,
            db=db,
            speckle=speckle,
            crs=crs,
            out_dir=out_dir,
            overwrite=overwrite,
            keep_source=keep_source,
        )
        scenes = self.scenes.unique(
            subset="Granule Name", keep="first", maintain_order=True
        )

        def band_name(product: str, pol: str | None) -> str:
            # None stands for the product's default polarization
            return pol or NISAR_PROCESSING_INFO[product]["default_polarization"]

        tasks, reasons, columns = {}, {}, []
        for name, url in scenes.select("Granule Name", "URL").iter_rows():
            product = name.split("_")[3]
            remote, reason = read_remotely(
                product, options.frequency, len(options.bands), crop_bbox
            )
            reasons[product] = (remote, reason)
            tasks[name] = (name, (name, url, remote, crop_bbox, self.location, options))
            for pol in options.bands:
                column = f"{band_name(product, pol)} GeoTIFF"
                if column not in columns:
                    columns.append(column)
        if not tasks:
            return self._with_geotiffs({}, columns)
        for product, (remote, reason) in reasons.items():
            how = (
                "reading only the needed band(s) remotely"
                if remote
                else "downloading each whole .h5"
            )
            print(f"{self.dataset} {product}: {how} ({reason})")

        results, failures = run_parallel(
            scene_to_geotiffs, tasks, workers=workers, errors=SCENE_ERRORS
        )
        tifs = {
            (name,): {
                f"{band_name(name.split('_')[3], pol)} GeoTIFF": path
                for pol, path in res.items()
            }
            for name, res in results.items()
            if res
        }
        n_tifs = sum(len(t) for t in tifs.values())
        print(f"\nDone. {n_tifs} GeoTIFFs written, {len(failures)} granules failed.")
        for name, err in failures:
            print(f"  {name}: {err}")
        return self._with_geotiffs(tifs, columns)

    def _download_originals(self, workers: int) -> "SearchResult":
        """download(convert=False): each granule's whole .h5, as a "File" column."""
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
    data_maturity: str = NISAR_DATA_MATURITY,
    out: str = ASF_OUT,
    location: str | None = None,
) -> SearchResult:
    """
    Search ASF for NISAR granules intersecting aoi (a SEARCH_AOIS name, a bbox string or tuple, or a shapely
    geometry in lon/lat) and print a summary. location labels the result (and the name of a CSV saved with
    save_csv); it defaults to the AOI's name, if given by name. ASF's CSV has no NISAR footprints, so they come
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

    print_summary(df)

    return SearchResult(
        scenes=df,
        aoi=geom,
        start=start,
        end=end,
        location=location,
        n_found=df.height,
        dataset=dataset,
        processing_level=processing_level,
        data_maturity=data_maturity,
    )


def from_ids(names: list[str], url_base: str = ASF_API_BASE) -> SearchResult:
    """
    The NISAR granules with these names (a file name or URL containing one also works), from ASF, oldest first:
    the same columns as from_aoi, footprints included. Product types are those from_aoi offers
    (NISAR_PROCESSING_LEVELS), of any release (no data maturity filter, since the name already says which).
    Names ASF doesn't have are listed. Returns a SearchResult with no AOI.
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

    result = from_aoi(
        dataset=args.dataset,
        processing_level=args.processing_level,
        data_maturity=args.data_maturity,
        aoi=args.aoi or args.bbox,
        start=args.start,
        end=args.end,
        out=args.out,
        location=args.location,
    )
    result.save_csv(request_date)


if __name__ == "__main__":
    main()
