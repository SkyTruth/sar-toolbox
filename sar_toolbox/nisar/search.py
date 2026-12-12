import argparse
from dataclasses import dataclass
from datetime import UTC, datetime

import polars as pl
from shapely.geometry.polygon import orient

from sar_toolbox.nisar.config import (
    NISAR_DATA_MATURITY,
    NISAR_DATASET,
    NISAR_DEFAULT_PROCESSING_LEVEL,
    NISAR_DOWNLOAD_WORKERS,
    NISAR_GRANULE_CSV_PATH,
    NISAR_H5_PATH,
)
from sar_toolbox.nisar.download import download_scenes
from sar_toolbox.providers import asf
from sar_toolbox.providers.asf import (
    ASF_API_BASE,
    ASF_OUT,
)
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


@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class SearchResult(BaseSearchResult):
    """NISAR granules found by search, with the search that found them."""

    dataset: str
    processing_level: str  # e.g. GCOV or GSLC
    data_maturity: str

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


def search(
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
    CSV's name (defaults to the AOI's name, if given by name). Returns a SearchResult: the granules (.scenes) and
    the search's settings.
    """
    geom, name = resolve_aoi(aoi)
    location = location or name
    # A rectangle goes as a bbox, as before; any other shape as counter-clockwise WKT, which ASF expects. ASF's
    # CSV has no footprints, so a detailed AOI sent as its hull or bbox may list a few granules that miss it.
    if is_box(geom):
        area = {"bbox": ",".join(f"{v}" for v in geom.bounds)}
    else:
        query = query_geometry(geom)
        if query.geom_type == "Polygon":
            query = orient(query, sign=1.0)
        area = {"bbox": None, "intersects_with": query.wkt}
    df = asf.search_granules(
        dataset=dataset,
        processing_level=processing_level,
        **area,
        start=start,
        end=end,
        data_maturity=data_maturity,
        out=out,
        url_base=url_base,
    )
    # Same name as the other sensors' tables (ASF calls it "Ascending or Descending?")
    if "Ascending or Descending?" in df.columns:
        df = df.rename({"Ascending or Descending?": "Orbit Direction"})
    location_part = f"_{location}" if location is not None else ""
    NISAR_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    csv_path = (
        NISAR_GRANULE_CSV_PATH
        / f"{dataset}_{processing_level}{location_part}_granules_{start}-{end}_requestMade{request_info}.{out}"
    )
    df.write_csv(csv_path)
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
        choices=["GSLC", "GOFF", "GCOV", "GUNW", "SME2"],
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

    search(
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
