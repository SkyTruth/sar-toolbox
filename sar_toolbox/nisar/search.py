import argparse
from dataclasses import dataclass
from datetime import UTC, datetime

from sar_toolbox.nisar.config import (
    NISAR_DATA_MATURITY,
    NISAR_DATASET,
    NISAR_DEFAULT_PROCESSING_LEVEL,
    NISAR_GRANULE_CSV_PATH,
)
from sar_toolbox.providers import asf
from sar_toolbox.providers.asf import (
    ASF_API_BASE,
    ASF_OUT,
)
from sar_toolbox.utils.results import BaseSearchResult, parse_bbox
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

    @property
    def label(self) -> str:
        return f"{self.dataset} {self.processing_level}"


def search(
    bbox: str,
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
    Search ASF for NISAR granules, save the results to NISAR_GRANULE_CSV_PATH and print a summary. Returns a
    SearchResult: the granules (.scenes) and the search's settings.
    """
    df = asf.search_granules(
        dataset=dataset,
        processing_level=processing_level,
        bbox=bbox,
        start=start,
        end=end,
        data_maturity=data_maturity,
        out=out,
        url_base=url_base,
    )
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
        bbox=parse_bbox(bbox),
        start=start,
        end=end,
        location=location,
        csv_path=csv_path,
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
    bbox = SEARCH_AOIS[args.aoi]["bbox"] if args.aoi else args.bbox
    location = args.location or args.aoi

    request_date = datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ")

    search(
        dataset=args.dataset,
        processing_level=args.processing_level,
        request_info=request_date,
        data_maturity=args.data_maturity,
        bbox=bbox,
        start=args.start,
        end=args.end,
        out=args.out,
        location=location,
    )


if __name__ == "__main__":
    main()
