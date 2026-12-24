import argparse
from datetime import UTC, datetime

import polars as pl
from shapely.geometry import shape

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
from sar_toolbox.utils.geometry import unwrap_antimeridian
from sar_toolbox.utils.variables import (
    REQUEST_DATE,
    SEARCH_AOIS,
)


def search_scenes(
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
) -> pl.DataFrame:
    """
    Search ASF for NISAR granules, save the results to NISAR_GRANULE_CSV_PATH and print a summary. ASF's CSV has
    no NISAR footprints, so they come from the same search as GeoJSON and are added as "Footprint WKT".
    """
    search = dict(
        dataset=dataset,
        processing_level=processing_level,
        bbox=bbox,
        start=start,
        end=end,
        data_maturity=data_maturity,
        url_base=url_base,
    )
    df = asf.search_granules(**search, out=out)
    footprints = pl.DataFrame(
        [
            {
                "Granule Name": f["properties"]["sceneName"],
                "Footprint WKT": unwrap_antimeridian(shape(f["geometry"])).wkt,
            }
            for f in asf.search_features(**search)
            if f.get("geometry")
        ],
        schema={"Granule Name": pl.String, "Footprint WKT": pl.String},
    ).unique("Granule Name")
    df = df.join(footprints, on="Granule Name", how="left", maintain_order="left")
    no_footprint = df.filter(pl.col("Footprint WKT").is_null()).height
    if no_footprint:
        print(f"{no_footprint} granules have no footprint from ASF")

    location_part = f"_{location}" if location is not None else ""
    NISAR_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    df.write_csv(
        NISAR_GRANULE_CSV_PATH
        / f"{dataset}_{processing_level}{location_part}_granules_{start}-{end}_requestMade{request_info}.{out}"
    )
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

    return df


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

    search_scenes(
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
