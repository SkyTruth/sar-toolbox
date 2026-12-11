import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import UTC, datetime

import h5py
import polars as pl
from tqdm import tqdm

from sar_toolbox.nisar.config import (
    NISAR_DATA_MATURITY,
    NISAR_DATASET,
    NISAR_DEFAULT_PROCESSING_LEVEL,
    NISAR_FREQUENCY_PRODUCTS,
    NISAR_FREQUENCY_SIZES_CSV,
    NISAR_GRANULE_CSV_PATH,
    NISAR_SIZE_WORKERS,
)
from sar_toolbox.nisar.convert import open_h5
from sar_toolbox.providers import asf
from sar_toolbox.providers.asf import (
    ASF_API_BASE,
    ASF_OUT,
)
from sar_toolbox.utils.variables import (
    EARTHDATA_TOKEN,
    REQUEST_DATE,
    SEARCH_AOIS,
)

FREQUENCY_SIZES_SCHEMA = {
    "Granule Name": pl.String,
    "Frequency": pl.String,
    "Size (MB)": pl.Float64,
}


def frequency_sizes_mb(url: str, processing_level: str) -> dict[str, float]:
    """
    Stored (compressed) size in MB of each frequency's layers in one NISAR .h5, e.g. {"A": 1667.3, "B": 104.8}:
    every polarization plus the ancillary layers. Reads only the file's metadata (~3 small requests), not the data.
    """
    sizes = {}
    with open_h5(url) as src:
        for name, group in src[f"/science/LSAR/{processing_level}/grids"].items():
            stored = []

            def add(_, obj, stored=stored):
                if isinstance(obj, h5py.Dataset):
                    stored.append(obj.id.get_storage_size())

            group.visititems(add)
            sizes[name.removeprefix("frequency")] = sum(stored) / 1e6
    return sizes


def add_frequency_sizes(
    df: pl.DataFrame,
    processing_level: str,
    frequency: str,
    workers: int = NISAR_SIZE_WORKERS,
) -> pl.DataFrame:
    """
    Make df's "Size (MB)" the size of one frequency's layers instead of the whole .h5, which moves to
    "File Size (MB)" (still what nisar-download fetches), with a "Frequency" column before them.

    Sizes are read from each granule's metadata in parallel worker processes (so call this from a script under
    `if __name__ == "__main__":`, or a notebook) and kept in NISAR_FREQUENCY_SIZES_CSV, so repeat searches skip
    granules already read. A granule without that frequency, or whose read failed, gets an empty size.
    """
    cache = (
        pl.read_csv(NISAR_FREQUENCY_SIZES_CSV, schema=FREQUENCY_SIZES_SCHEMA)
        if NISAR_FREQUENCY_SIZES_CSV.exists()
        else pl.DataFrame(schema=FREQUENCY_SIZES_SCHEMA)
    )
    todo = (
        df.filter(~pl.col("Granule Name").is_in(cache["Granule Name"].implode()))
        .select("Granule Name", "URL")
        .unique(maintain_order=True)
    )
    if todo.height:
        if not EARTHDATA_TOKEN:
            raise RuntimeError(
                "EARTHDATA_TOKEN is not set; add it to .env (frequency sizes are read from the .h5 files)"
            )
        rows, failed = [], []
        with ProcessPoolExecutor(max_workers=min(workers, todo.height)) as pool:
            futures = {
                pool.submit(frequency_sizes_mb, url, processing_level): name
                for name, url in todo.iter_rows()
            }
            for future in tqdm(
                as_completed(futures),
                total=len(futures),
                desc="Reading frequency sizes",
                unit="granule",
            ):
                name = futures[future]
                try:
                    sizes = future.result()
                except (RuntimeError, OSError, KeyError) as exc:
                    failed.append(f"{name}: {exc}")
                    continue
                # Both frequencies get a row, empty if the granule has none, so it isn't read again
                rows += [
                    {
                        "Granule Name": name,
                        "Frequency": f,
                        "Size (MB)": round(sizes[f], 2) if f in sizes else None,
                    }
                    for f in ("A", "B")
                ]
        for message in failed:
            print(f"Couldn't read frequency sizes for {message}")
        if rows:
            cache = pl.concat(
                [cache, pl.DataFrame(rows, schema=FREQUENCY_SIZES_SCHEMA)]
            )
            NISAR_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
            cache.write_csv(NISAR_FREQUENCY_SIZES_CSV)

    sizes = (
        cache.filter(pl.col("Frequency") == frequency)
        .unique(subset="Granule Name", keep="last")
        .select("Granule Name", pl.col("Size (MB)").alias("frequency_size_mb"))
    )
    columns = df.columns
    i = columns.index("Size (MB)")
    return (
        df.join(sizes, on="Granule Name", how="left", maintain_order="left")
        .with_columns(
            pl.lit(frequency).alias("Frequency"),
            pl.col("frequency_size_mb").alias("Size (MB)"),
            # ASF writes sizes as padded text, e.g. "   2013.27"
            pl.col("Size (MB)")
            .cast(pl.String)
            .str.strip_chars()
            .cast(pl.Float64)
            .alias("File Size (MB)"),
        )
        .select(
            *columns[:i], "Frequency", "Size (MB)", "File Size (MB)", *columns[i + 1 :]
        )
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
    frequency: str | None = None,
    workers: int = NISAR_SIZE_WORKERS,
) -> pl.DataFrame:
    """
    Search ASF for NISAR granules, save the results to NISAR_GRANULE_CSV_PATH and print a summary.
    With frequency ("A" or "B"), "Size (MB)" is that frequency's share of each .h5 and the whole file's size is
    kept as "File Size (MB)" (see add_frequency_sizes; workers is how many granules it reads at once).
    """
    if frequency is not None and processing_level not in NISAR_FREQUENCY_PRODUCTS:
        raise ValueError(
            f"{processing_level} has no frequency bands; frequency only applies to {', '.join(NISAR_FREQUENCY_PRODUCTS)}"
        )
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
    summary = [
        "Granule Name",
        # "Platform",
        "Processing Date",
        "Processing Level",
        "URL",
        "Size (MB)",
    ]
    frequency_part = ""
    if frequency is not None:
        df = add_frequency_sizes(df, processing_level, frequency, workers)
        summary.append("File Size (MB)")
        frequency_part = f"_freq{frequency}"
    location_part = f"_{location}" if location is not None else ""
    NISAR_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    df.write_csv(
        NISAR_GRANULE_CSV_PATH
        / f"{dataset}_{processing_level}{frequency_part}{location_part}_granules_{start}-{end}_requestMade{request_info}.{out}"
    )
    print(df.select(summary))
    if frequency is not None:
        sized = df.filter(pl.col("Size (MB)").is_not_null())
        print(
            f"Frequency {frequency}: {sized['Size (MB)'].sum() / 1e3:,.1f} GB across {sized.height} granules "
            f"(whole files: {sized['File Size (MB)'].sum() / 1e3:,.1f} GB)"
        )
        if missing := df.height - sized.height:
            # e.g. GUNW, which has frequency A only
            print(
                f"{missing} of {df.height} granules have no frequency {frequency} size: their .h5 has no "
                f"frequency{frequency} layers, or reading it failed (listed above)"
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
    parser.add_argument(
        "--frequency",
        "--freq",
        type=str.upper,
        choices=["A", "B"],
        default=None,
        help=(
            "Make Size (MB) the size of just this frequency's layers (A: higher resolution, larger; B: lower "
            "resolution, smaller), read from each .h5's metadata; the whole file's size moves to File Size (MB), "
            "which is still what nisar-download fetches. Adds _freqA/_freqB to the CSV name. Not for SME2. "
            "Default: whole-file sizes only, no reads."
        ),
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=NISAR_SIZE_WORKERS,
        help="With --frequency, granules whose sizes are read at once (default: %(default)s).",
    )

    args = parser.parse_args()
    if args.frequency and args.processing_level not in NISAR_FREQUENCY_PRODUCTS:
        parser.error(f"--frequency doesn't apply to {args.processing_level}")
    if args.workers < 1:
        parser.error("--workers must be at least 1")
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
        frequency=args.frequency,
        workers=args.workers,
    )


if __name__ == "__main__":
    main()
