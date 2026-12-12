import argparse
from pathlib import Path

import polars as pl
from pyreqwest.client import SyncClientBuilder
from pyreqwest.exceptions import RequestError

from sar_toolbox.nisar.config import (
    NISAR_DOWNLOAD_WORKERS,
    NISAR_GRANULE_CSV_PATH,
    NISAR_H5_PATH,
)
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.variables import (
    EARTHDATA_TOKEN,
)

# RequestError: connection, timeout, or other network failure from pyreqwest
# RuntimeError: non-200 status or size mismatch (raised in download_scene)
# OSError: couldn't write the file to disk
DOWNLOAD_ERRORS = (RequestError, RuntimeError, OSError)


def read_df(granule_csv: str):
    # Use path as given, look in NISAR_GRANULE_CSV_PATH otherwise
    granule_path = Path(granule_csv)
    if not granule_path.exists():
        granule_path = NISAR_GRANULE_CSV_PATH / granule_path
    return pl.read_csv(granule_path)


def download_scene(client, granule_name: str, download_url: str) -> Path:
    outfile_path = Path(NISAR_H5_PATH) / f"{granule_name}.h5"
    outfile_path.parent.mkdir(parents=True, exist_ok=True)

    if outfile_path.exists():
        print(f"    Skipping {granule_name} (already exists)")
        return outfile_path

    # Define path for partial file
    part = outfile_path.with_suffix(".h5.part")
    req = client.get(download_url).bearer_auth(EARTHDATA_TOKEN).build_streamed()

    with req as resp:
        if resp.status != 200:
            raise RuntimeError(f"{resp.status} for {granule_name}")
        expected = int(resp.get_header("content-length") or 0)

        reader = resp.body_reader
        with open(part, "wb") as f:
            while (chunk := reader.read(1 << 20)) is not None:
                f.write(chunk)

    if expected and part.stat().st_size != expected:
        part.unlink()
        raise RuntimeError(f"size mismatch for {granule_name}")

    part.replace(outfile_path)
    return outfile_path


def download_one(granule_name: str, download_url: str) -> Path:
    """One granule, with its own HTTP client: what each worker process runs."""
    with SyncClientBuilder().build() as client:
        return download_scene(client, granule_name, download_url)


def download_scenes(
    granules: pl.DataFrame, workers: int = NISAR_DOWNLOAD_WORKERS
) -> list[Path]:
    """
    Download each granule's .h5 (from its URL column) to NISAR_H5_PATH, skipping those already there, up to
    `workers` at a time with a progress bar. Returns the path of every requested .h5 now on disk, in the order
    requested; failed downloads are left out (and listed at the end of the printed output).
    """
    if not EARTHDATA_TOKEN:
        raise RuntimeError("EARTHDATA_TOKEN is not set; add it to .env")

    # Ensure no duplicates are included
    scene_ids = granules.unique(
        subset="Granule Name", keep="first", maintain_order=True
    ).select("Granule Name", "URL")

    # Check for any scenes already downloaded, to avoid re-downloading
    existing_downloads = {p.stem for p in NISAR_H5_PATH.glob("*.h5")}
    pending_downloads = scene_ids.filter(
        ~pl.col("Granule Name").is_in(existing_downloads)
    )

    skipped = scene_ids.height - pending_downloads.height
    print(
        f"{scene_ids.height} scenes requested, {skipped} already on disk, {pending_downloads.height} to download"
    )

    _, failures = run_parallel(
        download_one,
        {
            granule_name: (granule_name, (granule_name, url))
            for granule_name, url in pending_downloads.iter_rows()
        },
        workers,
        DOWNLOAD_ERRORS,
        unit="granule",
    )

    print(
        f"\nDone. {pending_downloads.height - len(failures)} downloaded, {len(failures)} failed."
    )
    for granule_name, err in failures:
        print(f"  {granule_name}: {err}")

    failed = {granule_name for granule_name, _ in failures}
    return [
        NISAR_H5_PATH / f"{granule_name}.h5"
        for granule_name in scene_ids["Granule Name"]
        if granule_name not in failed
    ]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download NISAR Scenes from ASF based on the granule names listed in specified csv."
    )

    parser.add_argument(
        "--granule-file",
        "--gf",
        "--granule_file",
        dest="granule_file",
        required=True,
        help=(
            "CSV listing the granules to download; a bare filename is looked up in data/nisar_granule_files/."
        ),
    )
    parser.add_argument(
        "--granule",
        nargs="+",
        help="Only download these granule names from the CSV.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=NISAR_DOWNLOAD_WORKERS,
        help=f"Granules downloaded in parallel (default: {NISAR_DOWNLOAD_WORKERS}). Whole files share bandwidth, "
        "so more gain little, and each needs ~6 GB of disk while it downloads.",
    )
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be at least 1")

    granules = read_df(args.granule_file)
    if args.granule:
        granules = granules.filter(pl.col("Granule Name").is_in(args.granule))
        missing = set(args.granule) - set(granules["Granule Name"])
        if missing:
            print(f"Not in CSV: {', '.join(sorted(missing))}")
    download_scenes(granules, workers=args.workers)


if __name__ == "__main__":
    main()
