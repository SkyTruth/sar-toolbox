import argparse
from pathlib import Path

import polars as pl
from pyreqwest.client import SyncClientBuilder
from pyreqwest.exceptions import RequestError

from sar_toolbox.alos2.config import (
    ALOS2_DOWNLOAD_WORKERS,
    ALOS2_GRANULE_CSV_PATH,
    ALOS2_TIF_PATH,
)
from sar_toolbox.utils.parallel import run_parallel

# Granule CSV column holding each file's URL
URL_COLUMNS = {"HH": "URL", "HV": "HV URL", "MSK": "MSK URL"}
# RequestError: connection, timeout, or other network failure from pyreqwest
# RuntimeError: non-200 status or size mismatch (raised in download_scene)
# OSError: couldn't write the file to disk
DOWNLOAD_ERRORS = (RequestError, RuntimeError, OSError)


def read_df(granule_csv: str):
    # Use path as given, look in ALOS2_GRANULE_CSV_PATH otherwise
    granule_path = Path(granule_csv)
    if not granule_path.exists():
        granule_path = ALOS2_GRANULE_CSV_PATH / granule_path
    return pl.read_csv(granule_path)


def file_name(download_url: str) -> str:
    """e.g. ALOS2585563700-250327_WBDR2.2GUD_HH_SLP (no .tif)."""
    return download_url.rsplit("/", 1)[-1].removesuffix(".tif")


def download_scene(client, granule_name: str, download_url: str) -> Path:
    outfile_path = Path(ALOS2_TIF_PATH) / f"{granule_name}.tif"
    outfile_path.parent.mkdir(parents=True, exist_ok=True)

    if outfile_path.exists():
        print(f"    Skipping {granule_name} (already exists)")
        return outfile_path

    # Define path for partial file
    part = outfile_path.with_suffix(".tif.part")
    # JAXA's bucket is public, so no token is needed
    req = client.get(download_url).build_streamed()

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
    """One file, with its own HTTP client: what each worker process runs."""
    with SyncClientBuilder().build() as client:
        return download_scene(client, granule_name, download_url)


def download_scenes(
    granules: pl.DataFrame,
    polarizations: list[str] = ("HH", "HV"),
    mask: bool = False,
    workers: int = ALOS2_DOWNLOAD_WORKERS,
) -> list[Path]:
    """
    Download each scene's polarization files (HH-only scenes have no HV), plus its layover/shadow mask if mask,
    to ALOS2_TIF_PATH, skipping those already there, up to `workers` files at a time with a progress bar.
    Returns the path of every requested file now on disk, in the order requested; failed downloads are left out
    (and listed at the end of the printed output).
    """
    # Ensure no duplicates are included
    scenes = granules.unique(subset="Granule Name", keep="first", maintain_order=True)

    # One file per scene per polarization (HH-only scenes have no HV URL), plus the mask if asked for
    files = list(polarizations) + (["MSK"] if mask else [])
    downloads = [
        (file_name(row[URL_COLUMNS[f]]), row[URL_COLUMNS[f]])
        for row in scenes.iter_rows(named=True)
        for f in files
        if row[URL_COLUMNS[f]]
    ]

    # Check for any files already downloaded, to avoid re-downloading
    existing_downloads = {p.stem for p in ALOS2_TIF_PATH.glob("*.tif")}
    pending_downloads = [d for d in downloads if d[0] not in existing_downloads]

    skipped = len(downloads) - len(pending_downloads)
    print(
        f"{scenes.height} scenes / {len(downloads)} files requested, {skipped} already on disk, {len(pending_downloads)} to download"
    )

    _, failures = run_parallel(
        download_one,
        {name: (name, (name, url)) for name, url in pending_downloads},
        workers,
        DOWNLOAD_ERRORS,
        unit="file",
    )

    print(
        f"\nDone. {len(pending_downloads) - len(failures)} downloaded, {len(failures)} failed."
    )
    for granule_name, err in failures:
        print(f"  {granule_name}: {err}")

    failed = {granule_name for granule_name, _ in failures}
    return [
        ALOS2_TIF_PATH / f"{granule_name}.tif"
        for granule_name, _ in downloads
        if granule_name not in failed
    ]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download PALSAR-2 L2.2 GeoTIFFs from JAXA's S3 bucket based on the granules listed in specified csv."
    )

    parser.add_argument(
        "--granule-file",
        "--gf",
        "--granule_file",
        dest="granule_file",
        required=True,
        help=(
            "CSV listing the granules to download; a bare filename is looked up in data/alos2_granule_files/."
        ),
    )
    parser.add_argument(
        "--granule",
        nargs="+",
        help="Only download these granule names from the CSV.",
    )
    parser.add_argument(
        "--polarization",
        "--pol",
        nargs="+",
        default=["HH", "HV"],
        type=str.upper,
        choices=["HH", "HV"],
        help="Which polarizations to download (default: HH HV). HV is skipped for HH-only scenes.",
    )
    parser.add_argument(
        "--mask",
        action="store_true",
        help="Also download each scene's MSK (layover/shadow) file, needed for convert --mask.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=ALOS2_DOWNLOAD_WORKERS,
        help=f"Files downloaded in parallel (default: {ALOS2_DOWNLOAD_WORKERS}).",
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
    download_scenes(granules, args.polarization, args.mask, workers=args.workers)


if __name__ == "__main__":
    main()
