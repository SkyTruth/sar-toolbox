import argparse
import io
import json
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
from pathlib import Path

import polars as pl
from pyreqwest.exceptions import RequestError
from tqdm import tqdm

from sar_toolbox.processing.speckle import add_speckle_arguments
from sar_toolbox.providers.cdse import (
    CDSE_MAX_DOWNLOADS,
    CdseAuth,
    cdse_client,
)
from sar_toolbox.s1wv.config import (
    S1WV_GEOTIFF_PATH,
    S1WV_SAFE_PATH,
    S1WV_VIGNETTE_SIZE_MB,
)
from sar_toolbox.s1wv.convert import (
    convert_vignette_to_geotiff,
    output_path,
)
from sar_toolbox.s1wv.download import (
    download_vignette,
    product_dir,
    resolve_vignette,
)
from sar_toolbox.s1wv.search import search_vignettes
from sar_toolbox.utils.dry_run import add_dry_run_argument, download_text, print_dry_run
from sar_toolbox.utils.geometry import epsg_crs
from sar_toolbox.utils.variables import (
    SEARCH_AOIS,
    SPECKLE_WINDOW,
)


def process_vignette(
    row: dict,
    tokens: dict,
    args: argparse.Namespace,
) -> tuple[Path | None, str | None, str]:
    """
    Download (if needed), then convert one vignette. Runs in a worker process, so its printed output is
    captured and returned with the GeoTIFF written and the error (None if it succeeded).
    """
    output = io.StringIO()
    # Workers reuse the main process's login and only ever refresh it, so CDSE sees one login per run
    auth = CdseAuth.from_state(tokens)
    with redirect_stdout(output), cdse_client() as client:
        try:
            # Already converted: skip the ~100 MB download (the SLC is usually deleted after converting)
            tiff_name = resolve_vignette(client, auth, row)
            out_path = output_path(tiff_name, args.out_dir, args.speckle, args.crs)
            if out_path.exists() and not args.overwrite:
                print(f"    Skipping {out_path.name} (already exists)")
                return out_path, None, output.getvalue()

            tiff = download_vignette(client, auth, row)  # skips files already on disk
            tif = convert_vignette_to_geotiff(
                tiff,
                remove_slc=not args.keep_slc,
                out_dir=args.out_dir,
                overwrite=args.overwrite,
                dst_crs=args.crs,
                speckle=args.speckle,
            )

        # Same failure types the standalone batch loops catch, so one bad vignette doesn't stop the run
        except (RequestError, RuntimeError, OSError, ValueError, ET.ParseError) as exc:
            return None, str(exc), output.getvalue()
    return tif, None, output.getvalue()


def report_dry_run(vignettes: pl.DataFrame, args: argparse.Namespace) -> None:
    """
    What a run would do with these online vignettes (one search row each). A vignette's file name is only known
    once a run has looked it up (that needs a login; the answer is cached in its product folder), so a vignette
    not looked up yet counts as a download.
    """
    download, on_disk, converted = 0, 0, 0
    for row in vignettes.iter_rows(named=True):
        cache = (
            product_dir(row["Granule Name"]) / f"vignette_{row['Vignette']:03d}.json"
        )
        tiff = json.loads(cache.read_text())["file"] if cache.exists() else None
        if (
            tiff
            and output_path(tiff, args.out_dir, args.speckle, args.crs).exists()
            and not args.overwrite
        ):
            converted += 1
        elif (
            tiff and (product_dir(row["Granule Name"]) / "measurement" / tiff).exists()
        ):
            on_disk += 1
        else:
            download += 1
    lines = {
        "Download": download_text(
            download,
            download * S1WV_VIGNETTE_SIZE_MB,
            f"measurement files (~{S1WV_VIGNETTE_SIZE_MB} MB each)",
            approx=True,
        )
    }
    if on_disk:
        lines["Already on disk"] = (
            f"{on_disk} measurement files in {S1WV_SAFE_PATH} (used instead)"
        )
    if converted:
        lines["Already converted"] = f"{converted} GeoTIFFs (skipped)"
    print_dry_run(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Search, download and convert Sentinel-1 WV vignettes for a saved AOI in one run, as "
        "GRD-like DN (the values Cerulean's model reads from IW GRDH)."
    )
    parser.add_argument(
        "--aoi",
        required=True,
        choices=sorted(SEARCH_AOIS),
        help="Named AOI from SEARCH_AOIS in sar_toolbox/utils/variables.py.",
    )
    parser.add_argument(
        "--sd", "--start", dest="start", required=True, help="Start Date: YYYY-MM-DD"
    )
    parser.add_argument(
        "--ed",
        "--end",
        dest="end",
        required=True,
        help="End Date: YYYY-MM-DD (inclusive)",
    )
    parser.add_argument(
        "--keep-slc",
        action="store_true",
        help="Keep each downloaded measurement .tiff (~105 MB) after converting (default: delete). "
        "The small annotation/calibration XMLs are always kept.",
    )
    parser.add_argument(
        "--out-dir",
        "--outpath",
        dest="out_dir",
        default=S1WV_GEOTIFF_PATH,
        help=f"Folder to write GeoTIFFs to; created if missing. Defaults to {S1WV_GEOTIFF_PATH}.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Reconvert even if the GeoTIFF already exists (downloads the measurement file again if deleted).",
    )
    parser.add_argument(
        "--crs",
        type=epsg_crs,
        help="Output CRS as an EPSG code, e.g. EPSG:4326 or EPSG:3857 (default: the vignette's UTM zone).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=CDSE_MAX_DOWNLOADS,
        help=f"Vignettes processed in parallel (default: {CDSE_MAX_DOWNLOADS}). CDSE allows "
        f"{CDSE_MAX_DOWNLOADS} concurrent downloads per user, so more doesn't help.",
    )
    add_speckle_arguments(parser, SPECKLE_WINDOW)
    add_dry_run_argument(parser, "vignettes")
    args = parser.parse_args()
    if not 1 <= args.workers <= CDSE_MAX_DOWNLOADS:
        parser.error(
            f"--workers must be between 1 and {CDSE_MAX_DOWNLOADS} (CDSE's per-user download limit)"
        )

    granules = search_vignettes(
        bbox=SEARCH_AOIS[args.aoi]["bbox"],
        start=args.start,
        end=args.end,
        location=args.aoi,
    )
    vignettes = granules.unique(
        subset=["Granule Name", "Vignette"], keep="first", maintain_order=True
    )
    offline = vignettes.filter(~pl.col("Online"))
    vignettes = vignettes.filter(pl.col("Online"))
    print(
        f"\n{vignettes.height} vignettes found for {args.aoi} (S1 WV SLC, {args.start} to {args.end})"
        + (
            f"; {offline.height} more in offline products are skipped"
            if offline.height
            else ""
        )
    )
    if args.dry_run:
        report_dry_run(vignettes, args)
        return
    if vignettes.is_empty():
        return

    # Log in once here (fails fast on bad credentials) and hand the tokens to the workers
    tokens = CdseAuth().state()

    # Vignettes run in parallel worker processes; each prints when it finishes,
    # above a progress bar of vignettes done (bar.write keeps the bar at the bottom)
    tifs: list[Path] = []
    failures: list[tuple[str, str]] = []
    with (
        ProcessPoolExecutor(max_workers=args.workers) as pool,
        tqdm(
            total=vignettes.height,
            desc=f"Vignettes ({args.workers} workers)",
            unit="vignette",
        ) as bar,
    ):
        futures = {
            pool.submit(
                process_vignette, row, tokens, args
            ): f"{row['Granule Name']} vignette {row['Vignette']}"
            for row in vignettes.iter_rows(named=True)
        }
        for future in as_completed(futures):
            label = futures[future]
            tif, error, output = future.result()
            bar.write(f"\n[{bar.n + 1}/{vignettes.height}] {label}")
            if output:
                bar.write(output.rstrip("\n"))
            if tif:
                tifs.append(tif)
            if error:
                bar.write(f"  FAILED: {error}")
                failures.append((label, error))
            bar.update()

    print(f"\nDone. {len(tifs)} GeoTIFFs written, {len(failures)} vignettes failed.")
    for label, err in failures:
        print(f"  {label}: {err}")


if __name__ == "__main__":
    main()
