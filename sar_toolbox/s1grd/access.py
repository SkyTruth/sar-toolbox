"""
Search, then crop or download and convert Sentinel-1 GRD scenes, IW GRDH or EW GRDM (--mode iw or --mode ew), for
a saved AOI in one run.
"""

import argparse
import io
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
from pathlib import Path

import polars as pl
from pyreqwest.exceptions import RequestError
from tqdm import tqdm

from sar_toolbox.processing.speckle import add_speckle_arguments
from sar_toolbox.providers import cdse
from sar_toolbox.providers.cdse import CDSE_MAX_DOWNLOADS, CdseAuth, cdse_client
from sar_toolbox.s1grd.annotation import measurement_polarization
from sar_toolbox.s1grd.config import (
    MODES,
    S1_GRD_GEOTIFF_PATH,
    S1_GRD_SAFE_PATH,
    mode_settings,
)
from sar_toolbox.s1grd.convert import (
    add_quantity_arguments,
    convert_scene_to_geotiff,
    output_path,
)
from sar_toolbox.s1grd.download import (
    add_polarization_argument,
    download_sidecars,
    measurement_files,
    measurement_url,
    pick_polarizations,
    product_dir,
)
from sar_toolbox.s1grd.search import add_mode_argument, search_scenes
from sar_toolbox.utils.dry_run import add_dry_run_argument, download_text, print_dry_run
from sar_toolbox.utils.geometry import crop_pixels, epsg_crs
from sar_toolbox.utils.variables import SEARCH_AOIS, SPECKLE_WINDOW


def process_scene(
    row: dict,
    tokens: dict,
    remote: bool,
    crop_bbox: list[float] | None,
    args: argparse.Namespace,
) -> tuple[list[Path], str | None, str]:
    """
    Read (remote) or download, then convert one scene's polarizations. Runs in a worker process, so its printed
    output is captured and returned with the GeoTIFFs written and the error (None if it succeeded).
    """
    tifs: list[Path] = []
    output = io.StringIO()
    # Workers reuse the main process's login and only ever refresh it, so CDSE sees one login per run
    auth = CdseAuth.from_state(tokens)
    name = row["Granule Name"]
    with redirect_stdout(output), cdse_client() as client:
        try:
            cdse.check_online(client, name, row["Product Id"])
            used_local: list[Path] = []
            files = pick_polarizations(
                measurement_files(client, row), args.polarization
            )
            for pol, file in files.items():
                out_path = output_path(
                    name,
                    pol,
                    args.quantity,
                    args.db,
                    args.speckle,
                    args.crs,
                    args.aoi if crop_bbox else None,
                    args.out_dir,
                )
                if out_path.exists() and not args.overwrite:
                    # Already converted: skip the download (the source is usually deleted after converting)
                    print(f"    Skipping {out_path.name} (already exists)")
                    tifs.append(out_path)
                    continue
                download_sidecars(client, auth, row, file)
                local = product_dir(name) / "measurement" / file
                if remote and not local.exists():
                    source = measurement_url(row, file)
                else:
                    # Already on disk (e.g. from --keep-tiff) beats going remote
                    if not local.exists():
                        print(f"    Downloading {pol}: {file}")
                        cdse.download_node(
                            client,
                            auth,
                            row["Product Id"],
                            name,
                            ["measurement", file],
                            S1_GRD_SAFE_PATH,
                        )
                    used_local.append(local)
                    source = local
                tifs.append(
                    convert_scene_to_geotiff(
                        source,
                        quantity=args.quantity,
                        db=args.db,
                        bbox=crop_bbox,
                        aoi_name=args.aoi,
                        out_dir=args.out_dir,
                        overwrite=args.overwrite,
                        dst_crs=args.crs,
                        speckle=args.speckle,
                        auth=auth,
                    )
                )
            # Only reached if every polarization converted; the small XMLs are always kept
            if not args.keep_tiff:
                for path in used_local:
                    path.unlink()

        # Same failure types the standalone batch loops catch, so one bad scene doesn't stop the run
        except (RequestError, RuntimeError, OSError, ValueError, ET.ParseError) as exc:
            return tifs, str(exc), output.getvalue()
    return tifs, None, output.getvalue()


def report_dry_run(
    scenes: pl.DataFrame,
    remote: bool,
    crop_bbox: list[float] | None,
    args: argparse.Namespace,
) -> None:
    """
    What a run would do with each polarization of these online scenes (one search row each): skip it if its
    GeoTIFF exists, use a measurement file already on disk, or read it remotely or download it. A file's size
    is estimated as an equal share of the product's size (which also counts its small XMLs).
    """
    download, read_remotely, on_disk, converted, missing = [], 0, 0, 0, 0
    for row in scenes.iter_rows(named=True):
        name = row["Granule Name"]
        scene_pols = row["Polarization"].split("&")
        if args.polarization:
            missing += sum(p not in scene_pols for p in args.polarization)
        local_pols = {
            measurement_polarization(p.name)
            for p in (product_dir(name) / "measurement").glob("*.tiff")
        }
        for pol in scene_pols:
            if args.polarization and pol not in args.polarization:
                continue
            out_path = output_path(
                name,
                pol,
                args.quantity,
                args.db,
                args.speckle,
                args.crs,
                args.aoi if crop_bbox else None,
                args.out_dir,
            )
            if out_path.exists() and not args.overwrite:
                converted += 1
            elif pol in local_pols:
                on_disk += 1
            elif remote:
                read_remotely += 1
            else:
                download.append(row["Size MB"] / len(scene_pols))
    lines = {
        "Download": download_text(
            len(download), sum(download), "measurement files", approx=True
        )
    }
    if read_remotely:
        lines["Read remotely"] = (
            f"{read_remotely} measurement files (just the cropped area of each)"
        )
    if on_disk:
        lines["Already on disk"] = (
            f"{on_disk} measurement files in {S1_GRD_SAFE_PATH} (used instead)"
        )
    if converted:
        lines["Already converted"] = f"{converted} GeoTIFFs (skipped)"
    if missing:
        lines["Not in scene"] = f"{missing} requested polarizations (skipped)"
    print_dry_run(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Search, crop or download, and convert Sentinel-1 IW GRDH or EW GRDM scenes for a saved AOI in "
        "one run (noise-removed sigma0 by default)."
    )
    add_mode_argument(parser)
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
    add_polarization_argument(parser)
    add_quantity_arguments(parser)
    parser.add_argument(
        "--crop",
        action="store_true",
        help="Crop the GeoTIFFs to the AOI bbox, reading only that area from CDSE instead of downloading whole "
        "files (up to "
        + ", ".join(
            f"{s.remote_max_pixels / 1e6:g} Mpx for {m}" for m, s in MODES.items()
        )
        + ", per polarization); by default the whole scene is written.",
    )
    parser.add_argument(
        "--keep-tiff",
        action="store_true",
        help="Keep each downloaded measurement .tiff after converting (default: delete). Crops read remotely are "
        "never downloaded, so there's nothing to keep. The small XMLs are always kept.",
    )
    parser.add_argument(
        "--out-dir",
        "--outpath",
        dest="out_dir",
        default=S1_GRD_GEOTIFF_PATH,
        help=f"Folder to write GeoTIFFs to; created if missing. Defaults to {S1_GRD_GEOTIFF_PATH}.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Reconvert even if the GeoTIFF already exists (e.g. after changing an AOI's bbox or buffer_km).",
    )
    parser.add_argument(
        "--crs",
        type=epsg_crs,
        help="Output CRS as an EPSG code, e.g. EPSG:4326 or EPSG:3857 (default: the UTM zone of the scene's "
        "centre, or of the AOI's with --crop).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=CDSE_MAX_DOWNLOADS,
        help=f"Scenes processed in parallel (default: {CDSE_MAX_DOWNLOADS}). CDSE allows {CDSE_MAX_DOWNLOADS} "
        "concurrent downloads per user, so more doesn't help.",
    )
    add_speckle_arguments(parser, SPECKLE_WINDOW)
    add_dry_run_argument(parser)
    args = parser.parse_args()
    if not 1 <= args.workers <= CDSE_MAX_DOWNLOADS:
        parser.error(
            f"--workers must be between 1 and {CDSE_MAX_DOWNLOADS} (CDSE's per-user download limit)"
        )
    if args.db and args.quantity == "dn":
        parser.error("--db can't be used with --dn")
    settings = mode_settings(args.mode)

    bbox_str = SEARCH_AOIS[args.aoi]["bbox"]
    crop_bbox = [float(v) for v in bbox_str.split(",")] if args.crop else None

    # Read just the cropped tiles of each measurement file over HTTP when the crop is small enough, otherwise
    # download whole files. Each polarization is its own file, so the limit is per file.
    if args.crop:
        n_pixels = crop_pixels(crop_bbox, settings.pixel_size_m)
        remote = n_pixels <= settings.remote_max_pixels
        reason = f"crop is ~{n_pixels / 1e6:.1f} Mpx per file, limit {settings.remote_max_pixels / 1e6:g} Mpx"
    else:
        remote, reason = False, "full scene"
    print(
        f"{'Reading only the cropped area of each file remotely' if remote else 'Downloading whole files'} ({reason})"
    )

    granules = search_scenes(
        bbox=bbox_str,
        start=args.start,
        end=args.end,
        mode=args.mode,
        location=args.aoi,
    )
    scenes = granules.unique(subset="Granule Name", keep="first", maintain_order=True)
    offline = scenes.filter(~pl.col("Online"))
    scenes = scenes.filter(pl.col("Online"))
    print(
        f"\n{scenes.height} scenes found for {args.aoi} ({settings.label}, {args.start} to {args.end})"
        + (f"; {offline.height} more are offline and skipped" if offline.height else "")
    )
    if args.dry_run:
        report_dry_run(scenes, remote, crop_bbox, args)
        return
    if scenes.is_empty():
        return

    # Log in once here (fails fast on bad credentials) and hand the tokens to the workers
    tokens = CdseAuth().state()

    # TODO: this parallel runner (process pool, progress bar, captured worker output, failure summary) is
    # duplicated in several of the access.py files; move this (and other duplications) to a shared helper
    # (e.g. utils/runner.py)

    # Scenes run in parallel worker processes; each prints when it finishes,
    # above a progress bar of scenes done (bar.write keeps the bar at the bottom)
    tifs: list[Path] = []
    failures: list[tuple[str, str]] = []
    with (
        ProcessPoolExecutor(max_workers=args.workers) as pool,
        tqdm(
            total=scenes.height, desc=f"Scenes ({args.workers} workers)", unit="scene"
        ) as bar,
    ):
        futures = {
            pool.submit(process_scene, row, tokens, remote, crop_bbox, args): row[
                "Granule Name"
            ]
            for row in scenes.iter_rows(named=True)
        }
        for future in as_completed(futures):
            name = futures[future]
            scene_tifs, error, output = future.result()
            bar.write(f"\n[{bar.n + 1}/{scenes.height}] {name}")
            if output:
                bar.write(output.rstrip("\n"))
            tifs += scene_tifs
            if error:
                bar.write(f"  FAILED: {error}")
                failures.append((name, error))
            bar.update()

    print(f"\nDone. {len(tifs)} GeoTIFFs written, {len(failures)} scenes failed.")
    for name, err in failures:
        print(f"  {name}: {err}")
