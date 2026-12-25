"""
Search, then crop or download and convert Sentinel-1 GRD scenes, IW GRDH or EW GRDM (--mode iw or --mode ew), for
a saved AOI in one run.
"""

import argparse

import polars as pl

from sar_toolbox.processing.speckle import add_speckle_arguments
from sar_toolbox.providers.cdse import CDSE_MAX_DOWNLOADS, CdseAuth
from sar_toolbox.s1grd.config import MODES, S1_GRD_GEOTIFF_PATH, mode_settings
from sar_toolbox.s1grd.convert import add_quantity_arguments
from sar_toolbox.s1grd.download import add_polarization_argument
from sar_toolbox.s1grd.pipeline import (
    SCENE_ERRORS,
    ConvertOptions,
    read_remotely,
    scene_to_geotiffs,
)
from sar_toolbox.s1grd.search import add_mode_argument, from_aoi
from sar_toolbox.utils.geometry import epsg_crs
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.variables import SEARCH_AOIS, SPECKLE_WINDOW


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
    remote, reason = read_remotely(settings, crop_bbox)
    print(
        f"{'Reading only the cropped area of each file remotely' if remote else 'Downloading whole files'} ({reason})"
    )

    result = from_aoi(
        aoi=args.aoi,
        start=args.start,
        end=args.end,
        mode=args.mode,
        location=args.aoi,
    )
    result.save_csv()  # the viewer notebook finds an AOI's scenes from these
    granules = result.scenes
    scenes = granules.unique(subset="Granule Name", keep="first", maintain_order=True)
    offline = scenes.filter(~pl.col("Online"))
    scenes = scenes.filter(pl.col("Online"))
    print(
        f"\n{scenes.height} scenes found for {args.aoi} ({settings.label}, {args.start} to {args.end})"
        + (f"; {offline.height} more are offline and skipped" if offline.height else "")
    )
    if scenes.is_empty():
        return

    # Log in once here (fails fast on bad credentials) and hand the tokens to the workers
    tokens = CdseAuth().state()
    options = ConvertOptions(
        polarizations=args.polarization,
        quantity=args.quantity,
        db=args.db,
        speckle=args.speckle,
        crs=args.crs,
        out_dir=args.out_dir,
        overwrite=args.overwrite,
        keep_source=args.keep_tiff,
    )

    # Scenes run in parallel worker processes, each printing above a progress bar when it finishes
    results, failures = run_parallel(
        scene_to_geotiffs,
        {
            row["Granule Name"]: (
                row["Granule Name"],
                (row, tokens, remote, crop_bbox, args.aoi, options),
            )
            for row in scenes.iter_rows(named=True)
        },
        workers=args.workers,
        errors=SCENE_ERRORS,
    )
    n_tifs = sum(len(tifs) for tifs in results.values() if tifs)

    print(f"\nDone. {n_tifs} GeoTIFFs written, {len(failures)} scenes failed.")
    for name, err in failures:
        print(f"  {name}: {err}")
