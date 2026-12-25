import argparse

from sar_toolbox.alos2.config import (
    ALOS2_DOWNLOAD_WORKERS,
    ALOS2_GEOTIFF_PATH,
    ALOS2_MODES,
)
from sar_toolbox.alos2.pipeline import (
    SCENE_ERRORS,
    ConvertOptions,
    read_remotely,
    scene_to_geotiffs,
)
from sar_toolbox.alos2.search import from_aoi
from sar_toolbox.processing.speckle import add_speckle_arguments
from sar_toolbox.utils.geometry import epsg_crs
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.variables import (
    SEARCH_AOIS,
    SPECKLE_WINDOW,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Search, download and convert PALSAR-2 L2.2 scenes for a saved AOI in one run."
    )
    parser.add_argument(
        "--aoi",
        required=True,
        choices=sorted(SEARCH_AOIS),
        help="Named AOI from SEARCH_AOIS in sar_toolbox/utils/variables.py.",
    )
    parser.add_argument(
        "--mode",
        nargs="+",
        choices=ALOS2_MODES,
        help="Only these beam modes. WBD/WWD/VBD are HH+HV; WBS/WWS are HH only.",
    )
    parser.add_argument(
        "--sd", "--start", dest="start", required=True, help="Start Date: YYYY-MM-DD"
    )
    parser.add_argument(
        "--ed", "--end", dest="end", required=True, help="End Date: YYYY-MM-DD"
    )
    parser.add_argument(
        "--polarization",
        "--pol",
        nargs="+",
        default=["HH", "HV"],
        type=str.upper,
        choices=["HH", "HV"],
        help="One GeoTIFF per polarization (default: HH HV). HV is skipped for HH-only scenes.",
    )
    parser.add_argument(
        "--db", action="store_true", help="Write gamma0 in dB (10*log10)."
    )
    parser.add_argument(
        "--mask",
        action="store_true",
        help="Set layover, shadow and invalid pixels to NaN (downloads each scene's _MSK.tif).",
    )
    parser.add_argument(
        "--crop",
        action="store_true",
        help="Crop the GeoTIFF to the AOI bbox, reading only that area from JAXA instead of downloading whole files (up to ALOS2_REMOTE_MAX_PIXELS per file); by default will write the whole scene to disk.",
    )
    parser.add_argument(
        "--keep-tif",
        action="store_true",
        help="Keep each local source .tif after converting (default: delete). HH/HV read remotely with --crop are never downloaded, so there is no .tif to keep.",
    )
    parser.add_argument(
        "--out-dir",
        "--outpath",
        dest="out_dir",
        default=ALOS2_GEOTIFF_PATH,
        help=f"Folder to write GeoTIFFs to; created if missing. Defaults to {ALOS2_GEOTIFF_PATH}.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Reconvert even if the GeoTIFF already exists (e.g. after changing an AOI's bbox or buffer_km).",
    )
    parser.add_argument(
        "--crs",
        type=epsg_crs,
        help="Output CRS as an EPSG code, e.g. EPSG:4326 or EPSG:3857 (default: the scene's own UTM zone).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=ALOS2_DOWNLOAD_WORKERS,
        help=f"Scenes processed in parallel (default: {ALOS2_DOWNLOAD_WORKERS}). Speeds up remote reads; whole-file "
        "downloads share bandwidth.",
    )
    add_speckle_arguments(parser, SPECKLE_WINDOW)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be at least 1")

    bbox_str = SEARCH_AOIS[args.aoi]["bbox"]
    # Converter expects (min_lon, min_lat, max_lon, max_lat) as floats
    crop_bbox = [float(v) for v in bbox_str.split(",")] if args.crop else None

    # Read just the cropped tiles of each HH/HV file over HTTP when the crop is small enough, otherwise
    # download whole files. Each polarization is its own file, so the limit is per file. The mask (~1 MB)
    # is always downloaded whole.
    remote, reason = read_remotely(crop_bbox)
    print(
        f"{'Reading only the cropped area of each file remotely' if remote else 'Downloading whole files'} ({reason})"
    )

    result = from_aoi(
        aoi=args.aoi,
        start=args.start,
        end=args.end,
        modes=args.mode,
        location=args.aoi,
    )
    result.save_csv()  # the viewer notebook finds an AOI's scenes from these
    granules = result.scenes
    scenes = granules.unique(subset="Granule Name", keep="first", maintain_order=True)
    print(
        f"\n{scenes.height} scenes found for {args.aoi} (PALSAR-2 L2.2, {args.start} to {args.end})"
    )

    options = ConvertOptions(
        polarizations=tuple(args.polarization),
        db=args.db,
        mask=args.mask,
        speckle=args.speckle,
        crs=args.crs,
        out_dir=args.out_dir,
        overwrite=args.overwrite,
        keep_source=args.keep_tif,
    )

    # Scenes run in parallel worker processes, each printing above a progress bar when it finishes
    results, failures = run_parallel(
        scene_to_geotiffs,
        {
            row["Granule Name"]: (
                row["Granule Name"],
                (row, remote, crop_bbox, args.aoi, options),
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


if __name__ == "__main__":
    main()
