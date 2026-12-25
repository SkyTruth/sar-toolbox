import argparse

from sar_toolbox.nisar.config import (
    NISAR_DEFAULT_PROCESSING_LEVEL,
    NISAR_DOWNLOAD_WORKERS,
    NISAR_GEOTIFF_PATH,
    NISAR_PROCESSING_INFO,
)
from sar_toolbox.nisar.pipeline import (
    SCENE_ERRORS,
    ConvertOptions,
    read_remotely,
    scene_to_geotiffs,
)
from sar_toolbox.nisar.search import from_aoi
from sar_toolbox.processing.speckle import add_speckle_arguments
from sar_toolbox.utils.geometry import epsg_crs
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.variables import (
    EARTHDATA_TOKEN,
    SEARCH_AOIS,
    SPECKLE_WINDOW,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Search, download and convert NISAR scenes for a saved AOI in one run."
    )
    parser.add_argument(
        "--aoi",
        required=True,
        choices=sorted(SEARCH_AOIS),
        help="Named AOI from SEARCH_AOIS in sar_toolbox/utils/variables.py.",
    )
    parser.add_argument(
        "--product",
        default=NISAR_DEFAULT_PROCESSING_LEVEL,
        choices=sorted(NISAR_PROCESSING_INFO),
    )
    parser.add_argument(
        "--sd", "--start", dest="start", required=True, help="Start Date: YYYY-MM-DD"
    )
    parser.add_argument(
        "--ed", "--end", dest="end", required=True, help="End Date: YYYY-MM-DD"
    )
    parser.add_argument(
        "--frequency",
        "--freq",
        type=str.upper,
        choices=["A", "B"],
        default="B",
        help="A: higher resolution, larger files. B: lower resolution, smaller (default: %(default)s).",
    )
    parser.add_argument(
        "--polarization",
        "--pol",
        type=str.upper,
        nargs="+",
        help="One GeoTIFF per polarization, e.g. HH, HV, VV, HHHH, HVHV, VVVV. Defaults per product.",
    )
    parser.add_argument(
        "--db", action="store_true", help="Write intensity in dB (GSLC/GCOV only)."
    )
    parser.add_argument(
        "--crop",
        action="store_true",
        help="Crop the GeoTIFF to the AOI bbox, reading only that area from ASF instead of downloading the whole .h5; by default will write the whole scene to disk.",
    )
    parser.add_argument(
        "--keep-h5",
        action="store_true",
        help="Keep each local .h5 after converting (default: delete). Bands read remotely are never downloaded, so there is no .h5 to keep.",
    )
    parser.add_argument(
        "--out-dir",
        "--outpath",
        dest="out_dir",
        default=NISAR_GEOTIFF_PATH,
        help=f"Folder to write GeoTIFFs to; created if missing. Defaults to {NISAR_GEOTIFF_PATH}.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Reconvert even if the GeoTIFF already exists (e.g. after changing an AOI's bbox or buffer_km).",
    )
    parser.add_argument(
        "--crs",
        type=epsg_crs,
        help="Output CRS as an EPSG code, e.g. EPSG:4326 or EPSG:3857 (default: the scene's own, usually UTM).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=NISAR_DOWNLOAD_WORKERS,
        help=f"Scenes processed in parallel (default: {NISAR_DOWNLOAD_WORKERS}). Speeds up remote reads near-linearly; whole-file "
        "downloads share bandwidth, so gain little and each needs ~6 GB of disk at once.",
    )
    add_speckle_arguments(parser, SPECKLE_WINDOW)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be at least 1")

    # download_scene doesn't check the token itself, so fail before searching
    if not EARTHDATA_TOKEN:
        raise SystemExit("EARTHDATA_TOKEN is not set; add it to .env")

    bbox_str = SEARCH_AOIS[args.aoi]["bbox"]
    # Converter expects (min_lon, min_lat, max_lon, max_lat) as floats
    crop_bbox = [float(v) for v in bbox_str.split(",")] if args.crop else None

    # Read just the needed band(s) from the remote .h5 when that's small, otherwise download the whole file
    options = ConvertOptions(
        frequency=args.frequency,
        polarizations=tuple(args.polarization) if args.polarization else None,
        db=args.db,
        speckle=args.speckle,
        crs=args.crs,
        out_dir=args.out_dir,
        overwrite=args.overwrite,
        keep_source=args.keep_h5,
    )
    remote, reason = read_remotely(
        args.product, args.frequency, len(options.bands), crop_bbox
    )
    print(
        f"{'Reading only the needed band(s) remotely' if remote else 'Downloading each whole .h5'} ({reason})"
    )

    result = from_aoi(
        aoi=args.aoi,
        start=args.start,
        end=args.end,
        processing_level=args.product,
        location=args.aoi,
    )
    result.save_csv()  # the viewer notebook finds an AOI's scenes from these
    granules = result.scenes
    scenes = granules.unique(
        subset="Granule Name", keep="first", maintain_order=True
    ).select("Granule Name", "URL")
    print(
        f"\n{scenes.height} scenes found for {args.aoi} ({args.product}, {args.start} to {args.end})"
    )

    # Scenes run in parallel worker processes (h5py serializes threads), each printing above a progress bar
    results, failures = run_parallel(
        scene_to_geotiffs,
        {
            granule_name: (
                granule_name,
                (granule_name, url, remote, crop_bbox, args.aoi, options),
            )
            for granule_name, url in scenes.iter_rows()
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
