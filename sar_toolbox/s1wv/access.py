import argparse

import polars as pl

from sar_toolbox.processing.speckle import add_speckle_arguments
from sar_toolbox.providers.asf import ASF_DEFAULT_DOWNLOADS
from sar_toolbox.providers.cdse import (
    CDSE_MAX_DOWNLOADS,
    CdseAuth,
)
from sar_toolbox.s1wv.config import (
    S1WV_GEOTIFF_PATH,
)
from sar_toolbox.s1wv.download import (
    add_source_argument,
    check_credentials,
    retry_hint,
)
from sar_toolbox.s1wv.pipeline import (
    VIGNETTE_ERRORS,
    ConvertOptions,
    vignette_to_geotiff,
)
from sar_toolbox.s1wv.search import from_aoi
from sar_toolbox.utils.geometry import epsg_crs
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.variables import (
    SEARCH_AOIS,
    SPECKLE_WINDOW,
)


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
    add_source_argument(parser)
    parser.add_argument(
        "--workers",
        type=int,
        help=f"Vignettes processed in parallel (default: {ASF_DEFAULT_DOWNLOADS} with --source asf, "
        f"{CDSE_MAX_DOWNLOADS} with --source cdse). CDSE allows at most {CDSE_MAX_DOWNLOADS} concurrent "
        "downloads per user; ASF publishes no limit.",
    )
    add_speckle_arguments(parser, SPECKLE_WINDOW)
    args = parser.parse_args()
    if args.workers is None:
        args.workers = (
            ASF_DEFAULT_DOWNLOADS if args.source == "asf" else CDSE_MAX_DOWNLOADS
        )
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    if args.source == "cdse" and args.workers > CDSE_MAX_DOWNLOADS:
        parser.error(
            f"--workers can be at most {CDSE_MAX_DOWNLOADS} with --source cdse (CDSE's per-user download limit)"
        )
    # Before searching: an expired or missing token stops here, with the steps to make a new one
    try:
        check_credentials(args.source)
    except RuntimeError as exc:
        parser.exit(1, f"{exc}\n")

    result = from_aoi(
        aoi=args.aoi,
        start=args.start,
        end=args.end,
        location=args.aoi,
    )
    result.save_csv()  # the viewer notebook finds an AOI's scenes from these
    granules = result.scenes
    vignettes = granules.unique(
        subset=["Granule Name", "Vignette"], keep="first", maintain_order=True
    )
    # Offline only matters at CDSE; ASF serves every product
    offline = (
        vignettes.filter(~pl.col("Online"))
        if args.source == "cdse"
        else vignettes.clear()
    )
    vignettes = (
        vignettes.filter(pl.col("Online")) if args.source == "cdse" else vignettes
    )
    print(
        f"\n{vignettes.height} vignettes found for {args.aoi} (S1 WV SLC, {args.start} to {args.end}, "
        f"downloading from {args.source.upper()})"
        + (
            f"; {offline.height} more in products offline at CDSE are skipped"
            if offline.height
            else ""
        )
    )
    if vignettes.is_empty():
        return

    # CDSE: log in once here (fails fast on bad credentials) and hand the tokens to the workers
    tokens = CdseAuth().state() if args.source == "cdse" else None
    options = ConvertOptions(
        source=args.source,
        speckle=args.speckle,
        crs=args.crs,
        out_dir=args.out_dir,
        overwrite=args.overwrite,
        keep_source=args.keep_slc,
    )

    # Vignettes run in parallel worker processes, each printing above a progress bar when it finishes
    results, failures = run_parallel(
        vignette_to_geotiff,
        {
            (row["Granule Name"], row["Vignette"]): (
                f"{row['Granule Name']} vignette {row['Vignette']}",
                (row, tokens, options),
            )
            for row in vignettes.iter_rows(named=True)
        },
        workers=args.workers,
        errors=VIGNETTE_ERRORS,
        unit="vignette",
    )
    n_tifs = sum(1 for result in results.values() if result)

    print(f"\nDone. {n_tifs} GeoTIFFs written, {len(failures)} vignettes failed.")
    for label, err in failures:
        print(f"  {label}: {err}")
    print(retry_hint(args.source, failures), end="")


if __name__ == "__main__":
    main()
