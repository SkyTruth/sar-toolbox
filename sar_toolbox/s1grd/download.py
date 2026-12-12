"""
Download Sentinel-1 GRD scenes (IW GRDH or EW GRDM, as listed in a search CSV) from CDSE: each polarization's
measurement GeoTIFF and the annotation, calibration and noise XMLs it needs, rather than the whole .SAFE.
"""

import argparse
import xml.etree.ElementTree as ET
from pathlib import Path

import polars as pl
from pyreqwest.exceptions import RequestError

from sar_toolbox.providers import cdse
from sar_toolbox.providers.cdse import CDSE_MAX_DOWNLOADS, CdseAuth
from sar_toolbox.s1grd.annotation import measurement_polarization, sidecar_paths
from sar_toolbox.s1grd.config import S1_GRD_GRANULE_CSV_PATH, S1_GRD_SAFE_PATH
from sar_toolbox.utils.parallel import run_parallel

POLARIZATIONS = ["VV", "VH", "HH", "HV"]
# RequestError: connection, timeout, or other network failure from pyreqwest
# RuntimeError: login failure, non-200 status, offline product or size mismatch
# OSError: couldn't write the file to disk; ET.ParseError: a malformed XML
DOWNLOAD_ERRORS = (RequestError, RuntimeError, OSError, ET.ParseError)


def read_df(granule_csv: str) -> pl.DataFrame:
    # Use path as given, look in the granule folder otherwise
    granule_path = Path(granule_csv)
    if not granule_path.exists():
        granule_path = S1_GRD_GRANULE_CSV_PATH / granule_path
    return pl.read_csv(granule_path)


def product_dir(product_name: str) -> Path:
    return S1_GRD_SAFE_PATH / product_name


def measurement_files(client, row: dict) -> dict[str, str]:
    """The product's measurement file name per polarization, e.g. {"VV": "s1d-iw-grd-vv-...-cog.tiff", ...}."""
    name, product_id = row["Granule Name"], row["Product Id"]
    resp = (
        client.get(cdse.node_url(product_id, name, "measurement") + "/Nodes")
        .build()
        .send()
    )
    if resp.status != 200:
        raise RuntimeError(f"{resp.status} listing {name}/measurement")
    return {
        measurement_polarization(n["Name"]): n["Name"]
        for n in resp.json()["result"]
        if n["Name"].endswith(".tiff")
    }


def pick_polarizations(
    files: dict[str, str], polarizations: list[str] | None
) -> dict[str, str]:
    """The measurement files for the requested polarizations (all of the product's if None)."""
    if polarizations is None:
        return files
    for pol in polarizations:
        if pol not in files:
            print(f"    No {pol} in this scene (it has {', '.join(files)})")
    return {pol: f for pol, f in files.items() if pol in polarizations}


def measurement_url(row: dict, measurement_name: str) -> str:
    """Download URL of a measurement file, which CDSE serves in byte ranges (for reading crops remotely)."""
    return (
        cdse.node_url(
            row["Product Id"], row["Granule Name"], "measurement", measurement_name
        )
        + "/$value"
    )


def download_sidecars(
    client, auth: CdseAuth, row: dict, measurement_name: str
) -> dict[str, Path]:
    """
    Download a measurement file's annotation, calibration and noise XMLs (~3.5 MB in all), plus the product's
    manifest.safe (which records the processor version), skipping those already on disk.
    """
    name, product_id = row["Granule Name"], row["Product Id"]
    paths = sidecar_paths(product_dir(name), measurement_name)
    for path in paths.values():
        cdse.download_node(
            client,
            auth,
            product_id,
            name,
            list(path.relative_to(product_dir(name)).parts),
            S1_GRD_SAFE_PATH,
        )
    cdse.download_node(
        client, auth, product_id, name, ["manifest.safe"], S1_GRD_SAFE_PATH
    )
    return paths


def download_scene(
    client,
    auth: CdseAuth,
    row: dict,
    polarizations: list[str] | None = None,
) -> list[Path]:
    """
    Download one scene's measurement GeoTIFFs (uint16 DN in radar geometry, ~150-600 MB each) and their XMLs,
    one per polarization. Returns the measurement files' paths; the XMLs sit beside them in the .SAFE layout,
    where convert finds them.
    """
    name = row["Granule Name"]
    cdse.check_online(client, name, row["Product Id"])
    paths = []
    for pol, file in pick_polarizations(
        measurement_files(client, row), polarizations
    ).items():
        download_sidecars(client, auth, row, file)
        measurement = product_dir(name) / "measurement" / file
        if measurement.exists():
            print(f"    Skipping {file} (already exists)")
        else:
            print(f"    Downloading {pol}: {file}")
            cdse.download_node(
                client,
                auth,
                row["Product Id"],
                name,
                ["measurement", file],
                S1_GRD_SAFE_PATH,
            )
        paths.append(measurement)
    return paths


def download_one(
    tokens: dict, row: dict, polarizations: list[str] | None
) -> list[Path]:
    """
    One scene, with its own HTTP client: what each worker process runs. Workers reuse the main process's CDSE
    login (tokens) and only ever refresh it, so CDSE sees one login per run.
    """
    auth = CdseAuth.from_state(tokens)
    with cdse.cdse_client() as client:
        return download_scene(client, auth, row, polarizations)


def download_scenes(
    granules: pl.DataFrame,
    polarizations: list[str] | None = None,
    workers: int = CDSE_MAX_DOWNLOADS,
) -> list[Path]:
    """
    Download each scene's measurement files (the given polarizations, or all of each scene's) and XMLs, skipping
    files already on disk, up to `workers` scenes at a time (at most CDSE_MAX_DOWNLOADS, CDSE's per-user limit)
    with a progress bar. Returns the measurement files now on disk, scene by scene in the order requested; failed
    scenes are left out (and listed at the end of the printed output).
    """
    if not 1 <= workers <= CDSE_MAX_DOWNLOADS:
        raise ValueError(
            f"workers must be between 1 and {CDSE_MAX_DOWNLOADS} (CDSE's per-user download limit), not {workers}"
        )
    scenes = granules.unique(subset="Granule Name", keep="first", maintain_order=True)
    print(f"{scenes.height} scenes requested")
    if scenes.is_empty():
        return []

    # Log in once here (fails fast on bad credentials) and hand the tokens to the workers
    tokens = CdseAuth().state()
    results, failures = run_parallel(
        download_one,
        {
            row["Granule Name"]: (row["Granule Name"], (tokens, row, polarizations))
            for row in scenes.iter_rows(named=True)
        },
        workers,
        DOWNLOAD_ERRORS,
    )
    paths = [
        path for scene_paths in results.values() if scene_paths for path in scene_paths
    ]

    print(f"\nDone. {len(paths)} files downloaded, {len(failures)} scenes failed.")
    for name, err in failures:
        print(f"  {name}: {err}")
    return paths


def add_polarization_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--polarization",
        "--pol",
        nargs="+",
        type=str.upper,
        choices=POLARIZATIONS,
        help="Only these polarizations, one file each (default: every polarization in the scene, "
        "VV+VH or HH+HV for dual-pol). Ones a scene doesn't have are skipped.",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download Sentinel-1 IW GRDH or EW GRDM scenes from CDSE (measurement GeoTIFFs and their XMLs) "
        "based on the scenes listed in specified csv (from s1-grd-search, which sets the mode)."
    )
    parser.add_argument(
        "--granule-file",
        "--gf",
        "--granule_file",
        dest="granule_file",
        required=True,
        help=f"CSV listing the scenes to download; a bare filename is looked up in {S1_GRD_GRANULE_CSV_PATH}.",
    )
    parser.add_argument(
        "--granule",
        nargs="+",
        help="Only download these granule (product) names in the CSV.",
    )
    add_polarization_argument(parser)
    parser.add_argument(
        "--workers",
        type=int,
        default=CDSE_MAX_DOWNLOADS,
        help=f"Scenes downloaded in parallel (default: {CDSE_MAX_DOWNLOADS}). CDSE allows {CDSE_MAX_DOWNLOADS} "
        "concurrent downloads per user, so that's also the maximum.",
    )
    args = parser.parse_args()
    if not 1 <= args.workers <= CDSE_MAX_DOWNLOADS:
        parser.error(
            f"--workers must be between 1 and {CDSE_MAX_DOWNLOADS} (CDSE's per-user download limit)"
        )

    granules = read_df(args.granule_file)
    if args.granule:
        granules = granules.filter(pl.col("Granule Name").is_in(args.granule))
        missing = set(args.granule) - set(granules["Granule Name"])
        if missing:
            print(f"Not in CSV: {', '.join(sorted(missing))}")
    download_scenes(granules, args.polarization, workers=args.workers)


if __name__ == "__main__":
    main()
