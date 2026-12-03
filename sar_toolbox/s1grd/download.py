"""
Download Sentinel-1 GRD scenes (IW GRDH or EW GRDM) from CDSE: each polarization's measurement GeoTIFF and the
annotation, calibration and noise XMLs it needs, rather than the whole .SAFE. Shared by s1iw_grd.download and
s1ew_grd.download, which pass their GrdSettings.
"""

import argparse
import xml.etree.ElementTree as ET
from pathlib import Path

import polars as pl
from pyreqwest.exceptions import RequestError

from sar_toolbox.providers import cdse
from sar_toolbox.providers.cdse import CdseAuth
from sar_toolbox.s1grd.annotation import measurement_polarization, sidecar_paths
from sar_toolbox.s1grd.settings import GrdSettings

POLARIZATIONS = ["VV", "VH", "HH", "HV"]


def read_df(settings: GrdSettings, granule_csv: str) -> pl.DataFrame:
    # Use path as given, look in the granule folder otherwise
    granule_path = Path(granule_csv)
    if not granule_path.exists():
        granule_path = settings.granule_csv_path / granule_path
    return pl.read_csv(granule_path)


def product_dir(settings: GrdSettings, product_name: str) -> Path:
    return settings.safe_path / product_name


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
    client, auth: CdseAuth, settings: GrdSettings, row: dict, measurement_name: str
) -> dict[str, Path]:
    """
    Download a measurement file's annotation, calibration and noise XMLs (~3.5 MB in all), plus the product's
    manifest.safe (which records the processor version), skipping those already on disk.
    """
    name, product_id = row["Granule Name"], row["Product Id"]
    paths = sidecar_paths(product_dir(settings, name), measurement_name)
    for path in paths.values():
        cdse.download_node(
            client,
            auth,
            product_id,
            name,
            list(path.relative_to(product_dir(settings, name)).parts),
            settings.safe_path,
        )
    cdse.download_node(
        client, auth, product_id, name, ["manifest.safe"], settings.safe_path
    )
    return paths


def download_scene(
    client,
    auth: CdseAuth,
    settings: GrdSettings,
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
        download_sidecars(client, auth, settings, row, file)
        measurement = product_dir(settings, name) / "measurement" / file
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
                settings.safe_path,
            )
        paths.append(measurement)
    return paths


def download_scenes(
    settings: GrdSettings,
    granules: pl.DataFrame,
    polarizations: list[str] | None = None,
) -> list[Path]:
    scenes = granules.unique(subset="Granule Name", keep="first", maintain_order=True)
    print(f"{scenes.height} scenes requested")

    auth = CdseAuth()
    paths: list[Path] = []
    failures: list[tuple[str, str]] = []
    with cdse.cdse_client() as client:
        for i, row in enumerate(scenes.iter_rows(named=True), start=1):
            print(f"Downloading {i}/{scenes.height} {row['Granule Name']}")
            try:
                paths += download_scene(client, auth, settings, row, polarizations)

            # RequestError: connection, timeout, or other network failure from pyreqwest
            # RuntimeError: login failure, non-200 status, offline product or size mismatch
            # OSError: couldn't write the file to disk
            except (RequestError, RuntimeError, OSError, ET.ParseError) as exc:
                print(f"  FAILED: {exc}")
                failures.append((row["Granule Name"], str(exc)))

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


def main(settings: GrdSettings) -> None:
    parser = argparse.ArgumentParser(
        description=f"Download {settings.label} scenes from CDSE (measurement GeoTIFFs and their XMLs) "
        "based on the scenes listed in specified csv."
    )
    parser.add_argument(
        "--granule-file",
        "--gf",
        "--granule_file",
        dest="granule_file",
        required=True,
        help=f"CSV listing the scenes to download; a bare filename is looked up in {settings.granule_csv_path}.",
    )
    parser.add_argument(
        "--granule",
        nargs="+",
        help="Only download these granule (product) names in the CSV.",
    )
    add_polarization_argument(parser)
    args = parser.parse_args()

    granules = read_df(settings, args.granule_file)
    if args.granule:
        granules = granules.filter(pl.col("Granule Name").is_in(args.granule))
        missing = set(args.granule) - set(granules["Granule Name"])
        if missing:
            print(f"Not in CSV: {', '.join(sorted(missing))}")
    download_scenes(settings, granules, args.polarization)
