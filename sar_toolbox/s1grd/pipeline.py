"""
One Sentinel-1 GRD scene to GeoTIFFs: read just a crop of each measurement file from CDSE, or download whole files,
then convert them. Shared by s1-grd-access and SearchResult.download(), so both behave the same.
"""

import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

from pyreqwest.exceptions import RequestError

from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.providers import cdse
from sar_toolbox.providers.cdse import CdseAuth, cdse_client
from sar_toolbox.s1grd.config import S1_GRD_GEOTIFF_PATH, S1_GRD_SAFE_PATH, GrdSettings
from sar_toolbox.s1grd.convert import convert_scene_to_geotiff, output_path
from sar_toolbox.s1grd.download import (
    download_sidecars,
    measurement_files,
    measurement_url,
    pick_polarizations,
    product_dir,
)
from sar_toolbox.utils.geometry import crop_pixels

# Failures that skip one scene rather than stopping the run
SCENE_ERRORS = (RequestError, RuntimeError, OSError, ValueError, ET.ParseError)


@dataclass(frozen=True)
class ConvertOptions:
    """How to convert a scene's polarizations (convert_scene_to_geotiff's options), and what to keep."""

    polarizations: list[str] | None = None  # None: all of each scene's
    quantity: str = "sigma0"  # "sigma0", "gamma0" or "dn"
    db: bool = False
    speckle: SpeckleFilter | None = None
    crs: str | None = None  # None: the UTM zone of the scene's centre (or the crop's)
    out_dir: Path | str = S1_GRD_GEOTIFF_PATH
    overwrite: bool = False
    keep_source: bool = False  # keep downloaded measurement .tiffs after converting (the XMLs are always kept)


def read_remotely(
    settings: GrdSettings, crop_bbox: list[float] | None
) -> tuple[bool, str]:
    """
    Whether to read just the crop of each measurement file over HTTP (True) or download whole files, and why.
    Remote reads win for small crops; above the mode's remote_max_pixels, downloading is faster.
    """
    if crop_bbox is None:
        return False, "full scene"
    n_pixels = crop_pixels(crop_bbox, settings.pixel_size_m)
    limit = settings.remote_max_pixels
    return (
        n_pixels <= limit,
        f"crop is ~{n_pixels / 1e6:.1f} Mpx per file, limit {limit / 1e6:g} Mpx",
    )


def scene_to_geotiffs(
    row: dict,
    tokens: dict,
    remote: bool,
    crop_bbox: list[float] | None,
    aoi_name: str | None,
    options: ConvertOptions,
) -> dict[str, Path]:
    """
    Read (remote) or download, then convert one scene's polarizations (row: a search table row), cropped to
    crop_bbox if given (aoi_name then tags the GeoTIFF names). Returns {polarization: GeoTIFF}. Raises one of
    SCENE_ERRORS if the scene fails. A module-level function, so it can run in a worker process; tokens are the
    caller's CDSE login (CdseAuth.state()), which workers reuse and only refresh.
    """
    tifs: dict[str, Path] = {}
    auth = CdseAuth.from_state(tokens)
    name = row["Granule Name"]
    with cdse_client() as client:
        cdse.check_online(client, name, row["Product Id"])
        used_local: list[Path] = []
        files = pick_polarizations(
            measurement_files(client, row), options.polarizations
        )
        for pol, file in files.items():
            out_path = output_path(
                name,
                pol,
                options.quantity,
                options.db,
                options.speckle,
                options.crs,
                (aoi_name or "crop") if crop_bbox else None,
                options.out_dir,
            )
            if out_path.exists() and not options.overwrite:
                # Already converted: skip the download (the source is usually deleted after converting)
                print(f"    Skipping {out_path.name} (already exists)")
                tifs[pol] = out_path
                continue
            download_sidecars(client, auth, row, file)
            local = product_dir(name) / "measurement" / file
            if remote and not local.exists():
                source = measurement_url(row, file)
            else:
                # Already on disk (e.g. kept from an earlier run) beats going remote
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
            tifs[pol] = convert_scene_to_geotiff(
                source,
                quantity=options.quantity,
                db=options.db,
                bbox=crop_bbox,
                aoi_name=aoi_name or "crop",
                out_dir=options.out_dir,
                overwrite=options.overwrite,
                dst_crs=options.crs,
                speckle=options.speckle,
                auth=auth,
            )
        # Only reached if every polarization converted; the small XMLs are always kept
        if not options.keep_source:
            for path in used_local:
                path.unlink()
    return tifs
