"""
One PALSAR-2 L2.2 scene to GeoTIFFs: read just a crop of each HH/HV file from JAXA's bucket, or download whole
files, then convert them. Shared by alos2-access and SearchResult.download(), so both behave the same.
"""

from dataclasses import dataclass
from pathlib import Path

from pyreqwest.client import SyncClientBuilder
from pyreqwest.exceptions import RequestError

from sar_toolbox.alos2.config import (
    ALOS2_GEOTIFF_PATH,
    ALOS2_PIXEL_SIZE_M,
    ALOS2_REMOTE_MAX_PIXELS,
    ALOS2_TIF_PATH,
)
from sar_toolbox.alos2.convert import convert_scene_to_geotiff, output_path
from sar_toolbox.alos2.download import URL_COLUMNS, download_scene, file_name
from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.utils.geometry import crop_pixels

# Failures that skip one scene rather than stopping the run
SCENE_ERRORS = (RequestError, RuntimeError, OSError, ValueError)


@dataclass(frozen=True)
class ConvertOptions:
    """How to convert a scene's HH/HV files (convert_scene_to_geotiff's options), and what to keep."""

    polarizations: tuple[str, ...] = ("HH", "HV")  # HV is skipped for HH-only scenes
    db: bool = False
    mask: bool = False  # set layover, shadow and invalid pixels to NaN (downloads each scene's ~1 MB _MSK.tif)
    speckle: SpeckleFilter | None = None
    crs: str | None = None  # None: the scene's own UTM zone
    out_dir: Path | str = ALOS2_GEOTIFF_PATH
    overwrite: bool = False
    keep_source: bool = False  # keep downloaded .tifs (and masks) after converting


def read_remotely(crop_bbox: list[float] | None) -> tuple[bool, str]:
    """
    Whether to read just the crop of each HH/HV file over HTTP (True) or download whole files, and why. Remote
    reads win for small crops; above ALOS2_REMOTE_MAX_PIXELS per file, downloading is faster.
    """
    if crop_bbox is None:
        return False, "full scene"
    n_pixels = crop_pixels(crop_bbox, ALOS2_PIXEL_SIZE_M)
    return (
        n_pixels <= ALOS2_REMOTE_MAX_PIXELS,
        f"crop is ~{n_pixels / 1e6:.1f} Mpx per file, limit {ALOS2_REMOTE_MAX_PIXELS / 1e6:.0f} Mpx",
    )


def scene_to_geotiffs(
    row: dict,
    remote: bool,
    crop_bbox: list[float] | None,
    aoi_name: str | None,
    options: ConvertOptions,
) -> dict[str, Path]:
    """
    Read (remote) or download, then convert one scene's HH/HV files (row: a search table row), cropped to
    crop_bbox if given (aoi_name then tags the GeoTIFF names). A polarization whose GeoTIFF already exists is
    skipped without downloading anything (unless options.overwrite). Returns {polarization: GeoTIFF}. Raises one
    of SCENE_ERRORS if the scene fails. A module-level function, so it can run in a worker process.
    """
    tifs: dict[str, Path] = {}
    downloaded: list[Path] = []
    aoi_name = (aoi_name or "crop") if crop_bbox else None
    with SyncClientBuilder().build() as client:
        mask_ready = False
        for pol in options.polarizations:
            url = row[URL_COLUMNS[pol]]
            if not url:
                print(f"    No {pol} for this scene (HH-only)")
                continue
            out_path = output_path(
                file_name(url),
                options.db,
                options.mask,
                options.crs,
                aoi_name,
                options.speckle,
                options.out_dir,
            )
            if out_path.exists() and not options.overwrite:
                # Already converted: skip the download (the source is usually deleted after converting)
                print(f"    Skipping {out_path.name} (already exists)")
                tifs[pol] = out_path
                continue
            if options.mask and not mask_ready:
                msk_url = row[URL_COLUMNS["MSK"]]
                downloaded.append(download_scene(client, file_name(msk_url), msk_url))
                mask_ready = True
            local_tif = ALOS2_TIF_PATH / f"{file_name(url)}.tif"
            if remote and local_tif.exists():
                # Already on disk (e.g. kept from an earlier run); reading locally beats going remote
                src_tif = local_tif
                downloaded.append(src_tif)
            elif remote:
                src_tif = url
            else:
                src_tif = download_scene(
                    client, file_name(url), url
                )  # skips if already on disk
                downloaded.append(src_tif)
            tifs[pol] = convert_scene_to_geotiff(
                src_tif,
                db=options.db,
                mask=options.mask,
                bbox=crop_bbox,
                aoi_name=aoi_name or "crop",
                out_dir=options.out_dir,
                overwrite=options.overwrite,
                dst_crs=options.crs,
                speckle=options.speckle,
            )
        # Only reached if every polarization converted
        if not options.keep_source:
            for path in downloaded:
                path.unlink()
    return tifs
