"""
One NISAR granule to GeoTIFFs: read just the needed band(s) of its .h5 from ASF, or download the whole file, then
convert them. Shared by nisar-access and SearchResult.download(), so both behave the same.
"""

from dataclasses import dataclass
from pathlib import Path

from pyreqwest.client import SyncClientBuilder
from pyreqwest.exceptions import RequestError

from sar_toolbox.nisar.config import (
    NISAR_GCOV_PIXEL_SIZE_M,
    NISAR_GCOV_SCENE_SIZE_M,
    NISAR_GEOTIFF_PATH,
    NISAR_H5_PATH,
    NISAR_REMOTE_MAX_PIXELS,
)
from sar_toolbox.nisar.convert import convert_scene_to_geotiff, output_path
from sar_toolbox.nisar.download import download_scene
from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.utils.geometry import crop_pixels

# Failures that skip one granule rather than stopping the run
SCENE_ERRORS = (RequestError, RuntimeError, OSError, KeyError, ValueError, IndexError)


@dataclass(frozen=True)
class ConvertOptions:
    """How to convert a granule's bands (convert_scene_to_geotiff's options), and what to keep."""

    frequency: str = (
        "B"  # "A": higher resolution, larger; "B": lower resolution, much smaller
    )
    polarizations: tuple[str, ...] | None = (
        None  # e.g. ("HHHH", "HVHV"); None: the product's default
    )
    db: bool = False  # GSLC/GCOV only
    speckle: SpeckleFilter | None = None  # GSLC/GCOV only
    crs: str | None = None  # None: the granule's own (usually UTM)
    out_dir: Path | str = NISAR_GEOTIFF_PATH
    overwrite: bool = False
    keep_source: bool = False  # keep a downloaded .h5 after converting

    @property
    def bands(self) -> list[str | None]:
        """The polarizations to convert, None standing for the product's default."""
        return list(self.polarizations) if self.polarizations else [None]


def read_remotely(
    product: str, frequency: str, n_bands: int, crop_bbox: list[float] | None
) -> tuple[bool, str]:
    """
    Whether to read just the needed band(s) of the remote .h5 (True) or download the whole file, and why. Remote
    reads are many small sequential requests, so their time grows with the pixels read (output size x bands),
    while a whole-file download costs the same however many bands are used. Only GCOV has been timed; other
    products read crops remotely and download full scenes.
    """
    if product == "GCOV":
        pixel_size_m = NISAR_GCOV_PIXEL_SIZE_M[frequency]
        band_pixels = (
            crop_pixels(crop_bbox, pixel_size_m)
            if crop_bbox
            else round(NISAR_GCOV_SCENE_SIZE_M / pixel_size_m) ** 2
        )
        n_pixels = band_pixels * n_bands
        return (
            n_pixels <= NISAR_REMOTE_MAX_PIXELS,
            f"~{band_pixels / 1e6:.1f} Mpx x {n_bands} polarization(s) = {n_pixels / 1e6:.1f} Mpx, "
            f"limit {NISAR_REMOTE_MAX_PIXELS / 1e6:.0f} Mpx",
        )
    return crop_bbox is not None, f"{product} {'crop' if crop_bbox else 'full scene'}"


def scene_to_geotiffs(
    granule_name: str,
    url: str,
    remote: bool,
    crop_bbox: list[float] | None,
    aoi_name: str | None,
    options: ConvertOptions,
) -> dict[str | None, Path]:
    """
    Read (remote) or download, then convert one granule's bands, cropped to crop_bbox if given (aoi_name then tags
    the GeoTIFF names). If every band's GeoTIFF already exists, nothing is read or downloaded (unless
    options.overwrite). Returns {polarization: GeoTIFF} (None for the product's default polarization). Raises one
    of SCENE_ERRORS if the granule fails. A module-level function, so it can run in a worker process.
    """
    aoi_name = (aoi_name or "crop") if crop_bbox else None
    tifs: dict[str | None, Path] = {}
    to_convert = []
    for pol in options.bands:
        out_path = output_path(
            granule_name,
            options.frequency,
            pol,
            options.db,
            options.crs,
            aoi_name,
            options.speckle,
            options.out_dir,
        )
        if out_path.exists() and not options.overwrite:
            # Already converted: skip it, and the download if nothing else needs the .h5
            print(f"    Skipping {out_path.name} (already exists)")
            tifs[pol] = out_path
        else:
            to_convert.append(pol)
    if not to_convert:
        return tifs

    local_h5 = NISAR_H5_PATH / f"{granule_name}.h5"
    if remote and local_h5.exists():
        # Already on disk (e.g. kept from an earlier run); reading locally beats going remote
        h5 = local_h5
    elif remote:
        h5 = url
    else:
        with SyncClientBuilder().build() as client:
            h5 = download_scene(client, granule_name, url)  # skips if already on disk
    for pol in to_convert:
        tifs[pol] = convert_scene_to_geotiff(
            h5,
            frequency=options.frequency,
            polarization=pol,
            db=options.db,
            bbox=crop_bbox,
            aoi_name=aoi_name or "crop",
            out_dir=options.out_dir,
            overwrite=options.overwrite,
            dst_crs=options.crs,
            speckle=options.speckle,
        )
    # Only reached if every band converted; deletes any local .h5 used (not a remote read), as before
    if h5 != url and not options.keep_source:
        h5.unlink()
    return tifs
