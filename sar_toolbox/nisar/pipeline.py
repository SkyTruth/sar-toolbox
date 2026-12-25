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
    NISAR_PROCESSING_INFO,
    NISAR_REMOTE_MAX_PIXELS,
)
from sar_toolbox.nisar.convert import convert_scene_to_geotiff, output_path
from sar_toolbox.nisar.download import download_scene
from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.utils.geometry import crop_pixels

# Failures that skip one granule rather than stopping the run
SCENE_ERRORS = (RequestError, RuntimeError, OSError, KeyError, ValueError, IndexError)

# The polarization mode in a granule's name (e.g. the DHDH or SHSH in ..._2005_DHDH_A_...: frequency A's mode, then
# frequency B's), as the transmit-receive pairs it has. Modes not listed here aren't checked.
POLARIZATION_MODES = {
    "SH": {"HH"},
    "SV": {"VV"},
    "DH": {"HH", "HV"},
    "DV": {"VV", "VH"},
    "QP": {"HH", "HV", "VH", "VV"},
}


def available_polarizations(granule_name: str, frequency: str) -> set[str] | None:
    """
    The transmit-receive pairs (e.g. {"HH", "HV"}) a granule has at frequency, from the polarization mode in its
    name; None if the name doesn't say (then nothing is skipped).
    """
    parts = granule_name.split("_")
    if len(parts) < 10 or len(parts[9]) != 4:
        return None
    return POLARIZATION_MODES.get(parts[9][:2] if frequency == "A" else parts[9][2:])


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
    available = available_polarizations(granule_name, options.frequency)
    default = NISAR_PROCESSING_INFO.get(granule_name.split("_")[3], {}).get(
        "default_polarization"
    )
    for pol in options.bands:
        # A polarization the granule doesn't have (e.g. HVHV of a single-pol SHSH granule) is skipped, not failed
        name = pol or default
        if available is not None and name and name[:2] not in available:
            print(
                f"    No {name} for this granule (frequency {options.frequency} has "
                f"{'+'.join(sorted(available))} only)"
            )
            continue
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
