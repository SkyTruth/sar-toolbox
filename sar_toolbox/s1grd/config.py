"""
Sentinel-1 GRD settings: data folders (shared by IW and EW), what is calibrated and how, and what differs between
the two modes (product type, pixel size, speckle level and remote-read limit), picked with --mode iw or --mode ew.
"""

import re
from dataclasses import dataclass

from sar_toolbox.utils.variables import DATA_DIRECTORY

# DATA FOLDERS, for both modes: every product, measurement file, CSV and GeoTIFF name says IW or EW
S1_GRD_GRANULE_CSV_PATH = DATA_DIRECTORY / "s1_grd_granule_files"
S1_GRD_SAFE_PATH = (
    DATA_DIRECTORY / "s1_grd_safe_files"
)  # per-product folders, laid out like the .SAFE
S1_GRD_GEOTIFF_PATH = DATA_DIRECTORY / "s1_grd_geotiffs"

# Calibrated backscatter a converted GeoTIFF can hold, and the calibration lookup table each one uses
# (ESA's calibration XML calls them sigmaNought and gamma). "dn" is the product's own DN, uncalibrated.
QUANTITIES = {"sigma0": "sigmaNought", "gamma0": "gamma", "dn": None}

# Thermal noise removal subtracts the noise level from each pixel's power, which leaves some pixels negative or
# zero where the signal is at or below the noise (dark sea in cross-pol, especially EW). They are raised to this
# floor (-50 dB) so they stay valid, very dark pixels: in dB, and for sar-cfar, which treats zero or negative
# values as no data.
MIN_BACKSCATTER = 1e-5

S1_ATTRIBUTION = "Contains modified Copernicus Sentinel data"


@dataclass(frozen=True)
class GrdSettings:
    """One Sentinel-1 GRD product family (IW GRDH or EW GRDM): what it is and how it's processed."""

    mode: str  # "IW" or "EW"
    label: str  # for messages, e.g. "Sentinel-1 IW GRDH"
    product_type: str  # CDSE productType, e.g. "IW_GRDH_1S-COG"
    pixel_size_m: float  # output pixel size (the product's own spacing)
    speckle_enl: float  # equivalent number of looks, for --lee / --kuan / --refined-lee
    remote_max_pixels: int  # largest crop (output pixels per polarization) read remotely instead of downloaded


# IW GRD High resolution from the Copernicus Data Space Ecosystem (CDSE; see sar_toolbox/providers/cdse.py), in
# CDSE's Cloud-Optimized GeoTIFF copy (the whole archive from 2014 on): ~40% smaller than the original .SAFE,
# and readable in parts over HTTP, so crops don't need the whole file
S1IW_GRD_PRODUCT_TYPE = "IW_GRDH_1S-COG"
# Output pixel size: GRDH's own 10 m spacing (its resolution is ~20 x 22 m)
S1IW_GRD_PIXEL_SIZE_M = 10
# Equivalent number of looks of calibrated GRDH, thermal noise still in, for the optional speckle filter
# (--lee/--kuan/--refined-lee), which runs before noise removal. Measured with
# sar_toolbox.processing.speckle.estimate_enl on 145 uniform open-sea blocks (2048 px, 20 km each) in three
# S1C/S1D scenes from 2026, VV and VH: median 5.1, 10-90% 4.9-5.3, the same in both polarizations (ESA quotes 4.4).
# Measured after noise removal it reads ~4.3 in VV and ~0.5 in VH over dark sea: subtracting the mean noise leaves
# the noise's own speckle, so it is no measure of speckle.
S1IW_GRD_SPECKLE_ENL = 5.1
# Largest crop (output pixels per polarization) that access reads remotely; bigger crops download whole files.
# Each polarization is its own file (~430-590 MB). Timed in Dec 2026: remote reads ~0.5 s per Mpx; CDSE downloads
# ran at 2.5-10.6 MB/s, so ~40-235 s per whole file. They break even at ~80-470 Mpx; 100 Mpx (a 100 km box at
# 10 m) keeps to the safe side
S1IW_GRD_REMOTE_MAX_PIXELS = 100_000_000

# EW GRD Medium resolution from CDSE, in the same Cloud-Optimized GeoTIFF copy
S1EW_GRD_PRODUCT_TYPE = "EW_GRDM_1S-COG"
# Output pixel size: GRDM's own 40 m spacing (its resolution is ~93 x 87 m)
S1EW_GRD_PIXEL_SIZE_M = 40
# Equivalent number of looks of calibrated GRDM, thermal noise still in, for the optional speckle filter
# (--lee/--kuan/--refined-lee), which runs before noise removal. Measured with
# sar_toolbox.processing.speckle.estimate_enl on 26 uniform open-sea blocks (2048 px, 82 km each) in two S1C/S1D
# scenes from 2026: median 12.1 in VV and 12.9 in VH, 10-90% 10-19 (ESA quotes 10.7). Few blocks are uniform at
# this size, so it's less certain than IW's, and HH/HV (EW's usual polar setting) weren't measured.
S1EW_GRD_SPECKLE_ENL = 12
# Largest crop (output pixels per polarization) that access reads remotely; bigger crops download whole files.
# Each polarization is its own file (~110-170 MB, ~150 Mpx once geocoded). At the rates timed for IW (remote ~0.5 s
# per Mpx, downloads 2.5-10.6 MB/s) they break even at ~20-130 Mpx; 25 Mpx is a 200 km box at 40 m
S1EW_GRD_REMOTE_MAX_PIXELS = 25_000_000

# --mode iw / --mode ew
MODES = {
    "iw": GrdSettings(
        mode="IW",
        label="Sentinel-1 IW GRDH",
        product_type=S1IW_GRD_PRODUCT_TYPE,
        pixel_size_m=S1IW_GRD_PIXEL_SIZE_M,
        speckle_enl=S1IW_GRD_SPECKLE_ENL,
        remote_max_pixels=S1IW_GRD_REMOTE_MAX_PIXELS,
    ),
    "ew": GrdSettings(
        mode="EW",
        label="Sentinel-1 EW GRDM",
        product_type=S1EW_GRD_PRODUCT_TYPE,
        pixel_size_m=S1EW_GRD_PIXEL_SIZE_M,
        speckle_enl=S1EW_GRD_SPECKLE_ENL,
        remote_max_pixels=S1EW_GRD_REMOTE_MAX_PIXELS,
    ),
}

# The mode in a product name (S1C_IW_GRDH_...), measurement file name (s1c-iw-grd-vh-...), search CSV name
# (S1_IW_GRDH_1S-COG_...) or GeoTIFF name (<product>_VH_sigma0.tif)
MODE_IN_NAME_RE = re.compile(r"(?:^|[_-])(iw|ew)[_-]grd", re.IGNORECASE)


def mode_settings(mode: str) -> GrdSettings:
    """The settings for mode "iw" or "ew" (either case)."""
    try:
        return MODES[mode.lower()]
    except KeyError:
        raise ValueError(f"mode must be one of {list(MODES)}, not {mode!r}") from None


def settings_from_name(name: str) -> GrdSettings:
    """The settings for the mode a product, measurement file, CSV or GeoTIFF name says it is."""
    m = MODE_IN_NAME_RE.search(name)
    if m is None:
        raise ValueError(f"{name} isn't named like a Sentinel-1 IW or EW GRD file")
    return MODES[m.group(1).lower()]
