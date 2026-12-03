"""
What differs between Sentinel-1 IW and EW GRD processing. The code in sar_toolbox/s1grd/ is shared by both
modes; sar_toolbox/s1iw_grd/config.py and sar_toolbox/s1ew_grd/config.py each fill in one GrdSettings.
"""

from dataclasses import dataclass
from pathlib import Path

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
    """One Sentinel-1 GRD product family (IW GRDH or EW GRDM): where its files go and how it's processed."""

    mode: str  # "IW" or "EW"
    label: str  # for messages, e.g. "Sentinel-1 IW GRDH"
    command: str  # command prefix, e.g. "s1iw-grd" (s1iw-grd-search, ...)
    product_type: str  # CDSE productType, e.g. "IW_GRDH_1S-COG"
    granule_csv_path: Path
    safe_path: Path  # downloaded files, one folder per product, laid out like the .SAFE
    geotiff_path: Path
    pixel_size_m: float  # output pixel size (the product's own spacing)
    speckle_enl: float  # equivalent number of looks, for --lee / --kuan / --refined-lee
    remote_max_pixels: int  # largest crop (output pixels per polarization) read remotely instead of downloaded
