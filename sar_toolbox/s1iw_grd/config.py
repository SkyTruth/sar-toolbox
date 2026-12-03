"""Sentinel-1 IW GRDH settings: data folders, product type, pixel size, speckle level and remote-read limit."""

from sar_toolbox.s1grd.settings import GrdSettings
from sar_toolbox.utils.variables import DATA_DIRECTORY

# DATA FOLDERS
S1IW_GRD_GRANULE_CSV_PATH = DATA_DIRECTORY / "s1iw_grd_granule_files"
S1IW_GRD_SAFE_PATH = (
    DATA_DIRECTORY / "s1iw_grd_safe_files"
)  # per-product folders, laid out like the .SAFE
S1IW_GRD_GEOTIFF_PATH = DATA_DIRECTORY / "s1iw_grd_geotiffs"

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

S1IW_GRD = GrdSettings(
    mode="IW",
    label="Sentinel-1 IW GRDH",
    command="s1iw-grd",
    product_type=S1IW_GRD_PRODUCT_TYPE,
    granule_csv_path=S1IW_GRD_GRANULE_CSV_PATH,
    safe_path=S1IW_GRD_SAFE_PATH,
    geotiff_path=S1IW_GRD_GEOTIFF_PATH,
    pixel_size_m=S1IW_GRD_PIXEL_SIZE_M,
    speckle_enl=S1IW_GRD_SPECKLE_ENL,
    remote_max_pixels=S1IW_GRD_REMOTE_MAX_PIXELS,
)
