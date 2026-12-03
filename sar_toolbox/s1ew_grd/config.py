"""Sentinel-1 EW GRDM settings: data folders, product type, pixel size, speckle level and remote-read limit."""

from sar_toolbox.s1grd.settings import GrdSettings
from sar_toolbox.utils.variables import DATA_DIRECTORY

# DATA FOLDERS
S1EW_GRD_GRANULE_CSV_PATH = DATA_DIRECTORY / "s1ew_grd_granule_files"
S1EW_GRD_SAFE_PATH = (
    DATA_DIRECTORY / "s1ew_grd_safe_files"
)  # per-product folders, laid out like the .SAFE
S1EW_GRD_GEOTIFF_PATH = DATA_DIRECTORY / "s1ew_grd_geotiffs"

# EW GRD Medium resolution from the Copernicus Data Space Ecosystem (CDSE; see sar_toolbox/providers/cdse.py), in
# CDSE's Cloud-Optimized GeoTIFF copy (the whole archive from 2014 on): ~40% smaller than the original .SAFE,
# and readable in parts over HTTP, so crops don't need the whole file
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

S1EW_GRD = GrdSettings(
    mode="EW",
    label="Sentinel-1 EW GRDM",
    command="s1ew-grd",
    product_type=S1EW_GRD_PRODUCT_TYPE,
    granule_csv_path=S1EW_GRD_GRANULE_CSV_PATH,
    safe_path=S1EW_GRD_SAFE_PATH,
    geotiff_path=S1EW_GRD_GEOTIFF_PATH,
    pixel_size_m=S1EW_GRD_PIXEL_SIZE_M,
    speckle_enl=S1EW_GRD_SPECKLE_ENL,
    remote_max_pixels=S1EW_GRD_REMOTE_MAX_PIXELS,
)
