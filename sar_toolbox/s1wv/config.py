"""Sentinel-1 Wave mode (WV) settings: data folders, product type, multilooking, calibration and speckle level."""

from sar_toolbox.utils.variables import DATA_DIRECTORY

# DATA FOLDERS
S1WV_GRANULE_CSV_PATH = DATA_DIRECTORY / "s1wv_granule_files"
S1WV_SAFE_PATH = (
    DATA_DIRECTORY / "s1wv_safe_files"
)  # per-product folders, laid out like the .SAFE
S1WV_GEOTIFF_PATH = DATA_DIRECTORY / "s1wv_geotiffs"

# WV SLC vignettes from the Copernicus Data Space Ecosystem (CDSE; see sar_toolbox/providers/cdse.py)
S1WV_PRODUCT_TYPE = "WV_SLC__1S"  # WV is only distributed as SLC (and L2 OCN), not GRD
# Typical size of one vignette's measurement .tiff (85-110 MB), for s1wv-access --dry-run's estimate; the
# search doesn't give per-vignette sizes
S1WV_VIGNETTE_SIZE_MB = 100
# Multilook to about the resolution of IW GRDH (ground range, azimuth), so vignettes look like S1 GRD
S1WV_GRD_RESOLUTION_M = (20, 22)
# Pixel size of the geocoded (UTM) output; about the resolution after multilooking
S1WV_PIXEL_SIZE_M = 20
# Calibration constant IW GRDH products use to convert their DN to beta0 (radar brightness):
# beta0 = DN^2 / 474^2, the same everywhere in the image (from a GRDH calibration file, 2025). WV vignettes are
# scaled with it to "GRD-like DN", the values Cerulean's model reads from GRD.
S1_GRD_BETA0_CALIBRATION = 474.0
# Optional speckle filter (--lee/--kuan) for WV: the speckle level it assumes, as an equivalent number
# of looks (ENL) given as a fraction of the multilook count (lower smooths more). Neighbouring SLC pixels are
# correlated, so 5x5 looks act like ~9 independent ones (measured on a WV1 vignette in uniform areas: ENL ~6-10
# against a nominal 25)
S1WV_SPECKLE_ENL_FRACTION = 0.35
# A vignette's footprint (catalogue) and its annotation centre further apart than this mean the footprint
# order and the file order disagree; every vignette is then located from its annotation instead
S1WV_MAX_PAIRING_OFFSET_KM = 50
S1WV_ATTRIBUTION = "Contains modified Copernicus Sentinel data"
