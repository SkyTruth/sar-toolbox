"""ALOS-2 PALSAR-2 settings: data folders, JAXA's L2.2 bucket, orbit model, calibration and remote-read limits."""

from datetime import date

from sar_toolbox.utils.variables import DATA_DIRECTORY

# DATA FOLDERS
ALOS2_GRANULE_CSV_PATH = DATA_DIRECTORY / "alos2_granule_files"
ALOS2_TIF_PATH = DATA_DIRECTORY / "alos2_tif_scenes"
ALOS2_GEOTIFF_PATH = DATA_DIRECTORY / "alos2_geotiffs"

# JAXA VARIABLES
# PALSAR-2 ScanSAR L2.2 on JAXA's public S3 bucket (no credentials needed)
JAXA_L22_BUCKET_URL = "https://jaxaalos2.s3.us-west-2.amazonaws.com"
JAXA_L22_PREFIX = "palsar2/L2.2/2025/"  # full global archive, Aug 2014 to present
# Scenes processed (alos2-access) or files downloaded (alos2-download, SearchResult.download()) in parallel by default
ALOS2_DOWNLOAD_WORKERS = 4
# Orbit number grows linearly with time (207 revolutions per 14-day repeat); fit is within +/-9 orbits
ALOS2_ORBIT_REF_DATE = date(2014, 8, 4)
ALOS2_ORBIT_REF = 1069
ALOS2_ORBITS_PER_DAY = 207 / 14
ALOS2_ORBIT_PAD = 15
ALOS2_CAL_DB = -83.0  # gamma0 dB = 10*log10(DN^2) - 83
ALOS2_MODES = ["WBD", "WWD", "WBS", "WWS", "VBD"]
ALOS2_HH_ONLY_MODES = {"WBS", "WWS"}
ALOS2_MASK_DROP = (2, 3, 5)  # MSK values: 2 layover, 3 shadow, 5 invalid
ALOS2_ATTRIBUTION = "©JAXA"
# L2.2 GeoTIFF pixel size
ALOS2_PIXEL_SIZE_M = 25
# Equivalent number of looks of L2.2 gamma0 for the optional speckle filter (--lee/--kuan/--refined-lee), measured
# with sar_toolbox.processing.speckle.estimate_enl on 181 uniform open-sea blocks (51 km each) in six 2025-26 WBD
# and WBS scenes, HH and HV: median 7.2, 10-90% 5.5-8.9. It varies across the swath (~5.5 to ~9.5 within one
# frame, the same in HH and HV, likely ScanSAR subswaths), so this is a compromise.
ALOS2_SPECKLE_ENL = 7
# Largest crop (output pixels per HH/HV file) that alos2.access reads remotely; bigger crops download whole files.
# Each polarization is its own file, so both routes scale with the number of polarizations and the limit is per file.
# Timed at ~24 MB/s from JAXA's bucket: remote ~1.3 s + 0.42 s per Mpx vs ~17 s download + 0.18 s per Mpx convert,
# so they break even near 65 Mpx per file. 50 Mpx (~175 km box at 25 m) leaves margin for faster downloads.
ALOS2_REMOTE_MAX_PIXELS = 50_000_000
