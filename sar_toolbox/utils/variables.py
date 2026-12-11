"""
Settings shared by every sensor: .env loading (and every value read from it), repo and data paths, AOIs.
Each sensor's own settings are in its config.py (sar_toolbox/nisar/config.py, ...); each data provider's
URLs are in sar_toolbox/providers/.
"""

import os
import runpy
from datetime import UTC, datetime
from pathlib import Path

from dotenv import load_dotenv

# REPO STRUCTURE
# Run from a clone (uv sync, or pip install -e), the package sits in the repo next to pyproject.toml; installed
# as a copy (pip install from GitHub), it sits in site-packages and there is no repo
_PACKAGE_PARENT = Path(__file__).resolve().parents[2]
REPO_ROOT = _PACKAGE_PARENT if (_PACKAGE_PARENT / "pyproject.toml").is_file() else None

# Load variables from a .env in the folder commands are run from, then (from a clone) the repo's .env.
# Values already set in the environment win, then the first .env that sets them.
load_dotenv(Path.cwd() / ".env")
if REPO_ROOT:
    load_dotenv(REPO_ROOT / ".env")

# DATA FOLDER, for every download, search CSV and GeoTIFF (each sensor uses its own subfolders, see its
# config.py). Set SAR_TOOLBOX_DATA_DIR to choose it; from a clone it defaults to <repo>/data. An installed copy
# has no sensible default (it would land inside site-packages), so the folder must be chosen.
DATA_DIRECTORY_SETTING = "SAR_TOOLBOX_DATA_DIR"
if os.getenv(DATA_DIRECTORY_SETTING):
    DATA_DIRECTORY = Path(os.environ[DATA_DIRECTORY_SETTING]).expanduser().resolve()
elif REPO_ROOT:
    DATA_DIRECTORY = REPO_ROOT / "data"
else:
    raise RuntimeError(
        f"sar-toolbox needs a folder for its downloads and outputs: set {DATA_DIRECTORY_SETTING} to a folder only "
        f"sar-toolbox uses, e.g. `export {DATA_DIRECTORY_SETTING}=~/sar-toolbox-data`, or add the line "
        f"`{DATA_DIRECTORY_SETTING}=~/sar-toolbox-data` to a .env file in the folder you run it from."
    )

# TOKEN FOR EARTH DATA LOGIN (downloads from ASF: NISAR, and Sentinel-1 WV by default)
EARTHDATA_TOKEN = os.getenv("EARTHDATA_TOKEN")
EARTHDATA_TOKEN_DATE = os.getenv("EARTHDATA_TOKEN_DATE")
EARTHDATA_USERNAME = os.getenv("EARTHDATA_USERNAME")
EARTHDATA_PASSWORD = os.getenv("EARTHDATA_PASSWORD")

# CDSE LOGIN (Sentinel-1 IW and EW, and WV downloads with --source cdse)
CDSE_USERNAME = os.getenv("CDSE_USERNAME")
CDSE_PASSWORD = os.getenv("CDSE_PASSWORD")

# Default window of the optional speckle filter (--lee or --kuan), for every sensor
SPECKLE_WINDOW = 5

# DATE AND TIME (UTC) OF DATA REQUEST
REQUEST_DATE = datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ")

# Define Test AOIs, always available
SEARCH_AOIS = {
    "wva-test-area": {"bbox": "-82.233966,37.994819,-81.8204,38.254771"},
    "drc-test-area": {"bbox": "11.173938,-6.499376,11.718339,-5.954592"},
    "indian-ocean-test-area": {"bbox": "87.547812,5.546815,88.452932,6.45293"},
    "leaky-infrastructure-70111": {"point": "5.312,4.803", "buffer_km": 20},
    # Timor Sea, off NW Australia: a Sentinel-1 WV1 vignette repeats here every 12 days (S1A, 2025)
    "s1wv-timor-sea-test-area": {"point": "116.596,-12.772", "buffer_km": 10},
}

# Import AOIs from git-ignored file (sar_toolbox/utils/aois.py, in a clone); same names override the test ones
try:
    from sar_toolbox.utils.aois import SEARCH_AOIS as LOCAL_AOIS

    SEARCH_AOIS |= LOCAL_AOIS
except ImportError:
    pass

# ...and from aois.py in the data folder (where an installed copy keeps them, since it has no repo to put
# sar_toolbox/utils/aois.py in); same names override both of the above
DATA_AOIS_PATH = DATA_DIRECTORY / "aois.py"
if DATA_AOIS_PATH.is_file():
    # Run the file rather than importing it, so Python doesn't write a __pycache__ into the data folder
    SEARCH_AOIS |= runpy.run_path(str(DATA_AOIS_PATH))["SEARCH_AOIS"]

# AOIs given as "point" (lon,lat) + "buffer_km" get their bbox from the point; it takes precedence over any "bbox"
if any("point" in aoi for aoi in SEARCH_AOIS.values()):
    # geopandas is slow to import, so only load it when an AOI needs it
    from sar_toolbox.utils.generate_aoi_details import point_to_bbox

    for name, aoi in SEARCH_AOIS.items():
        if "point" in aoi:
            if "buffer_km" not in aoi:
                raise ValueError(f'AOI "{name}" has a "point" but no "buffer_km"')
            lon, lat = (float(v) for v in aoi["point"].split(","))
            aoi["bbox"] = point_to_bbox(lon, lat, aoi["buffer_km"])

for name, aoi in SEARCH_AOIS.items():
    if "bbox" not in aoi:
        raise ValueError(f'AOI "{name}" needs a "bbox", or a "point" and "buffer_km"')
