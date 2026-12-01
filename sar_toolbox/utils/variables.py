"""
Settings shared by every sensor: .env loading (and every value read from it), repo paths, AOIs.
Each sensor's own settings are in its config.py (sar_toolbox/nisar/config.py, ...); each data provider's
URLs are in sar_toolbox/providers/.
"""

import os
from datetime import UTC, datetime
from pathlib import Path

from dotenv import load_dotenv

# Load variables from the .env file
load_dotenv(Path(__file__).resolve().parents[2] / ".env")

# TOKEN FOR EARTH DATA LOGIN (NISAR via ASF)
EARTHDATA_TOKEN = os.getenv("EARTHDATA_TOKEN")
EARTHDATA_TOKEN_DATE = os.getenv("EARTHDATA_TOKEN_DATE")
EARTHDATA_USERNAME = os.getenv("EARTHDATA_USERNAME")
EARTHDATA_PASSWORD = os.getenv("EARTHDATA_PASSWORD")

# CDSE LOGIN (Sentinel-1 WV)
CDSE_USERNAME = os.getenv("CDSE_USERNAME")
CDSE_PASSWORD = os.getenv("CDSE_PASSWORD")

# Default window of the optional speckle filter (--lee or --kuan), for every sensor
SPECKLE_WINDOW = 5

# DATE AND TIME (UTC) OF DATA REQUEST
REQUEST_DATE = datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ")

# REPO STRUCTURE
REPO_ROOT = Path(__file__).resolve().parents[2]
ARCHIVE_PATH = REPO_ROOT / "archive"
DATA_DIRECTORY = REPO_ROOT / "data"

# Define Test AOIs, always available
SEARCH_AOIS = {
    "wva-test-area": {"bbox": "-82.233966,37.994819,-81.8204,38.254771"},
    "drc-test-area": {"bbox": "11.173938,-6.499376,11.718339,-5.954592"},
    "indian-ocean-test-area": {"bbox": "87.547812,5.546815,88.452932,6.45293"},
    "leaky-infrastructure-70111": {"point": "5.312,4.803", "buffer_km": 20},
    # Timor Sea, off NW Australia: a Sentinel-1 WV1 vignette repeats here every 12 days (S1A, 2025)
    "s1wv-timor-sea-test-area": {"point": "116.596,-12.772", "buffer_km": 10},
}

# Import AOIs from git-ignored file (sar_toolbox/utils/aois.py); same names override the test ones
try:
    from sar_toolbox.utils.aois import SEARCH_AOIS as LOCAL_AOIS

    SEARCH_AOIS |= LOCAL_AOIS
except ImportError:
    pass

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
