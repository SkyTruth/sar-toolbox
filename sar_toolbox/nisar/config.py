"""NISAR settings: data folders, ASF search defaults, product layouts and remote-read limits."""

from sar_toolbox.utils.variables import DATA_DIRECTORY

# DATA FOLDERS
NISAR_GRANULE_CSV_PATH = DATA_DIRECTORY / "nisar_granule_files"
NISAR_GEOTIFF_PATH = DATA_DIRECTORY / "nisar_geotiffs"
NISAR_H5_PATH = DATA_DIRECTORY / "nisar_h5_scenes"

# ASF SEARCH DEFAULTS (the ASF API itself is in sar_toolbox/providers/asf.py)
NISAR_DATASET = "NISAR"
NISAR_DEFAULT_PROCESSING_LEVEL = "GCOV"
# Product types search and scenes_from_ids accept
NISAR_PROCESSING_LEVELS = ["GSLC", "GOFF", "GCOV", "GUNW", "SME2"]
# To consider: L1 RSLC isn't offered here (search's --processing-level choices are all L2/L3). Every acquisition is
# processed to RSLC, while L2 products may not exist for all of them, and RSLC may be published sooner, so it
# could be worth adding (e.g. for coverage analyses).
NISAR_DATA_MATURITY = "PROVISIONAL"

# Granules downloaded in parallel by default (nisar-download, SearchResult.download()). Whole .h5 files share the
# connection's bandwidth, so more workers gain little, and each needs several GB of disk while it downloads.
NISAR_DOWNLOAD_WORKERS = 4

# TESTING VARIABLES
TEST_URL = "https://nisar.asf.earthdatacloud.nasa.gov/NISAR/NISAR_L2_GCOV_PROVISIONAL_V1/NISAR_L2_PR_GCOV_029_026_D_069_4005_DHDH_A_20260827T001756_20260827T001830_P05023_N_F_J_001/NISAR_L2_PR_GCOV_029_026_D_069_4005_DHDH_A_20260827T001756_20260827T001830_P05023_N_F_J_001.h5"
TEST_XML_URL = "https://nisar.asf.earthdatacloud.nasa.gov/NISAR/NISAR_L2_GCOV_PROVISIONAL_V1/NISAR_L2_PR_GCOV_029_026_D_069_4005_DHDH_A_20260827T001756_20260827T001830_P05023_N_F_J_001/NISAR_L2_PR_GCOV_029_026_D_069_4005_DHDH_A_20260827T001756_20260827T001830_P05023_N_F_J_001.h5.iso.xml"

# GCOV grid pixel size per frequency (from the product files)
NISAR_GCOV_PIXEL_SIZE_M = {"A": 10, "B": 80}
# Nominal GCOV frame width/height, for sizing uncropped reads
NISAR_GCOV_SCENE_SIZE_M = 335_000
# Maximum number of pixels to read remotely from NISAR's ASF bucket (per polarization file)
NISAR_REMOTE_MAX_PIXELS = 60_000_000

# NISAR PROCESSING DATA (where each product's data lives inside the .h5, how to name the output, its nodata value,
# and the equivalent number of looks (ENL) the optional speckle filter assumes per frequency; None = --lee/--kuan
# doesn't apply). GCOV ENLs were measured as mean^2 / variance in 11x11 blocks (90th percentile) on 2026 scenes;
# the product's own numberOfLooks layer gives a similar nominal count (~4.7 for A, ~38 for B). GSLC is single-look.
NISAR_PROCESSING_INFO = {
    "GSLC": {
        "grid": "/science/LSAR/GSLC/grids/frequency{frequency}",
        "dataset": "{polarization}",
        "suffix": "freq{frequency}_{polarization}_intensity",
        "default_polarization": "HH",  # HH or HV
        "nodata": float("nan"),
        "db_accepted": True,
        "speckle_enl": {"A": 1, "B": 1},
    },
    "GCOV": {
        "grid": "/science/LSAR/GCOV/grids/frequency{frequency}",
        "dataset": "{polarization}",
        "suffix": "freq{frequency}_{polarization}",
        "default_polarization": "HHHH",  # HHHH or HVHV
        "nodata": float("nan"),
        "db_accepted": True,
        "speckle_enl": {"A": 4, "B": 28},
    },
    "GUNW": {
        "grid": "/science/LSAR/GUNW/grids/frequency{frequency}/wrappedInterferogram",
        "dataset": "{polarization}/coherenceMagnitude",
        "suffix": "freq{frequency}_{polarization}_coherence",
        "default_polarization": "HH",  # HH or HV
        "nodata": float("nan"),
        "db_accepted": False,
        "speckle_enl": None,  # coherence, not intensity
    },
    "SME2": {
        "grid": "/science/LSAR/SME2/grids",
        "dataset": "soilMoisture",
        "suffix": "soilMoisture",
        "default_polarization": None,
        "nodata": -9999.0,
        "db_accepted": False,
        "speckle_enl": None,  # soil moisture, not intensity
    },
}
