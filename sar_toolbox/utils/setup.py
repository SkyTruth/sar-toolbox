"""
One-time setup. Run from the repo root (or, for an installed copy, anywhere once SAR_TOOLBOX_DATA_DIR is set):

    uv run sar-setup

Creates any files or directories that are missing (or needed .git-ignores). Will NOT overwrite any pre-existing versions.
From a clone:
- .env (copied from .env.default)
- sar_toolbox/utils/aois.py (empty SEARCH_AOIS template)
- archive/, and each sensor's folders in data/ (data/nisar_granule_files/, data/nisar_h5_scenes/, ...)
From an installed copy (no repo, so no .env.default or archive/):
- <data folder>/aois.py (empty SEARCH_AOIS template)
- each sensor's folders in the data folder
"""

import shutil
from pathlib import Path

from sar_toolbox.alos2.config import (
    ALOS2_GEOTIFF_PATH,
    ALOS2_GRANULE_CSV_PATH,
    ALOS2_TIF_PATH,
)
from sar_toolbox.nisar.config import (
    NISAR_GEOTIFF_PATH,
    NISAR_GRANULE_CSV_PATH,
    NISAR_H5_PATH,
)
from sar_toolbox.s1ew_grd.config import (
    S1EW_GRD_GEOTIFF_PATH,
    S1EW_GRD_GRANULE_CSV_PATH,
    S1EW_GRD_SAFE_PATH,
)
from sar_toolbox.s1iw_grd.config import (
    S1IW_GRD_GEOTIFF_PATH,
    S1IW_GRD_GRANULE_CSV_PATH,
    S1IW_GRD_SAFE_PATH,
)
from sar_toolbox.s1wv.config import (
    S1WV_GEOTIFF_PATH,
    S1WV_GRANULE_CSV_PATH,
    S1WV_SAFE_PATH,
)
from sar_toolbox.utils.variables import (
    DATA_AOIS_PATH,
    DATA_DIRECTORY,
    REPO_ROOT,
)

# Git-ignored scratch folder for old snippets and throw-away tests; only made in a clone
ARCHIVE_PATH = REPO_ROOT / "archive" if REPO_ROOT else None

AOIS_TEMPLATE = """\
# AOIs. These are git-ignored.
# Format: "aoi-name": {"bbox": "min_lon,min_lat,max_lon,max_lat"},
#     or: "aoi-name": {"point": "lon,lat", "buffer_km": 10},  (bbox computed from the point)

SEARCH_AOIS = {
}
"""


def shown(path: Path) -> str:
    """Path relative to the repo when there is one (as before), otherwise in full."""
    if REPO_ROOT and path.is_relative_to(REPO_ROOT):
        return str(path.relative_to(REPO_ROOT))
    return str(path)


def make_env() -> None:
    if REPO_ROOT is None:
        print(
            "skipped: .env (installed copy: put EARTHDATA_TOKEN / CDSE_USERNAME / CDSE_PASSWORD in a .env in the "
            "folder you run commands from, or set them as environment variables)"
        )
        return
    env = REPO_ROOT / ".env"
    if env.exists():
        print("exists:  .env (left unchanged)")
    else:
        shutil.copy(REPO_ROOT / ".env.default", env)
        print("created: .env (add your EARTHDATA_TOKEN and CDSE login)")


def make_aois() -> None:
    # In a clone, next to this file; an installed copy keeps them in the data folder instead of site-packages
    aois = Path(__file__).resolve().parent / "aois.py" if REPO_ROOT else DATA_AOIS_PATH
    # Where AOIs lived before the sar_toolbox package (only possible in a clone)
    old = REPO_ROOT / "utils" / "aois.py" if REPO_ROOT else None
    if aois.exists():
        print(f"exists:  {shown(aois)} (left unchanged)")
        if old and old.exists():
            print(
                f"note:    utils/aois.py is no longer read; move any AOIs left in it to {shown(aois)}"
            )
    elif old and old.exists():
        shutil.copy2(old, aois)
        print(
            f"created: {shown(aois)} (copied from utils/aois.py, which is no longer read)"
        )
    else:
        aois.parent.mkdir(parents=True, exist_ok=True)
        aois.write_text(AOIS_TEMPLATE)
        print(f"created: {shown(aois)} (add your AOIs)")


def make_dirs() -> None:
    print(f"data folder: {DATA_DIRECTORY}")
    for folder in (
        *([ARCHIVE_PATH] if ARCHIVE_PATH else []),
        NISAR_GRANULE_CSV_PATH,
        NISAR_H5_PATH,
        NISAR_GEOTIFF_PATH,
        ALOS2_GRANULE_CSV_PATH,
        ALOS2_TIF_PATH,
        ALOS2_GEOTIFF_PATH,
        S1WV_GRANULE_CSV_PATH,
        S1WV_SAFE_PATH,
        S1WV_GEOTIFF_PATH,
        S1IW_GRD_GRANULE_CSV_PATH,
        S1IW_GRD_SAFE_PATH,
        S1IW_GRD_GEOTIFF_PATH,
        S1EW_GRD_GRANULE_CSV_PATH,
        S1EW_GRD_SAFE_PATH,
        S1EW_GRD_GEOTIFF_PATH,
    ):
        if folder.exists():
            print(f"exists:  {shown(folder)}")
        else:
            folder.mkdir(parents=True)
            print(f"created: {shown(folder)}")


def main() -> None:
    make_env()
    make_aois()
    make_dirs()


if __name__ == "__main__":
    main()
