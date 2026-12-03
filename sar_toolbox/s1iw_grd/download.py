"""Download Sentinel-1 IW GRDH scenes from CDSE (code shared with the other GRD mode, in sar_toolbox/s1grd/download.py)."""

from functools import partial

from sar_toolbox.s1grd import download
from sar_toolbox.s1iw_grd.config import S1IW_GRD

# download_scenes(granules, polarizations=None) -> measurement .tiff paths, XMLs beside them in the .SAFE layout
download_scenes = partial(download.download_scenes, S1IW_GRD)
main = partial(download.main, S1IW_GRD)

if __name__ == "__main__":
    main()
