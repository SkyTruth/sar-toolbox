"""Search, crop or download, and convert Sentinel-1 IW GRDH scenes in one run (code in sar_toolbox/s1grd/access.py)."""

from functools import partial

from sar_toolbox.s1grd import access
from sar_toolbox.s1iw_grd.config import S1IW_GRD

main = partial(access.main, S1IW_GRD)

if __name__ == "__main__":
    main()
