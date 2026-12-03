"""Search, crop or download, and convert Sentinel-1 EW GRDM scenes in one run (code in sar_toolbox/s1grd/access.py)."""

from functools import partial

from sar_toolbox.s1ew_grd.config import S1EW_GRD
from sar_toolbox.s1grd import access

main = partial(access.main, S1EW_GRD)

if __name__ == "__main__":
    main()
