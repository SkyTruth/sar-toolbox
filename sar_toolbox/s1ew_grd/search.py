"""Search the CDSE catalogue for Sentinel-1 EW GRDM scenes (code shared with the other GRD mode, in sar_toolbox/s1grd/search.py)."""

from functools import partial

from sar_toolbox.s1ew_grd.config import S1EW_GRD
from sar_toolbox.s1grd import search

# search_scenes(bbox, start, end, request_info=..., location=None) -> polars DataFrame, one row per scene
search_scenes = partial(search.search_scenes, S1EW_GRD)
main = partial(search.main, S1EW_GRD)

if __name__ == "__main__":
    main()
