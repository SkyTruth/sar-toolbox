"""Convert Sentinel-1 IW GRDH measurement files to GeoTIFFs (code shared with the other GRD mode, in sar_toolbox/s1grd/convert.py)."""

from functools import partial

from sar_toolbox.s1grd import convert
from sar_toolbox.s1iw_grd.config import S1IW_GRD

# convert_scene_to_geotiff(source, quantity="sigma0", db=False, bbox=None, aoi_name="crop", out_dir=None,
# overwrite=False, dst_crs=None, speckle=None, remove_tiff=False, auth=None) -> GeoTIFF path
convert_scene_to_geotiff = partial(convert.convert_scene_to_geotiff, S1IW_GRD)
convert_scenes_to_geotiff = partial(convert.convert_scenes_to_geotiff, S1IW_GRD)
main = partial(convert.main, S1IW_GRD)

if __name__ == "__main__":
    main()
