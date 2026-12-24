import argparse
import math

import geopandas as gpd
from rasterio.crs import CRS
from rasterio.errors import CRSError
from rasterio.warp import transform_bounds
from shapely.affinity import translate
from shapely.geometry import Polygon


def epsg_crs(value: str) -> str:
    """argparse type for --crs: an EPSG code (EPSG:4326, epsg:4326 or 4326), returned as 'EPSG:<code>'."""
    try:
        code = CRS.from_user_input(int(value) if value.isdigit() else value).to_epsg()
    except CRSError:
        code = None
    if code is None:
        raise argparse.ArgumentTypeError(
            f"not an EPSG code: {value!r} (e.g. EPSG:4326)"
        )
    return f"EPSG:{code}"


def utm_crs(lon: float, lat: float) -> CRS:
    """The WGS 84 UTM zone CRS containing a lon/lat point."""
    zone = int((lon + 180) // 6) + 1
    return CRS.from_epsg((32600 if lat >= 0 else 32700) + zone)


def crop_pixels(bbox: list[float], pixel_size_m: float) -> int:
    """Approximate output pixels for a lon/lat bbox, measured in the UTM zone of its center (as NISAR grids are)."""
    lon = (bbox[0] + bbox[2]) / 2
    lat = (bbox[1] + bbox[3]) / 2
    west, south, east, north = transform_bounds("EPSG:4326", utm_crs(lon, lat), *bbox)
    return round((east - west) / pixel_size_m) * round((north - south) / pixel_size_m)


def haversine_km(lon1, lat1, lon2, lat2) -> float:
    """Great-circle distance in km between two lon/lat points."""
    lon1, lat1, lon2, lat2 = map(math.radians, (lon1, lat1, lon2, lat2))
    a = (
        math.sin((lat2 - lat1) / 2) ** 2
        + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2
    )
    return 2 * 6371.0 * math.asin(math.sqrt(a))


def unwrap_antimeridian(geom):
    """A footprint crossing the antimeridian comes back ~360 deg wide; unwrap and keep a copy on each side."""
    min_x, _, max_x, _ = geom.bounds
    if max_x - min_x <= 180:
        return geom
    unwrapped = Polygon([(x + 360 if x < 0 else x, y) for x, y in geom.exterior.coords])
    return unwrapped.union(translate(unwrapped, xoff=-360))


def centre_lon_lat(geom) -> tuple[float, float]:
    """A footprint's centre; one crossing the antimeridian is unwrapped first (a single copy, unlike
    unwrap_antimeridian) and its longitude wrapped back into -180..180."""
    min_x, _, max_x, _ = geom.bounds
    if max_x - min_x > 180:
        geom = Polygon([(x + 360 if x < 0 else x, y) for x, y in geom.exterior.coords])
    c = geom.centroid
    return (c.x + 180) % 360 - 180, c.y


def footprints(df) -> gpd.GeoDataFrame:
    """
    A search or lookup table (any sensor's, with a "Footprint WKT" column) as a GeoDataFrame in lon/lat
    (EPSG:4326): one row per scene, its other columns kept, its footprint as the geometry. A footprint crossing
    the antimeridian is two copies, one each side of +-180 deg (see unwrap_antimeridian), so it maps correctly
    but measures twice its area.
    """
    return gpd.GeoDataFrame(
        # Rows as plain Python values, which needs no pyarrow (unlike DataFrame.to_pandas)
        df.drop("Footprint WKT").to_dicts(),
        geometry=gpd.GeoSeries.from_wkt(df["Footprint WKT"].to_list()),
        crs="EPSG:4326",
    )
