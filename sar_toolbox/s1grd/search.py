"""
Search the CDSE catalogue for Sentinel-1 GRD scenes, IW GRDH or EW GRDM (--mode iw or --mode ew), one row per
product.
"""

import argparse
from dataclasses import dataclass
from datetime import UTC, date, datetime, timedelta

import polars as pl
from pyreqwest.client import SyncClientBuilder
from shapely.geometry import Polygon, box, shape

from sar_toolbox.providers import cdse
from sar_toolbox.s1grd.config import (
    MODES,
    S1_GRD_GRANULE_CSV_PATH,
    GrdSettings,
    mode_settings,
)
from sar_toolbox.utils.geometry import centre_lon_lat, unwrap_antimeridian
from sar_toolbox.utils.results import BaseSearchResult, parse_bbox
from sar_toolbox.utils.variables import (
    REQUEST_DATE,
    SEARCH_AOIS,
)

SCHEMA = {
    "Granule Name": pl.String,
    "Product Id": pl.String,
    "Platform": pl.String,
    "Product Start": pl.Datetime("us", "UTC"),
    "Polarization": pl.String,
    "Ascending or Descending?": pl.String,
    "Relative Orbit": pl.Int32,
    "Online": pl.Boolean,
    "Size MB": pl.Float64,
    "Center Lon": pl.Float64,
    "Center Lat": pl.Float64,
    "Footprint WKT": pl.String,
}


def odata_filter(settings: GrdSettings, aoi: Polygon, start: date, end: date) -> str:
    """Products of this type intersecting the AOI and starting between start and end (both inclusive, UTC)."""
    end_exclusive = end + timedelta(days=1)
    return (
        "Collection/Name eq 'SENTINEL-1'"
        " and Attributes/OData.CSC.StringAttribute/any("
        f"att:att/Name eq 'productType' and att/OData.CSC.StringAttribute/Value eq '{settings.product_type}')"
        f" and OData.CSC.Intersects(area=geography'SRID=4326;{aoi.wkt}')"
        f" and ContentDate/Start ge {start.isoformat()}T00:00:00.000Z"
        f" and ContentDate/Start lt {end_exclusive.isoformat()}T00:00:00.000Z"
    )


def dedupe_reprocessed(products: list[dict]) -> list[dict]:
    """
    Reprocessed copies differ only in the 4-character product ID before _COG.SAFE (or .SAFE); keep the most
    recently published.
    """
    latest: dict[str, dict] = {}
    for p in products:
        key = p["Name"].removesuffix(".SAFE").removesuffix("_COG")[:-5]
        if key not in latest or p["PublicationDate"] > latest[key]["PublicationDate"]:
            latest[key] = p
    return list(latest.values())


def scene_row(product: dict) -> dict:
    attrs = {a["Name"]: a["Value"] for a in product["Attributes"]}
    footprint = shape(product["GeoFootprint"])
    centre_lon, centre_lat = centre_lon_lat(footprint)
    return {
        "Granule Name": product["Name"].removesuffix(".SAFE"),
        "Product Id": product["Id"],
        "Platform": f"Sentinel-1{attrs.get('platformSerialIdentifier', '')}",
        "Product Start": datetime.fromisoformat(product["ContentDate"]["Start"]),
        "Polarization": attrs.get("polarisationChannels"),
        "Ascending or Descending?": attrs.get("orbitDirection"),
        "Relative Orbit": attrs.get("relativeOrbitNumber"),
        "Online": product["Online"],
        "Size MB": round(product["ContentLength"] / 1e6, 1),
        "Center Lon": centre_lon,
        "Center Lat": centre_lat,
        "Footprint WKT": unwrap_antimeridian(footprint).wkt,
    }


@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class SearchResult(BaseSearchResult):
    """Sentinel-1 IW GRDH or EW GRDM scenes found by search, with the search that found them."""

    mode: str  # "iw" or "ew"

    @property
    def label(self) -> str:
        return mode_settings(self.mode).label


def search(
    bbox: str,
    start: str,
    end: str,
    mode: str,
    request_info: str = REQUEST_DATE,
    location: str | None = None,
) -> SearchResult:
    """
    Scenes of mode "iw" (IW GRDH) or "ew" (EW GRDM) intersecting bbox ("min_lon,min_lat,max_lon,max_lat") between
    start and end (YYYY-MM-DD, inclusive), oldest first. Also saved as a CSV in S1_GRD_GRANULE_CSV_PATH, named for
    the product type. Returns a SearchResult: the scenes (.scenes) and the search's settings.
    """
    settings = mode_settings(mode)
    min_lon, min_lat, max_lon, max_lat = parse_bbox(bbox)
    aoi = box(min_lon, min_lat, max_lon, max_lat)

    with SyncClientBuilder().timeout(timedelta(seconds=120)).build() as client:
        products = cdse.search_products(
            client,
            odata_filter(
                settings, aoi, date.fromisoformat(start), date.fromisoformat(end)
            ),
        )
    products = dedupe_reprocessed(products)

    df = pl.DataFrame([scene_row(p) for p in products], schema=SCHEMA).sort(
        "Product Start"
    )

    location_part = f"_{location}" if location is not None else ""
    S1_GRD_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    csv_path = (
        S1_GRD_GRANULE_CSV_PATH
        / f"S1_{settings.product_type}{location_part}_granules_{start}-{end}_requestMade{request_info}.csv"
    )
    df.write_csv(csv_path)
    if df.is_empty():
        print(f"No {settings.label} scenes intersect this AOI in the date range.")
    offline = df.filter(~pl.col("Online")).height
    if offline:
        print(
            f"{offline} scenes are offline and can't be downloaded until CDSE restores them"
        )
    print(
        df.select(
            "Granule Name",
            "Product Start",
            "Polarization",
            "Ascending or Descending?",
            "Relative Orbit",
            "Online",
        )
    )
    return SearchResult(
        scenes=df,
        bbox=(min_lon, min_lat, max_lon, max_lat),
        start=start,
        end=end,
        location=location,
        csv_path=csv_path,
        mode=mode,
    )


def add_mode_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--mode",
        required=True,
        type=str.lower,
        choices=list(MODES),
        help="iw for IW GRDH (10 m) or ew for EW GRDM (40 m).",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Search the CDSE catalogue for a csv file of Sentinel-1 IW GRDH or EW GRDM scenes."
    )
    add_mode_argument(parser)
    aoi_group = parser.add_mutually_exclusive_group(required=True)
    aoi_group.add_argument(
        "--bbox",
        help="A bounding box defined as: 'min_lon,min_lat,max_lon,max_lat'",
    )
    aoi_group.add_argument(
        "--aoi",
        choices=sorted(SEARCH_AOIS),
        help="Named AOI from SEARCH_AOIS in sar_toolbox/utils/variables.py; its bbox is used.",
    )
    parser.add_argument(
        "--sd",
        "--start",
        "--s_date",
        dest="start",
        required=True,
        help="Start Date: YYYY-MM-DD",
    )
    parser.add_argument(
        "--ed",
        "--end",
        "--e_date",
        dest="end",
        required=True,
        help="End Date: YYYY-MM-DD (inclusive)",
    )
    parser.add_argument(
        "--location",
        default=None,
        help="Optional location label added to the output filename. Defaults to the --aoi name if given.",
    )
    args = parser.parse_args()
    bbox = SEARCH_AOIS[args.aoi]["bbox"] if args.aoi else args.bbox

    search(
        bbox=bbox,
        start=args.start,
        end=args.end,
        mode=args.mode,
        request_info=datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ"),
        location=args.location or args.aoi,
    )
