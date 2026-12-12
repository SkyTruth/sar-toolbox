import argparse
from dataclasses import dataclass
from datetime import UTC, date, datetime, timedelta

import polars as pl
import shapely
from pyreqwest.client import SyncClientBuilder
from shapely.geometry import shape
from shapely.geometry.base import BaseGeometry

from sar_toolbox.providers import cdse
from sar_toolbox.s1wv.config import (
    S1WV_DEFAULT_SOURCE,
    S1WV_GRANULE_CSV_PATH,
    S1WV_PRODUCT_TYPE,
)
from sar_toolbox.s1wv.download import download_each_vignette
from sar_toolbox.utils.geometry import centre_lon_lat, unwrap_antimeridian
from sar_toolbox.utils.results import (
    AoiInput,
    BaseSearchResult,
    query_geometry,
    resolve_aoi,
)
from sar_toolbox.utils.variables import (
    REQUEST_DATE,
    SEARCH_AOIS,
)

# One row per vignette: a WV product holds ~10-180 vignettes (~20 x 20 km, ~100 km apart along the orbit),
# and only those that intersect the AOI are listed
SCHEMA = {
    "Granule Name": pl.String,
    "Vignette": pl.Int32,
    "Product Id": pl.String,
    "Platform": pl.String,
    "Product Start": pl.Datetime("us", "UTC"),
    "Polarization": pl.String,
    "Orbit Direction": pl.String,
    "Relative Orbit": pl.Int32,
    "Online": pl.Boolean,
    "Center Lon": pl.Float64,
    "Center Lat": pl.Float64,
    "Footprint WKT": pl.String,
}


def odata_filter(aoi: BaseGeometry, start: date, end: date) -> str:
    """WV SLC products intersecting the AOI and starting between start and end (both inclusive, UTC)."""
    end_exclusive = end + timedelta(days=1)
    return (
        "Collection/Name eq 'SENTINEL-1'"
        " and Attributes/OData.CSC.StringAttribute/any("
        f"att:att/Name eq 'productType' and att/OData.CSC.StringAttribute/Value eq '{S1WV_PRODUCT_TYPE}')"
        f" and OData.CSC.Intersects(area=geography'SRID=4326;{aoi.wkt}')"
        f" and ContentDate/Start ge {start.isoformat()}T00:00:00.000Z"
        f" and ContentDate/Start lt {end_exclusive.isoformat()}T00:00:00.000Z"
    )


def dedupe_reprocessed(products: list[dict]) -> list[dict]:
    """Reprocessed copies differ only in the final 4-character product ID; keep the most recently published."""
    latest: dict[str, dict] = {}
    for p in products:
        key = p["Name"].removesuffix(".SAFE")[:-5]
        if key not in latest or p["PublicationDate"] > latest[key]["PublicationDate"]:
            latest[key] = p
    return list(latest.values())


def vignette_rows(product: dict, aoi: BaseGeometry) -> list[dict]:
    """The product's vignettes that intersect the AOI. Footprint parts are in acquisition order, so a part's
    index is the vignette number s1wv.download uses to find its measurement file (and checks against the annotation)."""
    attrs = {a["Name"]: a["Value"] for a in product["Attributes"]}
    name = product["Name"].removesuffix(".SAFE")
    parts = shapely.get_parts(shape(product["GeoFootprint"]))
    rows = []
    for i, part in enumerate(parts):
        footprint = unwrap_antimeridian(part)
        if not footprint.intersects(aoi):
            continue
        centre_lon, centre_lat = centre_lon_lat(part)
        rows.append(
            {
                "Granule Name": name,
                "Vignette": i,
                "Product Id": product["Id"],
                "Platform": f"Sentinel-1{attrs.get('platformSerialIdentifier', '')}",
                "Product Start": datetime.fromisoformat(
                    product["ContentDate"]["Start"]
                ),
                "Polarization": attrs.get("polarisationChannels"),
                "Orbit Direction": attrs.get("orbitDirection"),
                "Relative Orbit": attrs.get("relativeOrbitNumber"),
                "Online": product["Online"],
                "Center Lon": centre_lon,
                "Center Lat": centre_lat,
                "Footprint WKT": footprint.wkt,
            }
        )
    return rows


@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class SearchResult(BaseSearchResult):
    """Sentinel-1 WV vignettes found by search (one row each in .scenes), with the search that found them."""

    label = "Sentinel-1 WV"
    row_noun = "vignettes"
    key_columns = ("Granule Name", "Vignette")

    def acquisition_date(self) -> pl.Expr:
        return pl.col("Product Start").dt.date()

    def download(
        self, source: str = S1WV_DEFAULT_SOURCE, workers: int | None = None
    ) -> "SearchResult":
        """
        Download each vignette's measurement .tiff and XMLs (~100 MB) to the data folder, from ASF (source="asf",
        the default; needs EARTHDATA_TOKEN) or CDSE (source="cdse"; needs CDSE_USERNAME and CDSE_PASSWORD, and
        can't download vignettes whose product is offline, so filter(pl.col("Online")) first). Up to `workers`
        vignettes download at a time, with a progress bar (default: 8 from ASF, 4 from CDSE, which allows at most
        4). Returns a new result whose .scenes has a "File" column with each vignette's measurement file (already
        there or just downloaded; empty if it failed), and .files lists them.
        """
        paths = download_each_vignette(self.scenes, source=source, workers=workers)
        files = {key: {"File": path} for key, path in paths.items() if path is not None}
        return self._with_files(files, ["File"])


def search(
    aoi: AoiInput,
    start: str,
    end: str,
    request_info: str = REQUEST_DATE,
    location: str | None = None,
) -> SearchResult:
    """
    Sentinel-1 WV vignettes intersecting aoi (a SEARCH_AOIS name, a bbox string or tuple, or a shapely geometry in
    lon/lat) in products starting between start and end (YYYY-MM-DD, inclusive), one row per vignette, oldest
    first. Also saved as a CSV in S1WV_GRANULE_CSV_PATH; location labels its name (defaults to the AOI's name, if
    given by name). Returns a SearchResult: the vignettes (.scenes) and the search's settings.
    """
    aoi, name = resolve_aoi(aoi)
    location = location or name

    with SyncClientBuilder().timeout(timedelta(seconds=120)).build() as client:
        products = cdse.search_products(
            client,
            odata_filter(
                query_geometry(aoi), date.fromisoformat(start), date.fromisoformat(end)
            ),
        )
    products = dedupe_reprocessed(products)

    rows = [row for p in products for row in vignette_rows(p, aoi)]
    df = pl.DataFrame(rows, schema=SCHEMA).sort("Product Start", "Vignette")

    location_part = f"_{location}" if location is not None else ""
    S1WV_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    csv_path = (
        S1WV_GRANULE_CSV_PATH
        / f"S1_{S1WV_PRODUCT_TYPE.rstrip('_')}{location_part}_vignettes_{start}-{end}_requestMade{request_info}.csv"
    )
    df.write_csv(csv_path)
    if df.is_empty():
        print(
            f"No WV vignettes intersect this AOI in the date range ({len(products)} WV products pass over its "
            "bbox, but their vignettes miss it). WV only images the open ocean, in ~20 km vignettes ~100 km "
            "apart, so a small AOI is often missed; a larger AOI or a longer date range helps."
        )
    offline = df.filter(~pl.col("Online")).height
    if offline:
        print(
            f"{offline} vignettes are in products offline at CDSE: --source cdse can't download them until CDSE "
            "restores them (ASF, the default, isn't affected)"
        )
    print(
        df.select(
            "Granule Name",
            "Vignette",
            "Product Start",
            "Polarization",
            "Center Lon",
            "Center Lat",
            "Online",
        )
    )

    return SearchResult(
        scenes=df,
        aoi=aoi,
        start=start,
        end=end,
        location=location,
        csv_path=csv_path,
        n_found=df.height,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Search the CDSE catalogue for a csv file of Sentinel-1 Wave mode (WV) SLC vignettes."
    )
    aoi_group = parser.add_mutually_exclusive_group(required=True)
    aoi_group.add_argument(
        "--bbox",
        help=("A bounding box defined as: 'min_lon,min_lat,max_lon,max_lat'"),
    )
    aoi_group.add_argument(
        "--aoi",
        choices=sorted(SEARCH_AOIS),
        help=(
            "Named AOI from SEARCH_AOIS in sar_toolbox/utils/variables.py; its bbox is used."
        ),
    )
    parser.add_argument(
        "--sd",
        "--start",
        "--s_date",
        dest="start",
        required=True,
        help=("Start Date: YYYY-MM-DD"),
    )
    parser.add_argument(
        "--ed",
        "--end",
        "--e_date",
        dest="end",
        required=True,
        help=("End Date: YYYY-MM-DD (inclusive)"),
    )
    parser.add_argument(
        "--location",
        default=None,
        help="Optional location label added to the output filename. Defaults to the --aoi name if given.",
    )

    args = parser.parse_args()

    request_date = datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ")

    search(
        aoi=args.aoi or args.bbox,
        start=args.start,
        end=args.end,
        request_info=request_date,
        location=args.location,
    )


if __name__ == "__main__":
    main()
