"""
Search the CDSE catalogue for Sentinel-1 Wave mode (WV) SLC vignettes, one row per vignette: by AOI and dates
(search_vignettes) or by product or vignette name (vignettes_from_ids).
"""

import argparse
import io
import re
import xml.etree.ElementTree as ET
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, date, datetime, timedelta

import polars as pl
import shapely
from pyreqwest.client import SyncClientBuilder
from pyreqwest.exceptions import RequestError
from shapely.geometry import Polygon, box, shape

from sar_toolbox.providers import asf, cdse
from sar_toolbox.providers.asf import ASF_DEFAULT_DOWNLOADS
from sar_toolbox.s1wv.annotation import footprint, read_annotation
from sar_toolbox.s1wv.config import (
    S1WV_GRANULE_CSV_PATH,
    S1WV_PRODUCT_TYPE,
)
from sar_toolbox.utils.geometry import centre_lon_lat, unwrap_antimeridian
from sar_toolbox.utils.variables import (
    REQUEST_DATE,
    SEARCH_AOIS,
)

# One row per vignette: a WV product holds ~10-180 vignettes (~20 x 20 km, ~100 km apart along the orbit),
# and only those that intersect the AOI are listed
# "Vignette" is the vignette's place in the product (in acquisition order), which s1wv.download uses to find its
# file; "Vignette Name" is ESA's name for it (its measurement file's name, without .tiff), filled in when it was
# looked up by that name
SCHEMA = {
    "Granule Name": pl.String,
    "Vignette": pl.Int32,
    "Vignette Name": pl.String,
    "Product Id": pl.String,
    "Platform": pl.String,
    "Product Start": pl.Datetime("us", "UTC"),
    "Polarization": pl.String,
    "Ascending or Descending?": pl.String,
    "Relative Orbit": pl.Int32,
    "Online": pl.Boolean,
    "Center Lon": pl.Float64,
    "Center Lat": pl.Float64,
    "Footprint WKT": pl.String,
}

# A WV product name, e.g. S1A_WV_SLC__1SSV_20260615T000146_20260615T002859_059123_0757AB_1A2B
PRODUCT_RE = re.compile(
    r"S1[A-D]_WV_SLC__1S[SD][HV]_\d{8}T\d{6}_\d{8}T\d{6}_\d{6}_[0-9A-F]{6}_[0-9A-F]{4}"
)
# ESA's name for one vignette (its measurement file), e.g. s1a-wv1-slc-vv-20260615t000227-20260615t000230-059123-
# 0757ab-003: mission, swath, polarization, start, stop, absolute orbit, datatake ID, image number. The mission,
# orbit and datatake ID also appear in its product's name, which is how the product is found.
VIGNETTE_RE = re.compile(
    r"(s1[a-d])-wv[12]-slc-[hv]{2}-\d{8}t\d{6}-\d{8}t\d{6}-(\d{6})-([0-9a-f]{6})-\d{3}"
)
# Clauses (product or vignette names) per catalogue request in vignettes_from_ids, which keeps each request URL a
# few KB long
NAMES_PER_REQUEST = 20
# Failures reading one product's vignettes at ASF, which are reported rather than stopping the lookup
ASF_READ_ERRORS = (RequestError, RuntimeError, OSError, ET.ParseError, zipfile.BadZipFile)


def product_type_filter() -> str:
    """Sentinel-1 WV SLC products."""
    return (
        "Collection/Name eq 'SENTINEL-1'"
        " and Attributes/OData.CSC.StringAttribute/any("
        f"att:att/Name eq 'productType' and att/OData.CSC.StringAttribute/Value eq '{S1WV_PRODUCT_TYPE}')"
    )


def odata_filter(aoi: Polygon, start: date, end: date) -> str:
    """WV SLC products intersecting the AOI and starting between start and end (both inclusive, UTC)."""
    end_exclusive = end + timedelta(days=1)
    return (
        product_type_filter()
        + f" and OData.CSC.Intersects(area=geography'SRID=4326;{aoi.wkt}')"
        f" and ContentDate/Start ge {start.isoformat()}T00:00:00.000Z"
        f" and ContentDate/Start lt {end_exclusive.isoformat()}T00:00:00.000Z"
    )


def product_clause(name: str) -> str:
    """Filter clause for the product with this name."""
    return f"startswith(Name,'{name}')"


def vignette_clause(m: re.Match) -> str:
    """Filter clause for the product holding a vignette (a VIGNETTE_RE match): same mission, orbit and datatake."""
    mission, orbit, datatake = m.groups()
    return (
        f"(startswith(Name,'{mission.upper()}_WV_')"
        f" and contains(Name,'_{orbit}_{datatake.upper()}_'))"
    )


def holds_vignette(product: dict, m: re.Match) -> bool:
    """True if the product is the one holding a vignette (a VIGNETTE_RE match)."""
    mission, orbit, datatake = m.groups()
    name = product["Name"]
    return (
        name.startswith(f"{mission.upper()}_WV_")
        and f"_{orbit}_{datatake.upper()}_" in name
    )


def dedupe_reprocessed(products: list[dict]) -> list[dict]:
    """Reprocessed copies differ only in the final 4-character product ID; keep the most recently published."""
    latest: dict[str, dict] = {}
    for p in products:
        key = p["Name"].removesuffix(".SAFE")[:-5]
        if key not in latest or p["PublicationDate"] > latest[key]["PublicationDate"]:
            latest[key] = p
    return list(latest.values())


def product_fields(product: dict) -> dict:
    """The columns every vignette of a catalogue product shares."""
    attrs = {a["Name"]: a["Value"] for a in product["Attributes"]}
    return {
        "Granule Name": product["Name"].removesuffix(".SAFE"),
        "Product Id": product["Id"],
        "Platform": f"Sentinel-1{attrs.get('platformSerialIdentifier', '')}",
        "Product Start": datetime.fromisoformat(product["ContentDate"]["Start"]),
        "Polarization": attrs.get("polarisationChannels"),
        "Ascending or Descending?": attrs.get("orbitDirection"),
        "Relative Orbit": attrs.get("relativeOrbitNumber"),
        "Online": product["Online"],
    }


def vignette_rows(product: dict, aoi: Polygon | None = None) -> list[dict]:
    """The product's vignettes that intersect the AOI (every vignette, without one). Footprint parts are in
    acquisition order, so a part's index is the vignette number s1wv.download uses to find its measurement file
    (and checks against the annotation)."""
    shared = product_fields(product)
    parts = shapely.get_parts(shape(product["GeoFootprint"]))
    rows = []
    for i, part in enumerate(parts):
        part_footprint = unwrap_antimeridian(part)
        if aoi is not None and not part_footprint.intersects(aoi):
            continue
        centre_lon, centre_lat = centre_lon_lat(part)
        rows.append(
            shared
            | {
                "Vignette": i,
                "Vignette Name": None,
                "Center Lon": centre_lon,
                "Center Lat": centre_lat,
                "Footprint WKT": part_footprint.wkt,
            }
        )
    return rows


def read_vignettes(
    client, product: dict, vignette_names: list[str]
) -> tuple[list[dict], dict[str, str]]:
    """
    Rows for these vignettes (ESA names) of one product, each footprint and centre read from the vignette's own
    annotation XML at ASF, in memory (nothing is saved). Also the vignettes that couldn't be read, with why.
    """
    rows, failures = [], {}
    name = product["Name"].removesuffix(".SAFE")
    try:
        safe = asf.RemoteSafe(client, name)
        # Sorted by start time (the 5th field), as s1wv.download pairs files with vignette numbers
        files = sorted(
            (f for f in safe.listdir("measurement") if f.endswith(".tiff")),
            key=lambda f: f.split("-")[4],
        )
    except ASF_READ_ERRORS as exc:
        return rows, {v: f"couldn't open {name} at ASF ({exc})" for v in vignette_names}
    stems = [f.removesuffix(".tiff") for f in files]

    shared = product_fields(product)
    for v in vignette_names:
        if v not in stems:
            failures[v] = f"not in {name}"
            continue
        try:
            ann = read_annotation(io.BytesIO(safe.read(["annotation", f"{v}.xml"])))
        except ASF_READ_ERRORS as exc:
            failures[v] = f"couldn't read its annotation ({exc})"
            continue
        rows.append(
            shared
            | {
                "Vignette": stems.index(v),
                "Vignette Name": v,
                "Center Lon": ann["lon"],
                "Center Lat": ann["lat"],
                "Footprint WKT": footprint(ann["tie_points"]).wkt,
            }
        )
    return rows, failures


def print_summary(df: pl.DataFrame) -> None:
    """Print how many vignettes are in offline products, and the main columns of every vignette."""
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
            "Vignette Name",
            "Product Start",
            "Polarization",
            "Center Lon",
            "Center Lat",
            "Online",
        )
    )


def search_vignettes(
    bbox: str,
    start: str,
    end: str,
    request_info: str = REQUEST_DATE,
    location: str | None = None,
) -> pl.DataFrame:
    min_lon, min_lat, max_lon, max_lat = (float(v) for v in bbox.split(","))
    aoi = box(min_lon, min_lat, max_lon, max_lat)

    with SyncClientBuilder().timeout(timedelta(seconds=120)).build() as client:
        products = cdse.search_products(
            client,
            odata_filter(aoi, date.fromisoformat(start), date.fromisoformat(end)),
        )
    products = dedupe_reprocessed(products)

    rows = [row for p in products for row in vignette_rows(p, aoi)]
    df = pl.DataFrame(rows, schema=SCHEMA).sort("Product Start", "Vignette")

    location_part = f"_{location}" if location is not None else ""
    S1WV_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    df.write_csv(
        S1WV_GRANULE_CSV_PATH
        / f"S1_{S1WV_PRODUCT_TYPE.rstrip('_')}{location_part}_vignettes_{start}-{end}_requestMade{request_info}.csv"
    )
    if df.is_empty():
        print(
            f"No WV vignettes intersect this AOI in the date range ({len(products)} WV products pass over its "
            "bbox, but their vignettes miss it). WV only images the open ocean, in ~20 km vignettes ~100 km "
            "apart, so a small AOI is often missed; a larger AOI or a longer date range helps."
        )
    print_summary(df)

    return df


def vignettes_from_ids(
    ids: list[str],
    request_info: str = REQUEST_DATE,
    location: str | None = None,
    workers: int = ASF_DEFAULT_DOWNLOADS,
) -> pl.DataFrame:
    """
    WV vignettes by name, oldest first, with the same columns as search_vignettes, footprints included. Each id
    is either:
    - a product name (S1A_WV_SLC__1SSV_..._1A2B, with or without .SAFE): all its vignettes, with footprints from
      the CDSE catalogue
    - ESA's name for one vignette, its measurement file (s1a-wv1-slc-vv-...-003, with or without .tiff; a path or
      URL containing one also works): that vignette, with its footprint read from its own annotation XML at ASF
      (in memory, nothing saved; needs EARTHDATA_TOKEN), up to `workers` products at a time
    Names that can't be found or read are listed. Also saved as a CSV in S1WV_GRANULE_CSV_PATH, which
    s1wv.download can read; location labels its name.
    """
    product_names: list[str] = []
    vignettes: dict[str, re.Match] = {}  # ESA vignette name -> its VIGNETTE_RE match
    not_ids = []
    for value in ids:
        if m := VIGNETTE_RE.search(value.lower()):
            vignettes.setdefault(m.group(0), m)
        elif m := PRODUCT_RE.search(value):
            if m.group(0) not in product_names:
                product_names.append(m.group(0))
        else:
            not_ids.append(value)
    if not_ids:
        raise ValueError(
            "these aren't WV product names (S1A_WV_SLC__1SSV_...) or vignette names (s1a-wv1-slc-vv-...): "
            + ", ".join(not_ids)
        )
    if not product_names and not vignettes:
        raise ValueError("give at least one product or vignette name")
    if vignettes:
        asf.check_earthdata_token()

    # Find every product in the catalogue: the named ones, and the ones holding the named vignettes
    clauses = list(
        dict.fromkeys(
            [product_clause(n) for n in product_names]
            + [vignette_clause(m) for m in vignettes.values()]
        )
    )
    products = []
    with SyncClientBuilder().timeout(timedelta(seconds=120)).build() as client:
        for i in range(0, len(clauses), NAMES_PER_REQUEST):
            batch = clauses[i : i + NAMES_PER_REQUEST]
            products += cdse.search_products(
                client, product_type_filter() + f" and ({' or '.join(batch)})"
            )
    products = dedupe_reprocessed(products)

    missing: dict[str, str] = {}
    # Named vignettes, grouped by product so each product's zip index is read once
    by_product: dict[str, tuple[dict, list[str]]] = {}
    for v, m in vignettes.items():
        product = next((p for p in products if holds_vignette(p, m)), None)
        if product is None:
            missing[v] = "its product isn't in the CDSE catalogue"
        else:
            by_product.setdefault(product["Name"], (product, []))[1].append(v)
    rows = []
    if by_product:
        with asf.asf_client() as client, ThreadPoolExecutor(workers) as pool:
            for product_rows, failures in pool.map(
                lambda group: read_vignettes(client, *group), by_product.values()
            ):
                rows += product_rows
                missing |= failures

    # Named products: all their vignettes, from the catalogue
    by_name = {p["Name"].removesuffix(".SAFE"): p for p in products}
    for name in product_names:
        if name in by_name:
            rows += vignette_rows(by_name[name])
        else:
            missing[name] = "not in the CDSE catalogue"

    # A vignette named both itself and through its product is listed once (the first, which has its name)
    df = (
        pl.DataFrame(rows, schema=SCHEMA)
        .unique(subset=["Granule Name", "Vignette"], keep="first", maintain_order=True)
        .sort("Product Start", "Vignette")
    )

    location_part = f"_{location}" if location is not None else ""
    S1WV_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    df.write_csv(
        S1WV_GRANULE_CSV_PATH
        / f"S1_{S1WV_PRODUCT_TYPE.rstrip('_')}{location_part}_vignettes_from_ids_requestMade{request_info}.csv"
    )
    if missing:
        print(f"{len(missing)} of {len(product_names) + len(vignettes)} names weren't found or couldn't be read:")
        for name, why in missing.items():
            print(f"  {name}: {why}")
    print_summary(df)
    return df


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
    bbox = SEARCH_AOIS[args.aoi]["bbox"] if args.aoi else args.bbox
    location = args.location or args.aoi

    request_date = datetime.now(tz=UTC).strftime("%Y%m%dT%H%M%SZ")

    search_vignettes(
        bbox=bbox,
        start=args.start,
        end=args.end,
        request_info=request_date,
        location=location,
    )


if __name__ == "__main__":
    main()
