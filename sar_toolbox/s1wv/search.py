"""
Search the CDSE catalogue for Sentinel-1 Wave mode (WV) SLC vignettes, one row per vignette: by AOI and dates
(from_aoi) or by product or vignette name (from_ids).
"""

import argparse
import re
from dataclasses import dataclass, replace
from datetime import UTC, date, datetime, timedelta
from pathlib import Path

import polars as pl
import shapely
from pyreqwest.client import SyncClientBuilder
from shapely.geometry import shape
from shapely.geometry.base import BaseGeometry

from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.providers import cdse
from sar_toolbox.providers.cdse import CDSE_MAX_DOWNLOADS, CdseAuth
from sar_toolbox.s1wv.annotation import footprint, read_annotation
from sar_toolbox.s1wv.config import (
    S1WV_DEFAULT_SOURCE,
    S1WV_GEOTIFF_PATH,
    S1WV_GRANULE_CSV_PATH,
    S1WV_PRODUCT_TYPE,
)
from sar_toolbox.s1wv.download import (
    check_credentials,
    default_workers,
    download_each_vignette,
)
from sar_toolbox.s1wv.pipeline import (
    VIGNETTE_ERRORS,
    ConvertOptions,
    vignette_to_geotiff,
)
from sar_toolbox.utils.geometry import centre_lon_lat, unwrap_antimeridian
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.results import (
    AoiInput,
    BaseSearchResult,
    query_geometry,
    resolve_aoi,
)
from sar_toolbox.utils.variables import SEARCH_AOIS

# One row per vignette: a WV product holds ~10-180 vignettes (~20 x 20 km, ~100 km apart along the orbit),
# and only those that intersect the AOI are listed. "Vignette Name" is ESA's name for the vignette (its
# measurement file, without .tiff), filled in when it was looked up by that name.
SCHEMA = {
    "Granule Name": pl.String,
    "Vignette": pl.Int32,
    "Vignette Name": pl.String,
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

# A WV product name, e.g. S1A_WV_SLC__1SSV_20260615T000146_20260615T002859_059123_0757AB_1A2B
PRODUCT_RE = re.compile(
    r"S1[A-D]_WV_SLC__1S[SD][HV]_\d{8}T\d{6}_\d{8}T\d{6}_\d{6}_[0-9A-F]{6}_[0-9A-F]{4}"
)
# ESA's name for one vignette (its measurement file), e.g. s1a-wv1-slc-vv-20260615t000227-20260615t000230-059123-
# 0757ab-003: mission, swath, polarization, start, stop, absolute orbit, datatake ID and image number. The
# mission, orbit and datatake ID also appear in its product's name, and the image number is the vignette's place
# in the product (1 = first acquired).
VIGNETTE_RE = re.compile(
    r"(s1[a-d])-wv[12]-slc-[hv]{2}-\d{8}t\d{6}-\d{8}t\d{6}-(\d{6})-([0-9a-f]{6})-(\d{3})"
)
# Clauses (one per product) per catalogue request in from_ids, which keeps each request URL a few KB long
NAMES_PER_REQUEST = 20


def product_type_filter() -> str:
    """Sentinel-1 WV SLC products."""
    return (
        "Collection/Name eq 'SENTINEL-1'"
        " and Attributes/OData.CSC.StringAttribute/any("
        f"att:att/Name eq 'productType' and att/OData.CSC.StringAttribute/Value eq '{S1WV_PRODUCT_TYPE}')"
    )


def odata_filter(aoi: BaseGeometry, start: date, end: date) -> str:
    """WV SLC products intersecting the AOI and starting between start and end (both inclusive, UTC)."""
    end_exclusive = end + timedelta(days=1)
    return (
        product_type_filter()
        + f" and OData.CSC.Intersects(area=geography'SRID=4326;{aoi.wkt}')"
        f" and ContentDate/Start ge {start.isoformat()}T00:00:00.000Z"
        f" and ContentDate/Start lt {end_exclusive.isoformat()}T00:00:00.000Z"
    )


def product_name_parts(m: re.Match) -> tuple[str, str]:
    """
    For a vignette (a VIGNETTE_RE match), what its product's name starts with (mission) and contains (orbit and
    datatake ID), e.g. ("S1A_WV_", "_059123_0757AB_").
    """
    mission, orbit, datatake, _ = m.groups()
    return f"{mission.upper()}_WV_", f"_{orbit}_{datatake.upper()}_"


def dedupe_reprocessed(products: list[dict]) -> list[dict]:
    """Reprocessed copies differ only in the final 4-character product ID; keep the most recently published."""
    latest: dict[str, dict] = {}
    for p in products:
        key = p["Name"].removesuffix(".SAFE")[:-5]
        if key not in latest or p["PublicationDate"] > latest[key]["PublicationDate"]:
            latest[key] = p
    return list(latest.values())


def vignette_rows(product: dict, aoi: BaseGeometry | None = None) -> list[dict]:
    """The product's vignettes that intersect the AOI (all of them, without one). Footprint parts are in
    acquisition order, so a part's index is the vignette number s1wv.download uses to find its measurement file
    (and checks against the annotation)."""
    attrs = {a["Name"]: a["Value"] for a in product["Attributes"]}
    name = product["Name"].removesuffix(".SAFE")
    parts = shapely.get_parts(shape(product["GeoFootprint"]))
    rows = []
    for i, part in enumerate(parts):
        footprint = unwrap_antimeridian(part)
        if aoi is not None and not footprint.intersects(aoi):
            continue
        centre_lon, centre_lat = centre_lon_lat(part)
        rows.append(
            {
                "Granule Name": name,
                "Vignette": i,
                "Vignette Name": None,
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


@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class SearchResult(BaseSearchResult):
    """Sentinel-1 WV vignettes found by search or looked up by ID (one row each in .scenes), with how they were found."""

    label = "Sentinel-1 WV"
    row_noun = "vignettes"
    key_columns = ("Granule Name", "Vignette")
    csv_folder = S1WV_GRANULE_CSV_PATH

    def acquisition_date(self) -> pl.Expr:
        return pl.col("Product Start").dt.date()

    def csv_name(self, request_info: str) -> str:
        product_type = S1WV_PRODUCT_TYPE.rstrip("_")
        if self.aoi is None:
            return f"S1_{product_type}{self.location_part}_vignettes_from_ids_requestMade{request_info}.csv"
        return (
            f"S1_{product_type}{self.location_part}_vignettes_{self.start}-{self.end}"
            f"_requestMade{request_info}.csv"
        )

    def download(
        self,
        convert: bool = True,
        clip: bool = False,
        source: str = S1WV_DEFAULT_SOURCE,
        speckle: SpeckleFilter | None = None,
        crs: str | None = None,
        out_dir: Path | str = S1WV_GEOTIFF_PATH,
        overwrite: bool = False,
        keep_source: bool = False,
        workers: int | None = None,
    ) -> "SearchResult":
        """
        Get the result's vignettes as GeoTIFFs, as s1wv-access does: each vignette's measurement .tiff and XMLs
        (~100 MB) are downloaded from ASF (source="asf", the default; needs EARTHDATA_TOKEN) or CDSE
        (source="cdse"; needs CDSE_USERNAME and CDSE_PASSWORD, and skips vignettes whose product is offline), up to
        `workers` at a time with a progress bar (default: 8 from ASF, 4 from CDSE, which allows at most 4).
        - convert: True (default) writes each vignette as GRD-like DN (the values Cerulean's model reads), with an
          optional speckle filter and in crs (default: its UTM zone), to out_dir. False keeps the downloaded
          measurement .tiff instead.
        - clip: not supported. Vignettes are ~20 km and their files can't be read in parts, so each is downloaded
          and converted whole.
        - keep_source: keep each measurement .tiff after converting (default: delete it; the XMLs are kept).
        - overwrite: reconvert GeoTIFFs that already exist (default: keep them, and skip their download).
        Returns a new result whose .scenes has a "GeoTIFF" column (with convert=False, "File") holding each
        vignette's file (empty if it failed); .geotiffs (or .files) lists them. Either way, each downloaded
        vignette's footprint and centre are replaced with the exact ones from its annotation (see
        with_annotation_footprints).
        """
        if clip:
            raise ValueError(
                "clip isn't supported for Sentinel-1 WV: vignettes are ~20 km and their files can't be read in "
                "parts, so each one is downloaded and converted whole"
            )
        if not convert:
            paths = download_each_vignette(self.scenes, source=source, workers=workers)
            files = {
                key: {"File": path} for key, path in paths.items() if path is not None
            }
            return self._with_files(files, ["File"]).with_annotation_footprints()

        workers = workers or default_workers(source)
        if workers < 1:
            raise ValueError("workers must be at least 1")
        if source == "cdse" and workers > CDSE_MAX_DOWNLOADS:
            raise ValueError(
                f"workers can be at most {CDSE_MAX_DOWNLOADS} with source='cdse' (CDSE's per-user download limit)"
            )
        check_credentials(source)
        vignettes = self.scenes.unique(
            subset=["Granule Name", "Vignette"], keep="first", maintain_order=True
        )
        if source == "cdse":
            offline = vignettes.filter(~pl.col("Online")).height
            vignettes = vignettes.filter(pl.col("Online"))
            if offline:
                print(
                    f"{offline} vignettes are in products offline at CDSE and skipped"
                )
        if vignettes.is_empty():
            return self._with_geotiffs({}, ["GeoTIFF"])

        tokens = (
            CdseAuth().state() if source == "cdse" else None
        )  # one CDSE login, reused by the workers
        options = ConvertOptions(
            source=source,
            speckle=speckle,
            crs=crs,
            out_dir=out_dir,
            overwrite=overwrite,
            keep_source=keep_source,
        )
        results, failures = run_parallel(
            vignette_to_geotiff,
            {
                (row["Granule Name"], row["Vignette"]): (
                    f"{row['Granule Name']} vignette {row['Vignette']}",
                    (row, tokens, options),
                )
                for row in vignettes.iter_rows(named=True)
            },
            workers=workers,
            errors=VIGNETTE_ERRORS,
            unit="vignette",
        )
        done = {key: result for key, result in results.items() if result}
        print(
            f"\nDone. {len(done)} GeoTIFFs written, {len(failures)} vignettes failed."
        )
        for label, err in failures:
            print(f"  {label}: {err}")
        if source == "asf" and failures:
            print(
                f"\n{len(failures)} vignettes failed at ASF after retries. To try CDSE for them, call "
                'download(source="cdse") again (GeoTIFFs already written are skipped).'
            )
        converted = self._with_geotiffs(
            {key: {"GeoTIFF": tif} for key, (tif, _) in done.items()}, ["GeoTIFF"]
        )
        return converted.with_annotation_footprints(
            {key: annotation for key, (_, annotation) in done.items()}
        )

    def with_annotation_footprints(
        self, annotations: dict[tuple[str, int], Path] | None = None
    ) -> "SearchResult":
        """
        A new result in which each downloaded vignette has its "Footprint WKT", "Center Lon" and "Center Lat" from
        its own annotation XML. annotations maps (Granule Name, Vignette) to the XML (as download() gives it);
        without it, each vignette with a "File" uses the XML downloaded next to that file. Vignettes without one,
        or whose annotation is missing, keep the catalogue's.
        """
        # NOTE: this REPLACES the catalogue footprint. Search and from_ids give each vignette the catalogue's
        # footprint for its place in the product, which is right as long as the catalogue's footprints and the
        # product's files are in the same order. A downloaded vignette's annotation locates that exact image, so
        # its corners (and centre) replace the catalogue's here.
        if annotations is None:
            annotations = {}
            for row in self.scenes.iter_rows(named=True):
                if row.get("File"):
                    measurement = Path(row["File"])
                    # Downloads keep the .SAFE layout: <product>/measurement/<file>.tiff, <product>/annotation/<file>.xml
                    annotations[(row["Granule Name"], row["Vignette"])] = (
                        measurement.parent.parent
                        / "annotation"
                        / f"{measurement.stem}.xml"
                    )
        rows = []
        for (name, vignette), annotation in annotations.items():
            if not Path(annotation).exists():
                continue
            ann = read_annotation(annotation)
            rows.append(
                {
                    "Granule Name": name,
                    "Vignette": vignette,
                    "Footprint WKT": footprint(ann["tie_points"]).wkt,
                    "Center Lon": ann["lon"],
                    "Center Lat": ann["lat"],
                }
            )
        if not rows:
            return self
        exact = pl.DataFrame(
            rows,
            schema={
                "Granule Name": pl.String,
                "Vignette": pl.Int32,
                "Footprint WKT": pl.String,
                "Center Lon": pl.Float64,
                "Center Lat": pl.Float64,
            },
        )
        return replace(
            self, scenes=self.scenes.update(exact, on=["Granule Name", "Vignette"])
        )


def from_aoi(
    aoi: AoiInput,
    start: str,
    end: str,
    location: str | None = None,
) -> SearchResult:
    """
    Sentinel-1 WV vignettes intersecting aoi (a SEARCH_AOIS name, a bbox string or tuple, or a shapely geometry in
    lon/lat) in products starting between start and end (YYYY-MM-DD, inclusive), one row per vignette, oldest
    first. location labels the result (and the name of a CSV saved with save_csv); it defaults to the AOI's name,
    if given by name. Returns a SearchResult: the vignettes (.scenes) and the search's settings.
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

    if df.is_empty():
        print(
            f"No WV vignettes intersect this AOI in the date range ({len(products)} WV products pass over its "
            "bbox, but their vignettes miss it). WV only images the open ocean, in ~20 km vignettes ~100 km "
            "apart, so a small AOI is often missed; a larger AOI or a longer date range helps."
        )
    print_summary(df)

    return SearchResult(
        scenes=df,
        aoi=aoi,
        start=start,
        end=end,
        location=location,
        n_found=df.height,
    )


def from_ids(ids: list[str]) -> SearchResult:
    """
    WV vignettes by name, from the CDSE catalogue, oldest first: the same columns as from_aoi, footprints
    included. Each id is either:
    - a product name (S1A_WV_SLC__1SSV_..._1A2B, with or without .SAFE): all its vignettes
    - ESA's name for one vignette, its measurement file (s1a-wv1-slc-vv-...-003, with or without .tiff; a path
      or URL containing one also works): that vignette, with "Vignette Name" filled in
    A vignette's footprint is the catalogue's for its place in the product (its image number). The catalogue
    doesn't name its footprints, so this is the right one as long as its footprints and the product's files are
    in the same order. Names that aren't found are listed. Returns a SearchResult with no AOI.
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

    # One catalogue clause per product: the named ones, and the ones holding the named vignettes
    clauses = [f"startswith(Name,'{name}')" for name in product_names]
    for m in vignettes.values():
        starts, contains = product_name_parts(m)
        clauses.append(f"(startswith(Name,'{starts}') and contains(Name,'{contains}'))")
    clauses = list(dict.fromkeys(clauses))
    products = []
    with SyncClientBuilder().timeout(timedelta(seconds=120)).build() as client:
        for i in range(0, len(clauses), NAMES_PER_REQUEST):
            batch = clauses[i : i + NAMES_PER_REQUEST]
            products += cdse.search_products(
                client, product_type_filter() + f" and ({' or '.join(batch)})"
            )
    products = dedupe_reprocessed(products)
    product_vignettes = {
        p["Name"].removesuffix(".SAFE"): vignette_rows(p) for p in products
    }

    rows, missing = [], {}
    for v, m in vignettes.items():
        starts, contains = product_name_parts(m)
        name = next(
            (n for n in product_vignettes if n.startswith(starts) and contains in n),
            None,
        )
        image = int(m.group(4))
        if name is None:
            missing[v] = "its product isn't in the CDSE catalogue"
        elif image > len(product_vignettes[name]):
            missing[v] = f"{name} has only {len(product_vignettes[name])} vignettes"
        else:
            rows.append(product_vignettes[name][image - 1] | {"Vignette Name": v})
    for name in product_names:
        if name in product_vignettes:
            rows += product_vignettes[name]
        else:
            missing[name] = "not in the CDSE catalogue"

    # A vignette named both itself and through its product is listed once (the first, which has its name)
    df = (
        pl.DataFrame(rows, schema=SCHEMA)
        .unique(subset=["Granule Name", "Vignette"], keep="first", maintain_order=True)
        .sort("Product Start", "Vignette")
    )

    if missing:
        print(
            f"{len(missing)} of {len(product_names) + len(vignettes)} names weren't found:"
        )
        for name, why in missing.items():
            print(f"  {name}: {why}")
    print_summary(df)
    return SearchResult._from_ids(df)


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

    result = from_aoi(
        aoi=args.aoi or args.bbox,
        start=args.start,
        end=args.end,
        location=args.location,
    )
    result.save_csv(request_date)


if __name__ == "__main__":
    main()
