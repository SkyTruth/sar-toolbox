"""
Download Sentinel-1 WV vignettes: each vignette's measurement .tiff and its annotation and calibration XMLs, not
the whole multi-GB product, from ASF (the default; read straight out of the product's .zip there) or from CDSE
(--source cdse). Files are saved in the product's .SAFE layout under S1WV_SAFE_PATH/<product>/ either way.
"""

import argparse
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import polars as pl
from pyreqwest.exceptions import RequestError

from sar_toolbox.providers import asf, cdse
from sar_toolbox.providers.cdse import CdseAuth
from sar_toolbox.s1wv.annotation import read_annotation
from sar_toolbox.s1wv.config import (
    S1WV_DEFAULT_SOURCE,
    S1WV_GRANULE_CSV_PATH,
    S1WV_MAX_PAIRING_OFFSET_KM,
    S1WV_SAFE_PATH,
    S1WV_SOURCES,
)
from sar_toolbox.utils.geometry import haversine_km

# Failures that skip a vignette rather than stopping the run
DOWNLOAD_ERRORS = (
    RequestError,
    RuntimeError,
    OSError,
    ET.ParseError,
    zipfile.BadZipFile,
)


def read_df(granule_csv: str):
    # Use path as given, look in S1WV_GRANULE_CSV_PATH otherwise
    granule_path = Path(granule_csv)
    if not granule_path.exists():
        granule_path = S1WV_GRANULE_CSV_PATH / granule_path
    return pl.read_csv(granule_path)


def product_dir(product_name: str) -> Path:
    return S1WV_SAFE_PATH / product_name


def check_credentials(source: str) -> None:
    """
    Before any download: for ASF, stop if EARTHDATA_TOKEN is missing or expired (with the steps to make a new
    one), and warn if it expires within 7 days. CDSE's login is checked when it logs in.
    """
    if source == "asf":
        try:
            asf.check_earthdata_token()
        except RuntimeError as exc:
            raise RuntimeError(
                f"{exc}\nOr download from CDSE instead with --source cdse."
            ) from None


class AsfProduct:
    """A WV product's files, read one at a time out of the product's .zip at ASF."""

    def __init__(self, client, row: dict):
        self.client, self.name = client, row["Granule Name"]
        self._safe = None

    @property
    def safe(self) -> asf.RemoteSafe:
        # Opened when first needed, so a vignette already resolved and on disk costs no requests
        if self._safe is None:
            try:
                self._safe = asf.RemoteSafe(self.client, self.name)
            except asf.AsfNotFoundError:
                raise RuntimeError(
                    f"{self.name} is not at ASF; try --source cdse"
                ) from None
        return self._safe

    def measurement_files(self) -> list[str]:
        return [f for f in self.safe.listdir("measurement") if f.endswith(".tiff")]

    def fetch(self, path: list[str]) -> Path:
        return self.safe.download(path, product_dir(self.name).joinpath(*path))


class CdseProduct:
    """A WV product's files, downloaded one at a time from CDSE through its OData Nodes."""

    def __init__(self, client, auth: CdseAuth, row: dict):
        self.client, self.auth = client, auth
        self.name, self.product_id = row["Granule Name"], row["Product Id"]

    def measurement_files(self) -> list[str]:
        cdse.check_online(self.client, self.name, self.product_id)
        resp = (
            self.client.get(
                cdse.node_url(self.product_id, self.name, "measurement") + "/Nodes"
            )
            .build()
            .send()
        )
        if resp.status != 200:
            raise RuntimeError(f"{resp.status} listing {self.name}/measurement")
        return [n["Name"] for n in resp.json()["result"] if n["Name"].endswith(".tiff")]

    def fetch(self, path: list[str]) -> Path:
        return cdse.download_node(
            self.client,
            self.auth,
            self.product_id,
            self.name,
            path,
            out_dir=S1WV_SAFE_PATH,
        )


def download_client(source: str):
    """HTTP client for a source's downloads (both follow redirects by hand, to control where the login goes)."""
    return asf.asf_client() if source == "asf" else cdse.cdse_client()


def open_product(source: str, client, row: dict, cdse_auth: CdseAuth | None = None):
    """The product of one search-CSV row, at the given source ("asf" or "cdse")."""
    if source == "asf":
        return AsfProduct(client, row)
    if source == "cdse":
        return CdseProduct(client, cdse_auth or CdseAuth(), row)
    raise ValueError(f"source must be one of {S1WV_SOURCES}, not {source!r}")


def annotation_path(product, tiff_name: str) -> Path:
    return product.fetch(["annotation", tiff_name.removesuffix(".tiff") + ".xml"])


def resolve_vignette(product, row: dict) -> str:
    """
    Measurement file name for one vignette (one row of the search CSV), cached as vignette_<n>.json in the
    product folder. Measurement files sorted by start time line up with the footprint's vignettes; the
    vignette's annotation confirms the pairing, and if it's off, every vignette is located from its annotation.
    """
    name, vignette = row["Granule Name"], row["Vignette"]
    cache = product_dir(name) / f"vignette_{vignette:03d}.json"
    if cache.exists():
        return json.loads(cache.read_text())["file"]

    # File names are <mission>-<swath>-slc-<pol>-<start>-<stop>-..., so the 5th field is the start time
    files = sorted(product.measurement_files(), key=lambda f: f.split("-")[4])

    paired = vignette < len(files)
    if paired:
        file = files[vignette]
        ann = read_annotation(annotation_path(product, file))
        paired = (
            haversine_km(row["Center Lon"], row["Center Lat"], ann["lon"], ann["lat"])
            <= S1WV_MAX_PAIRING_OFFSET_KM
        )
    if not paired:
        print(
            f"    Footprint and file order disagree; locating all {len(files)} vignettes from their annotations"
        )
        dists = []
        for f in files:
            ann = read_annotation(annotation_path(product, f))
            dists.append(
                haversine_km(
                    row["Center Lon"], row["Center Lat"], ann["lon"], ann["lat"]
                )
            )
        file = files[dists.index(min(dists))]

    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps({"product_id": row["Product Id"], "file": file}))
    return file


def download_vignette(product, row: dict) -> Path:
    """
    Download one vignette's measurement GeoTIFF (complex int16, radar geometry, ~85-110 MB) and its
    annotation and calibration XMLs, rather than the whole multi-GB product. Returns the measurement file's
    path; the XMLs sit beside it in the .SAFE layout, where s1wv.convert finds them.
    """
    tiff = resolve_vignette(product, row)
    stem = tiff.removesuffix(".tiff")
    annotation_path(product, tiff)
    product.fetch(["annotation", "calibration", f"calibration-{stem}.xml"])
    measurement = product_dir(row["Granule Name"]) / "measurement" / tiff
    if measurement.exists():
        print(f"    Skipping {tiff} (already exists)")
        return measurement
    return product.fetch(["measurement", tiff])


def retry_hint(source: str, failures: list) -> str:
    """What to do about vignettes that failed at ASF (after its retries): try CDSE for them."""
    if source != "asf" or not failures:
        return ""
    return (
        f"\n{len(failures)} vignettes failed at ASF after retries. To try CDSE for them, run the same command again "
        "with --source cdse (files already on disk are skipped)."
    )


def download_vignettes(
    granules: pl.DataFrame, source: str = S1WV_DEFAULT_SOURCE
) -> list[Path]:
    """
    Download each vignette (one row of a search CSV) from source. Returns the measurement files now on disk, in
    the order requested; failed downloads are left out (and listed at the end of the printed output).
    """
    return [
        path
        for path in download_each_vignette(granules, source).values()
        if path is not None
    ]


def download_each_vignette(
    granules: pl.DataFrame, source: str = S1WV_DEFAULT_SOURCE
) -> dict[tuple[str, int], Path | None]:
    """
    As download_vignettes, but keyed by (Granule Name, Vignette), with None for a vignette that failed. A
    measurement file's name doesn't say which vignette it is, so this is how SearchResult.download() pairs each
    file with its row.
    """
    check_credentials(source)
    # Ensure no duplicates are included
    vignettes = granules.unique(
        subset=["Granule Name", "Vignette"], keep="first", maintain_order=True
    )
    print(f"{vignettes.height} vignettes requested (from {source.upper()})")

    auth = (
        CdseAuth() if source == "cdse" else None
    )  # logs in at the first CDSE download
    paths: dict[tuple[str, int], Path | None] = {}
    failures: list[tuple[str, str]] = []
    with download_client(source) as client:
        for i, row in enumerate(vignettes.iter_rows(named=True), start=1):
            key = (row["Granule Name"], row["Vignette"])
            label = f"{row['Granule Name']} vignette {row['Vignette']}"
            print(f"Downloading {i}/{vignettes.height} {label}")
            try:
                product = open_product(source, client, row, auth)
                paths[key] = download_vignette(product, row)
            except DOWNLOAD_ERRORS as exc:
                print(f"  FAILED: {exc}")
                failures.append((label, str(exc)))
                paths[key] = None

    print(f"\nDone. {len(paths) - len(failures)} downloaded, {len(failures)} failed.")
    for label, err in failures:
        print(f"  {label}: {err}")
    print(retry_hint(source, failures), end="")
    return paths


def add_source_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--source",
        choices=S1WV_SOURCES,
        default=S1WV_DEFAULT_SOURCE,
        help=f"Where to download from (default: {S1WV_DEFAULT_SOURCE}). asf needs EARTHDATA_TOKEN; cdse needs "
        "CDSE_USERNAME / CDSE_PASSWORD, and can't download products CDSE lists as offline.",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download Sentinel-1 WV vignettes, from ASF or CDSE, based on the vignettes listed in specified csv."
    )
    parser.add_argument(
        "--granule-file",
        "--gf",
        "--granule_file",
        dest="granule_file",
        required=True,
        help=(
            "CSV listing the vignettes to download; a bare filename is looked up in data/s1wv_granule_files/."
        ),
    )
    parser.add_argument(
        "--granule",
        nargs="+",
        help="Only download vignettes from these granule (product) names in the CSV.",
    )
    add_source_argument(parser)
    args = parser.parse_args()

    granules = read_df(args.granule_file)
    if args.granule:
        granules = granules.filter(pl.col("Granule Name").is_in(args.granule))
        missing = set(args.granule) - set(granules["Granule Name"])
        if missing:
            print(f"Not in CSV: {', '.join(sorted(missing))}")
    # Per-vignette failures are reported inside; this is the up-front login check (e.g. an expired token)
    try:
        download_vignettes(granules, source=args.source)
    except RuntimeError as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
