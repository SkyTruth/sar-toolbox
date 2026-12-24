"""
Alaska Satellite Facility (ASF): search API and file downloads. ASF hosts NISAR, Sentinel-1, ALOS PALSAR,
UAVSAR and other SAR datasets behind one API; each sensor package picks the dataset and product type and
decides what to do with the results.
"""

import base64
import json
import os
import random
import shutil
import time
import urllib.parse
import zipfile
from datetime import UTC, datetime, timedelta
from pathlib import Path

import polars as pl
from pyreqwest.client import SyncClientBuilder
from pyreqwest.exceptions import RequestError

from sar_toolbox.utils.variables import EARTHDATA_TOKEN, EARTHDATA_TOKEN_DATE

ASF_API_BASE = "https://api.daac.asf.alaska.edu/services/search/param"
ASF_OUT = "csv"
ASF_DATAPOOL_URL = "https://datapool.asf.alaska.edu"
# ASF publishes no limit on concurrent downloads. In a test, up to 32 at once were never throttled, and ~8
# already filled a ~180 Mbit/s connection, so 8 is the default (not a limit)
ASF_DEFAULT_DOWNLOADS = 8
# Attempts per request on network errors, 429 (rate limited) and 5xx, with exponential backoff between them
ASF_ATTEMPTS = 4
ASF_BACKOFF_S = 2.0

REDIRECTS = (301, 302, 303, 307, 308)
RETRY_STATUSES = (429, 500, 502, 503, 504)

# Earthdata tokens last 60 days; warn this many days before one expires
EARTHDATA_TOKEN_LIFETIME_DAYS = 60
EARTHDATA_TOKEN_WARN_DAYS = 7
NEW_TOKEN_STEPS = (
    "To make a new one:\n"
    "  1. Log in at https://urs.earthdata.nasa.gov\n"
    "  2. Open the Generate Token tab and click Generate Token\n"
    "  3. Paste it into .env as EARTHDATA_TOKEN, and set EARTHDATA_TOKEN_DATE to today's date\n"
    '(See "Set up Earthdata Credentials" in the README.)'
)


def search_url(
    dataset: str,
    processing_level: str,
    bbox: str | None,
    start: str,
    end: str,
    data_maturity: str | None,
    out: str,
    url_base: str,
    intersects_with: str | None = None,
) -> str:
    """
    The search API URL for granules of one dataset and product type intersecting bbox, or instead the WKT
    geometry intersects_with, with results in format out.
    """
    if (bbox is None) == (intersects_with is None):
        raise ValueError("give exactly one of bbox and intersects_with")
    params = {"dataset": dataset, "processingLevel": processing_level}
    if data_maturity is not None:
        params["dataMaturity"] = data_maturity
    params |= (
        {"bbox": bbox} if bbox is not None else {"intersectsWith": intersects_with}
    )
    params |= {"start": start, "end": end, "output": out}
    # WKT has spaces and parentheses, so values are URL-encoded (commas are kept as they are, as before)
    return f"{url_base}?{urllib.parse.urlencode(params, safe=',')}"


def search_granules(
    dataset: str,
    processing_level: str,
    bbox: str | None,
    start: str,
    end: str,
    data_maturity: str | None = None,
    out: str = ASF_OUT,
    url_base: str = ASF_API_BASE,
    intersects_with: str | None = None,
) -> pl.DataFrame:
    """
    Granules of one dataset and product type intersecting bbox ('min_lon,min_lat,max_lon,max_lat'), or instead
    the WKT geometry intersects_with (a point or polygon, counter-clockwise), between start and end
    (YYYY-MM-DD). data_maturity is only sent when given (NISAR uses it; most datasets don't). Results are read
    as CSV, so out must be "csv".
    """
    return pl.read_csv(
        search_url(
            dataset,
            processing_level,
            bbox,
            start,
            end,
            data_maturity,
            out,
            url_base,
            intersects_with,
        )
    )


def search_features(
    dataset: str,
    processing_level: str,
    bbox: str | None,
    start: str,
    end: str,
    data_maturity: str | None = None,
    url_base: str = ASF_API_BASE,
    intersects_with: str | None = None,
) -> list[dict]:
    """
    The same search as search_granules, as GeoJSON features: each granule's footprint (feature["geometry"]) and
    its name (feature["properties"]["sceneName"], the CSV's "Granule Name"). For datasets whose CSV has no
    footprints, such as NISAR.
    """
    return read_features(
        search_url(
            dataset,
            processing_level,
            bbox,
            start,
            end,
            data_maturity,
            "geojson",
            url_base,
            intersects_with,
        )
    )


def granule_list_url(names: list[str], out: str, url_base: str) -> str:
    """The search API URL for the granules with these exact names (any dataset), with results in format out."""
    return f"{url_base}?granule_list={','.join(names)}&output={out}"


def granules_by_name(
    names: list[str], out: str = ASF_OUT, url_base: str = ASF_API_BASE
) -> pl.DataFrame:
    """
    The granules with these exact names, with the same columns as search_granules; names ASF doesn't have are
    left out. Results are read as CSV, so out must be "csv".
    """
    return pl.read_csv(granule_list_url(names, out, url_base))


def features_by_name(names: list[str], url_base: str = ASF_API_BASE) -> list[dict]:
    """The granules with these exact names as GeoJSON features, like search_features."""
    return read_features(granule_list_url(names, "geojson", url_base))


def read_features(url: str) -> list[dict]:
    """The GeoJSON features a search API URL (with output=geojson) returns."""
    with SyncClientBuilder().timeout(timedelta(seconds=120)).build() as client:
        resp = client.get(url).build().send()
    if resp.status != 200:
        raise RuntimeError(
            f"{resp.status} from the ASF search API: {resp.text()[:300]}"
        )
    return resp.json()["features"]


# DOWNLOADS


class AsfNotFoundError(RuntimeError):
    """The product isn't in ASF's archive."""


class AsfRetryableError(RuntimeError):
    """A response worth retrying: rate limited (429), a server error (5xx) or a short read."""


def asf_client():
    """
    HTTP client for ASF downloads. Redirects are followed by hand so the bearer token only goes to ASF's own
    hosts: the signed CloudFront/S3 URL ASF redirects to rejects requests that also carry an Authorization header.
    """
    return (
        SyncClientBuilder()
        .timeout(timedelta(seconds=600))
        .connect_timeout(timedelta(seconds=30))
        .follow_redirects(False)
        .build()
    )


def earthdata_token_expiry() -> datetime | None:
    """
    When EARTHDATA_TOKEN expires. Read from the token itself (a JWT, whose middle part holds its expiry), without
    contacting anyone; otherwise EARTHDATA_TOKEN_DATE + 60 days; None if neither is available.
    """
    try:
        payload = EARTHDATA_TOKEN.split(".")[1]
        payload += "=" * (-len(payload) % 4)
        return datetime.fromtimestamp(
            json.loads(base64.urlsafe_b64decode(payload))["exp"], tz=UTC
        )
    except (AttributeError, IndexError, KeyError, TypeError, ValueError):
        pass
    try:
        return datetime.fromisoformat(EARTHDATA_TOKEN_DATE).replace(
            tzinfo=UTC
        ) + timedelta(days=EARTHDATA_TOKEN_LIFETIME_DAYS)
    except (TypeError, ValueError):
        return None


def check_earthdata_token() -> None:
    """Before downloading: stop if EARTHDATA_TOKEN is missing or expired, and warn if it expires within 7 days."""
    if not EARTHDATA_TOKEN:
        raise RuntimeError(f"EARTHDATA_TOKEN is not set in .env. {NEW_TOKEN_STEPS}")
    expires = earthdata_token_expiry()
    if expires is None:
        return
    left = expires - datetime.now(UTC)
    if left <= timedelta(0):
        raise RuntimeError(
            f"Your Earthdata token (EARTHDATA_TOKEN) expired on {expires:%Y-%m-%d}. {NEW_TOKEN_STEPS}"
        )
    if left <= timedelta(days=EARTHDATA_TOKEN_WARN_DAYS):
        print(
            f"Warning: your Earthdata token (EARTHDATA_TOKEN) expires on {expires:%Y-%m-%d} "
            f"(in {left.days} days). {NEW_TOKEN_STEPS}\n"
        )


def _auth_headers(url: str) -> dict:
    host = urllib.parse.urlsplit(url).hostname or ""
    if not host.endswith("asf.alaska.edu"):
        return {}
    if not EARTHDATA_TOKEN:
        raise RuntimeError(f"EARTHDATA_TOKEN is not set in .env. {NEW_TOKEN_STEPS}")
    return {"Authorization": f"Bearer {EARTHDATA_TOKEN}"}


def _status_error(status: int, body: str, what: str) -> RuntimeError:
    """The exception for a failed response, with ASF's login errors spelled out."""
    if status in RETRY_STATUSES:
        return AsfRetryableError(f"{status} from ASF for {what}")
    if status == 404:
        return AsfNotFoundError(f"{what} not found at ASF")
    if status in (401, 403):
        try:
            err = json.loads(body)
        except ValueError:
            err = {}
        desc = err.get("error_description", "")
        if "EULA" in desc:
            return RuntimeError(
                "ASF refused the download: your Earthdata account hasn't accepted the license for this data. "
                "Log in at https://urs.earthdata.nasa.gov, then approve it at "
                f"{err.get('resolution_url', 'the Authorized Apps / EULAs page of your profile')}"
            )
        return RuntimeError(
            f"ASF refused the download ({status}: {desc or body[:200]}). Your Earthdata token (EARTHDATA_TOKEN) "
            f"is probably expired or invalid; tokens last 60 days. {NEW_TOKEN_STEPS}"
        )
    return RuntimeError(f"{status} from ASF for {what}: {body[:200]}")


def with_retries(fn, what: str):
    """Call fn(), retrying network errors, 429s, 5xx and short reads with exponential backoff (plus jitter)."""
    for attempt in range(1, ASF_ATTEMPTS + 1):
        try:
            return fn()
        except (RequestError, AsfRetryableError) as exc:
            if attempt == ASF_ATTEMPTS:
                raise
            wait = ASF_BACKOFF_S * 2 ** (attempt - 1) * (1 + random.random() / 2)
            print(
                f"    {what}: {type(exc).__name__}: {exc}; retrying in {wait:.0f}s "
                f"(attempt {attempt + 1} of {ASF_ATTEMPTS})"
            )
            time.sleep(wait)


def resolve_url(client, url: str) -> str:
    """
    Follow ASF's redirects, sending the Earthdata token to ASF's hosts only, to the signed URL that serves the
    file's bytes (valid for a limited time).
    """
    what = url.rsplit("/", 1)[-1]
    for _ in range(10):
        resp = (
            client.get(url)
            .headers(_auth_headers(url) | {"Range": "bytes=0-0"})
            .build()
            .send()
        )
        if resp.status in REDIRECTS:
            url = urllib.parse.urljoin(url, resp.get_header("location"))
            continue
        if resp.status in (200, 206):
            return url
        raise _status_error(resp.status, resp.text(), what)
    raise RuntimeError(f"too many redirects from ASF for {what}")


def sentinel1_slc_url(granule_name: str) -> str:
    """ASF URL of a Sentinel-1 SLC product's .zip, built from its name (S1A_... -> /SLC/SA/<name>.zip)."""
    return f"{ASF_DATAPOOL_URL}/SLC/S{granule_name[2]}/{granule_name}.zip"


class RemoteFile:
    """
    Read-only, seekable file over HTTP Range requests: all Python's zipfile needs to read single members of a
    remote .zip without downloading the rest. Small reads are served from a read-ahead buffer; prefetch() loads
    a whole byte range in one request. A signed URL that has expired is re-resolved from the ASF URL.
    """

    def __init__(self, client, asf_url: str, readahead: int = 1 << 20):
        self.client, self.asf_url, self.readahead = client, asf_url, readahead
        self.what = asf_url.rsplit("/", 1)[-1]
        self.url = with_retries(lambda: resolve_url(client, asf_url), self.what)
        self.pos, self.buf_start, self.buf = 0, 0, b""
        self.bytes_fetched = self.requests = 0
        self.size: int | None = None
        self._fetch(0, 0)  # learns the file's size, and that the server honours Range

    def _send(self, start: int, end: int):
        return (
            self.client.get(self.url)
            .headers(_auth_headers(self.url) | {"Range": f"bytes={start}-{end}"})
            .build()
            .send()
        )

    def _get(self, start: int, end: int) -> bytes:
        resp = self._send(start, end)
        if resp.status in (401, 403):
            # Signed URLs expire; get a fresh one and try once more
            self.url = resolve_url(self.client, self.asf_url)
            resp = self._send(start, end)
        if resp.status != 206:
            if resp.status == 200:
                raise RuntimeError(
                    "ASF ignored the Range header, so single files can't be read from the zip"
                )
            raise _status_error(resp.status, resp.text(), self.what)
        if self.size is None:
            self.size = int(resp.get_header("content-range").rsplit("/", 1)[1])
        # pyreqwest's own Bytes type, as Python bytes (zipfile needs real bytes)
        data = resp.bytes().to_bytes()
        if len(data) != end - start + 1:
            raise AsfRetryableError(
                f"short read ({len(data)} of {end - start + 1} bytes)"
            )
        return data

    def _fetch(self, start: int, end: int) -> None:
        data = with_retries(
            lambda: self._get(start, end), f"{self.what} bytes {start}-{end}"
        )
        self.buf_start, self.buf = start, data
        self.bytes_fetched += len(data)
        self.requests += 1

    def prefetch(self, start: int, length: int) -> None:
        self._fetch(start, min(start + length, self.size) - 1)

    def read(self, n: int = -1) -> bytes:
        if n is None or n < 0:
            n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0:
            return b""
        if not (
            self.buf_start <= self.pos
            and self.pos + n <= self.buf_start + len(self.buf)
        ):
            self._fetch(self.pos, min(self.pos + max(n, self.readahead), self.size) - 1)
        off = self.pos - self.buf_start
        data = self.buf[off : off + n]
        self.pos += len(data)
        return data

    def seek(self, offset: int, whence: int = 0) -> int:
        self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
        return self.pos

    def tell(self) -> int:
        return self.pos

    def seekable(self) -> bool:
        return True

    def readable(self) -> bool:
        return True

    def close(self) -> None:
        self.buf = b""


class RemoteSafe:
    """
    A Sentinel-1 product's .SAFE inside its .zip at ASF. Opening reads only the zip's index (a few kB);
    download() then fetches single files, one request each, rather than the whole product.
    """

    def __init__(self, client, granule_name: str):
        self.name = granule_name
        self.file = RemoteFile(client, sentinel1_slc_url(granule_name))
        self.zip = zipfile.ZipFile(self.file)
        # Members by their path inside the .SAFE, e.g. "measurement/<file>.tiff"
        self.members = {
            n.split("/", 1)[1]: n
            for n in self.zip.namelist()
            if "/" in n and not n.endswith("/")
        }

    def listdir(self, folder: str) -> list[str]:
        """File names directly inside a folder of the .SAFE, e.g. listdir("measurement")."""
        prefix = folder.rstrip("/") + "/"
        return [
            p.removeprefix(prefix)
            for p in self.members
            if p.startswith(prefix) and "/" not in p.removeprefix(prefix)
        ]

    def download(self, path: list[str], out_path: Path) -> Path:
        """
        Write one file from inside the .SAFE (path like ["annotation", "calibration", "<file>.xml"]) to out_path,
        skipping it if already on disk. zipfile checks the file's CRC as it's read, so a corrupt transfer fails
        instead of leaving a bad file.
        """
        if out_path.exists():
            return out_path
        member = self.members.get("/".join(path))
        if member is None:
            raise RuntimeError(f"{'/'.join(path)} is not in {self.name} at ASF")
        info = self.zip.getinfo(member)
        # The local header (30 bytes + name + extra field, which can differ from the central directory's, hence
        # the slack) and the compressed data, in one request
        self.file.prefetch(
            info.header_offset,
            30
            + len(info.orig_filename.encode())
            + len(info.extra)
            + info.compress_size
            + 65536,
        )
        out_path.parent.mkdir(parents=True, exist_ok=True)
        # Per-process temporary name, as in cdse.download_node, so parallel workers never share a .part file
        part = out_path.with_name(f"{out_path.name}.{os.getpid()}.part")
        try:
            with self.zip.open(info) as src, open(part, "wb") as dst:
                shutil.copyfileobj(src, dst, 1 << 20)
            part.replace(out_path)
        except BaseException:
            part.unlink(missing_ok=True)
            raise
        return out_path
