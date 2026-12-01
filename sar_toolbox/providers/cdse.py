"""
Copernicus Data Space Ecosystem (CDSE): login, catalogue search and file downloads. CDSE hosts every
Sentinel mission; each sensor package builds its own catalogue filter and decides where files are saved.
"""

from __future__ import (
    annotations,  # self-referencing type hints (CdseAuth) on Python < 3.14
)

import os
import threading
import time
from datetime import timedelta
from pathlib import Path

from pyreqwest.client import SyncClientBuilder

from sar_toolbox.utils.variables import (
    CDSE_PASSWORD,
    CDSE_USERNAME,
)

CDSE_CATALOGUE_URL = "https://catalogue.dataspace.copernicus.eu/odata/v1"
CDSE_DOWNLOAD_URL = "https://download.dataspace.copernicus.eu/odata/v1"
CDSE_TOKEN_URL = "https://identity.dataspace.copernicus.eu/auth/realms/CDSE/protocol/openid-connect/token"
# CDSE allows at most 4 concurrent downloads per user
CDSE_MAX_DOWNLOADS = 4

REDIRECTS = (301, 302, 303, 307, 308)


class CdseAuth:
    """
    One CDSE login, shared by every download. CDSE locks an account for a while after many logins in quick
    succession, so the access token (~10 min) is reused and renewed with its refresh token rather than
    logging in again for each file. A failed login isn't retried, so a bad password costs one attempt.
    state()/from_state() hand the tokens to worker processes, which then only ever refresh.
    """

    def __init__(self, tokens: dict | None = None):
        self.tokens = tokens or {
            "access": None,
            "access_expires": 0.0,
            "refresh": None,
            "refresh_expires": 0.0,
        }
        self.login_error: str | None = None
        self.lock = threading.Lock()

    def state(self) -> dict:
        self.token()  # make sure there's a token to hand over
        return dict(self.tokens)

    @classmethod
    def from_state(cls, tokens: dict) -> CdseAuth:
        return cls(dict(tokens))

    def _request(self, client, data: dict) -> bool:
        resp = (
            client.post(CDSE_TOKEN_URL)
            .form({"client_id": "cdse-public", **data})
            .build()
            .send()
        )
        if resp.status != 200:
            # Only a failed password login blocks retries; a failed refresh just falls back to logging in
            if data["grant_type"] == "password":
                self.login_error = (
                    f"CDSE login failed ({resp.status}): {resp.text()[:200]}"
                )
            return False
        t, now = resp.json(), time.time()
        self.tokens = {
            "access": t["access_token"],
            "access_expires": now + t["expires_in"],
            "refresh": t.get("refresh_token"),
            "refresh_expires": now + t.get("refresh_expires_in", 0),
        }
        return True

    def token(self) -> str:
        with self.lock:
            now = time.time()
            if self.tokens["access"] and now < self.tokens["access_expires"] - 60:
                return self.tokens["access"]
            with SyncClientBuilder().timeout(timedelta(seconds=60)).build() as client:
                refresh = {
                    "grant_type": "refresh_token",
                    "refresh_token": self.tokens["refresh"],
                }
                if (
                    self.tokens["refresh"]
                    and now < self.tokens["refresh_expires"] - 60
                    and self._request(client, refresh)
                ):
                    return self.tokens["access"]
                if self.login_error:
                    raise RuntimeError(self.login_error)
                if not CDSE_USERNAME or not CDSE_PASSWORD:
                    raise RuntimeError(
                        "CDSE_USERNAME / CDSE_PASSWORD are not set; add them to .env"
                    )
                if not self._request(
                    client,
                    {
                        "grant_type": "password",
                        "username": CDSE_USERNAME,
                        "password": CDSE_PASSWORD,
                    },
                ):
                    raise RuntimeError(self.login_error)
            return self.tokens["access"]


def cdse_client():
    # Redirects are followed by hand in download_node, so the bearer token reaches the redirected host
    return (
        SyncClientBuilder()
        .timeout(timedelta(seconds=600))
        .follow_redirects(False)
        .build()
    )


PAGE_SIZE = 1000  # CDSE's maximum $top


def search_products(client, odata_filter: str) -> list[dict]:
    """Every catalogue product matching an OData filter (with its attributes), following CDSE's paging."""
    products: list[dict] = []
    query = {
        "$filter": odata_filter,
        "$expand": "Attributes",
        "$orderby": "ContentDate/Start asc",
        "$top": str(PAGE_SIZE),
    }
    skip = 0
    while True:
        resp = (
            client.get(f"{CDSE_CATALOGUE_URL}/Products")
            .query(query | {"$skip": str(skip)})
            .build()
            .send()
        )
        if resp.status != 200:
            raise RuntimeError(
                f"{resp.status} from the CDSE catalogue: {resp.text()[:300]}"
            )
        page = resp.json()["value"]
        products += page
        if len(page) < PAGE_SIZE:
            return products
        skip += PAGE_SIZE


def check_online(client, product_name: str, product_id: str) -> None:
    resp = client.get(f"{CDSE_CATALOGUE_URL}/Products({product_id})").build().send()
    if resp.status != 200:
        raise RuntimeError(
            f"{resp.status} looking up {product_name} in the CDSE catalogue"
        )
    if not resp.json()["Online"]:
        raise RuntimeError(f"{product_name} is offline at CDSE; try again later")


def node_url(product_id: str, product_name: str, *path: str) -> str:
    """URL of a file or folder inside a product's .SAFE."""
    return (
        f"{CDSE_DOWNLOAD_URL}/Products({product_id})/Nodes({product_name}.SAFE)"
        + "".join(f"/Nodes({p})" for p in path)
    )


def download_node(
    client,
    auth: CdseAuth,
    product_id: str,
    product_name: str,
    path: list[str],
    out_dir: Path,
) -> Path:
    """
    Download one file from inside the product to the same path under out_dir/<product>, skipping it if
    already on disk. CDSE redirects downloads to another host, and HTTP clients drop the Authorization
    header on cross-host redirects, so redirects are followed by hand (the client must not follow them).
    """
    out_path = (out_dir / product_name).joinpath(*path)
    if out_path.exists():
        return out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    # Per-process temporary name: parallel workers can fetch the same file (e.g. every annotation of a product
    # when locating vignettes), and a shared .part would be truncated or renamed under the other worker
    part = out_path.with_name(f"{out_path.name}.{os.getpid()}.part")

    url = node_url(product_id, product_name, *path) + "/$value"
    # Remove the partial file on any failure (including Ctrl-C), since per-process names are never reused
    try:
        for _ in range(10):
            with client.get(url).bearer_auth(auth.token()).build_streamed() as resp:
                if resp.status in REDIRECTS:
                    url = resp.get_header("location")
                    continue
                if resp.status != 200:
                    raise RuntimeError(
                        f"{resp.status} for {product_name}/{'/'.join(path)}"
                    )
                expected = int(resp.get_header("content-length") or 0)
                reader = resp.body_reader
                with open(part, "wb") as f:
                    while (chunk := reader.read(1 << 20)) is not None:
                        f.write(chunk)
                break
        else:
            raise RuntimeError(
                f"too many redirects for {product_name}/{'/'.join(path)}"
            )

        if expected and part.stat().st_size != expected:
            raise RuntimeError(f"size mismatch for {product_name}/{'/'.join(path)}")
        part.replace(out_path)
    except BaseException:
        part.unlink(missing_ok=True)
        raise
    return out_path
