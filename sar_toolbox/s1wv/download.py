import argparse
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import polars as pl
from pyreqwest.exceptions import RequestError

from sar_toolbox.providers import cdse
from sar_toolbox.providers.cdse import CdseAuth
from sar_toolbox.s1wv.annotation import read_annotation
from sar_toolbox.utils.geometry import haversine_km
from sar_toolbox.utils.variables import (
    S1WV_GRANULE_CSV_PATH,
    S1WV_MAX_PAIRING_OFFSET_KM,
    S1WV_SAFE_PATH,
)


def read_df(granule_csv: str):
    # Use path as given, look in S1WV_GRANULE_CSV_PATH otherwise
    granule_path = Path(granule_csv)
    if not granule_path.exists():
        granule_path = S1WV_GRANULE_CSV_PATH / granule_path
    return pl.read_csv(granule_path)


def product_dir(product_name: str) -> Path:
    return S1WV_SAFE_PATH / product_name


def download_node(
    client, auth: CdseAuth, product_id: str, product_name: str, path: list[str]
) -> Path:
    """Download one file from inside the product to the same path under S1WV_SAFE_PATH/<product>."""
    return cdse.download_node(
        client, auth, product_id, product_name, path, out_dir=S1WV_SAFE_PATH
    )


def annotation_path(
    client, auth, product_id: str, product_name: str, tiff_name: str
) -> Path:
    return download_node(
        client,
        auth,
        product_id,
        product_name,
        ["annotation", tiff_name.removesuffix(".tiff") + ".xml"],
    )


def resolve_vignette(client, auth: CdseAuth, row: dict) -> str:
    """
    Measurement file name for one vignette (one row of the search CSV), cached as vignette_<n>.json in the
    product folder. Measurement files sorted by start time line up with the footprint's vignettes; the
    vignette's annotation confirms the pairing, and if it's off, every vignette is located from its annotation.
    """
    name, product_id, vignette = row["Granule Name"], row["Product Id"], row["Vignette"]
    cache = product_dir(name) / f"vignette_{vignette:03d}.json"
    if cache.exists():
        return json.loads(cache.read_text())["file"]

    cdse.check_online(client, name, product_id)
    resp = (
        client.get(cdse.node_url(product_id, name, "measurement") + "/Nodes")
        .build()
        .send()
    )
    if resp.status != 200:
        raise RuntimeError(f"{resp.status} listing {name}/measurement")
    # File names are <mission>-<swath>-slc-<pol>-<start>-<stop>-..., so the 5th field is the start time
    files = sorted(
        (n["Name"] for n in resp.json()["result"] if n["Name"].endswith(".tiff")),
        key=lambda f: f.split("-")[4],
    )

    paired = vignette < len(files)
    if paired:
        file = files[vignette]
        ann = read_annotation(annotation_path(client, auth, product_id, name, file))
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
            ann = read_annotation(annotation_path(client, auth, product_id, name, f))
            dists.append(
                haversine_km(
                    row["Center Lon"], row["Center Lat"], ann["lon"], ann["lat"]
                )
            )
        file = files[dists.index(min(dists))]

    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps({"product_id": product_id, "file": file}))
    return file


def download_vignette(client, auth: CdseAuth, row: dict) -> Path:
    """
    Download one vignette's measurement GeoTIFF (complex int16, radar geometry, ~85-110 MB) and its
    annotation and calibration XMLs, rather than the whole multi-GB product. Returns the measurement file's
    path; the XMLs sit beside it in the .SAFE layout, where s1wv.convert finds them.
    """
    name, product_id = row["Granule Name"], row["Product Id"]
    tiff = resolve_vignette(client, auth, row)
    stem = tiff.removesuffix(".tiff")
    annotation_path(client, auth, product_id, name, tiff)
    download_node(
        client,
        auth,
        product_id,
        name,
        ["annotation", "calibration", f"calibration-{stem}.xml"],
    )
    measurement = product_dir(name) / "measurement" / tiff
    if measurement.exists():
        print(f"    Skipping {tiff} (already exists)")
        return measurement
    return download_node(client, auth, product_id, name, ["measurement", tiff])


def download_vignettes(granules: pl.DataFrame) -> list[Path]:
    # Ensure no duplicates are included
    vignettes = granules.unique(
        subset=["Granule Name", "Vignette"], keep="first", maintain_order=True
    )
    print(f"{vignettes.height} vignettes requested")

    auth = CdseAuth()
    paths: list[Path] = []
    failures: list[tuple[str, str]] = []
    with cdse.cdse_client() as client:
        for i, row in enumerate(vignettes.iter_rows(named=True), start=1):
            label = f"{row['Granule Name']} vignette {row['Vignette']}"
            print(f"Downloading {i}/{vignettes.height} {label}")
            try:
                paths.append(download_vignette(client, auth, row))

            # RequestError: connection, timeout, or other network failure from pyreqwest
            # RuntimeError: login failure, non-200 status, offline product or size mismatch
            # OSError: couldn't write the file to disk
            # ET.ParseError: truncated or invalid annotation XML
            except (RequestError, RuntimeError, OSError, ET.ParseError) as exc:
                print(f"  FAILED: {exc}")
                failures.append((label, str(exc)))

    print(f"\nDone. {len(paths)} downloaded, {len(failures)} failed.")
    for label, err in failures:
        print(f"  {label}: {err}")
    return paths


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download Sentinel-1 WV vignettes from CDSE based on the vignettes listed in specified csv."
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
    args = parser.parse_args()

    granules = read_df(args.granule_file)
    if args.granule:
        granules = granules.filter(pl.col("Granule Name").is_in(args.granule))
        missing = set(args.granule) - set(granules["Granule Name"])
        if missing:
            print(f"Not in CSV: {', '.join(sorted(missing))}")
    download_vignettes(granules)


if __name__ == "__main__":
    main()
