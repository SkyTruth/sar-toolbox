import argparse
import math
import re
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, date, datetime

import polars as pl
from pyreqwest.client import SyncClientBuilder
from shapely.geometry import box, shape

from sar_toolbox.alos2.config import (
    ALOS2_GRANULE_CSV_PATH,
    ALOS2_HH_ONLY_MODES,
    ALOS2_MODES,
    ALOS2_ORBIT_PAD,
    ALOS2_ORBIT_REF,
    ALOS2_ORBIT_REF_DATE,
    ALOS2_ORBITS_PER_DAY,
    JAXA_L22_BUCKET_URL,
    JAXA_L22_PREFIX,
)
from sar_toolbox.utils.geometry import unwrap_antimeridian
from sar_toolbox.utils.variables import (
    REQUEST_DATE,
    SEARCH_AOIS,
)

# e.g. ALOS2585563700-250327_WBDR2.2GUD: orbit, frame, date, beam mode, look (R/L), direction (A/D)
SCENE_RE = re.compile(r"ALOS2(\d{5})(\d{4})-(\d{6})_(\w{3})([RL])2\.2GU([AD])")
S3_NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
INCLINATION = math.radians(97.9)
# Scenes are ~350 km tall and the frame -> latitude estimate is good to ~1.3 deg
LAT_MARGIN_DEG = 3.0

SCHEMA = {
    "Granule Name": pl.String,
    "Platform": pl.String,
    "Beam Mode": pl.String,
    "Path Number": pl.Int32,
    "Frame Number": pl.Int32,
    "Orbit": pl.Int32,
    "Acquisition Date": pl.Date,
    "Ascending or Descending?": pl.String,
    "Look Direction": pl.String,
    "Polarization": pl.String,
    "URL": pl.String,
    "HV URL": pl.String,
    "MSK URL": pl.String,
    "HH Size (MB)": pl.Float64,
    "HV Size (MB)": pl.Float64,
    "MSK Size (MB)": pl.Float64,
    "Footprint WKT": pl.String,
}


def orbit_for_date(d: date) -> int:
    return round(
        ALOS2_ORBIT_REF + ALOS2_ORBITS_PER_DAY * (d - ALOS2_ORBIT_REF_DATE).days
    )


def frame_latitude(frame: int) -> float:
    """Approximate scene-centre latitude; frame / 20 is the argument of latitude in degrees."""
    return math.degrees(
        math.asin(math.sin(INCLINATION) * math.sin(math.radians(frame * 0.05)))
    )


def parse_scene_id(scene_id: str) -> dict | None:
    m = SCENE_RE.fullmatch(scene_id)
    if m is None:
        return None
    orbit, frame, yymmdd, mode, look, direction = m.groups()
    orbit = int(orbit)
    return {
        "Granule Name": scene_id,
        "Platform": "ALOS-2",
        "Beam Mode": mode,
        "Path Number": (14 * orbit + 23) % 207 + 1,
        "Frame Number": int(frame),
        "Orbit": orbit,
        "Acquisition Date": date(
            2000 + int(yymmdd[:2]), int(yymmdd[2:4]), int(yymmdd[4:])
        ),
        "Ascending or Descending?": "ASCENDING" if direction == "A" else "DESCENDING",
        "Look Direction": "RIGHT" if look == "R" else "LEFT",
        "Polarization": "HH" if mode in ALOS2_HH_ONLY_MODES else "HH+HV",
    }


def list_scene_ids(
    client, orbit_lo: int, orbit_hi: int
) -> tuple[list[str], dict[str, int]]:
    """
    Scene IDs between two orbit numbers, and the size in bytes of every file listed, by file name (keys are
    sorted by orbit, so stop once past orbit_hi).
    """
    scene_ids: list[str] = []
    sizes: dict[str, int] = {}
    query = {
        "list-type": "2",
        "prefix": JAXA_L22_PREFIX,
        "start-after": f"{JAXA_L22_PREFIX}ALOS2{orbit_lo:05d}",
    }
    while True:
        resp = client.get(JAXA_L22_BUCKET_URL).query(query).build().send()
        if resp.status != 200:
            raise RuntimeError(f"{resp.status} listing {JAXA_L22_PREFIX}")
        root = ET.fromstring(resp.bytes())

        for item in root.iterfind("s3:Contents", S3_NS):
            name = item.findtext("s3:Key", namespaces=S3_NS).removeprefix(
                JAXA_L22_PREFIX
            )
            if int(name[5:10]) > orbit_hi:
                return scene_ids, sizes
            sizes[name] = int(item.findtext("s3:Size", namespaces=S3_NS))
            # One .json (STAC item) per scene; the other six files share its stem
            if name.endswith(".json"):
                scene_ids.append(name.removesuffix(".json"))

        token = root.find("s3:NextContinuationToken", S3_NS)
        if token is None:
            return scene_ids, sizes
        query["continuation-token"] = token.text


def fetch_footprint(client, scene_id: str):
    """Scene footprint from its STAC item. The rest of the item has known defects, so only geometry is used."""
    resp = (
        client.get(f"{JAXA_L22_BUCKET_URL}/{JAXA_L22_PREFIX}{scene_id}.json")
        .build()
        .send()
    )
    if resp.status != 200:
        raise RuntimeError(f"{resp.status} for {scene_id}.json")
    return unwrap_antimeridian(shape(resp.json()["geometry"]))


def search_scenes(
    bbox: str,
    start: str,
    end: str,
    modes: list[str] | None = None,
    request_info: str = REQUEST_DATE,
    location: str | None = None,
    workers: int = 16,
) -> pl.DataFrame:
    min_lon, min_lat, max_lon, max_lat = (float(v) for v in bbox.split(","))
    aoi = box(min_lon, min_lat, max_lon, max_lat)
    start_date, end_date = date.fromisoformat(start), date.fromisoformat(end)

    with SyncClientBuilder().build() as client:
        scene_ids, sizes = list_scene_ids(
            client,
            orbit_for_date(start_date) - ALOS2_ORBIT_PAD,
            orbit_for_date(end_date) + ALOS2_ORBIT_PAD,
        )

        # Filter on what the name tells us before fetching any footprints
        candidates = []
        for scene_id in scene_ids:
            scene = parse_scene_id(scene_id)
            if scene is None or not start_date <= scene["Acquisition Date"] <= end_date:
                continue
            if modes and scene["Beam Mode"] not in modes:
                continue
            lat = frame_latitude(scene["Frame Number"])
            if min_lat - LAT_MARGIN_DEG <= lat <= max_lat + LAT_MARGIN_DEG:
                candidates.append(scene)

        with ThreadPoolExecutor(workers) as pool:
            footprints = list(
                pool.map(
                    lambda s: fetch_footprint(client, s["Granule Name"]), candidates
                )
            )

    base = f"{JAXA_L22_BUCKET_URL}/{JAXA_L22_PREFIX}"

    def size_mb(file: str) -> float | None:
        return round(sizes[file] / 1e6, 2) if file in sizes else None

    rows = []
    for scene, footprint in zip(candidates, footprints):
        if not footprint.intersects(aoi):
            continue
        stem = scene["Granule Name"]
        has_hv = scene["Polarization"] == "HH+HV"
        rows.append(
            scene
            | {
                "URL": f"{base}{stem}_HH_SLP.tif",
                "HV URL": f"{base}{stem}_HV_SLP.tif" if has_hv else None,
                "MSK URL": f"{base}{stem}_MSK.tif",
                "HH Size (MB)": size_mb(f"{stem}_HH_SLP.tif"),
                "HV Size (MB)": size_mb(f"{stem}_HV_SLP.tif") if has_hv else None,
                "MSK Size (MB)": size_mb(f"{stem}_MSK.tif"),
                "Footprint WKT": footprint.wkt,
            }
        )
    df = pl.DataFrame(rows, schema=SCHEMA).sort("Acquisition Date")

    location_part = f"_{location}" if location is not None else ""
    ALOS2_GRANULE_CSV_PATH.mkdir(parents=True, exist_ok=True)
    df.write_csv(
        ALOS2_GRANULE_CSV_PATH
        / f"ALOS-2_L2.2{location_part}_granules_{start}-{end}_requestMade{request_info}.csv"
    )
    if df.is_empty():
        print(
            "No PALSAR-2 L2.2 scenes intersect this AOI in the date range. JAXA's free ScanSAR "
            "archive mostly covers tropical land, coasts and polar regions; open ocean and much of "
            "the US, Europe and the Middle East are rarely or never observed."
        )
    print(
        df.select(
            [
                "Granule Name",
                "Acquisition Date",
                "Beam Mode",
                "Polarization",
                "URL",
            ]
        )
    )

    return df


def main() -> None:
    parser = argparse.ArgumentParser(
        description="List JAXA's public S3 archive to return a csv file of PALSAR-2 ScanSAR L2.2 scenes."
    )
    parser.add_argument(
        "--mode",
        nargs="+",
        choices=ALOS2_MODES,
        help="Only these beam modes. WBD/WWD/VBD are HH+HV; WBS/WWS are HH only.",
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
        help=("End Date: YYYY-MM-DD"),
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

    search_scenes(
        bbox=bbox,
        start=args.start,
        end=args.end,
        modes=args.mode,
        request_info=request_date,
        location=location,
    )


if __name__ == "__main__":
    main()
