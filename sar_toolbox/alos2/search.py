import argparse
import math
import re
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import UTC, date, datetime
from pathlib import Path

import polars as pl
from pyreqwest.client import SyncClientBuilder
from shapely.geometry import shape

from sar_toolbox.alos2.config import (
    ALOS2_DOWNLOAD_WORKERS,
    ALOS2_GEOTIFF_PATH,
    ALOS2_GRANULE_CSV_PATH,
    ALOS2_HH_ONLY_MODES,
    ALOS2_MODES,
    ALOS2_ORBIT_PAD,
    ALOS2_ORBIT_REF,
    ALOS2_ORBIT_REF_DATE,
    ALOS2_ORBITS_PER_DAY,
    ALOS2_TIF_PATH,
    JAXA_L22_BUCKET_URL,
    JAXA_L22_PREFIX,
)
from sar_toolbox.alos2.download import URL_COLUMNS, download_scenes, file_name
from sar_toolbox.alos2.pipeline import (
    SCENE_ERRORS,
    ConvertOptions,
    read_remotely,
    scene_to_geotiffs,
)
from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.utils.geometry import unwrap_antimeridian
from sar_toolbox.utils.parallel import run_parallel
from sar_toolbox.utils.results import (
    AoiInput,
    BaseSearchResult,
    PolarizationInput,
    has_polarizations,
    normalize_polarizations,
    resolve_aoi,
)
from sar_toolbox.utils.variables import (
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
    "Orbit Direction": pl.String,
    "Look Direction": pl.String,
    "Polarization": pl.String,
    "URL": pl.String,
    "HV URL": pl.String,
    "MSK URL": pl.String,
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
        "Orbit Direction": "ASCENDING" if direction == "A" else "DESCENDING",
        "Look Direction": "RIGHT" if look == "R" else "LEFT",
        "Polarization": "HH" if mode in ALOS2_HH_ONLY_MODES else "HH+HV",
    }


def list_scene_ids(client, orbit_lo: int, orbit_hi: int) -> list[str]:
    """List scene IDs between two orbit numbers (keys are sorted by orbit, so stop once past orbit_hi)."""
    scene_ids: list[str] = []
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

        for key in root.iterfind("s3:Contents/s3:Key", S3_NS):
            name = key.text.removeprefix(JAXA_L22_PREFIX)
            if int(name[5:10]) > orbit_hi:
                return scene_ids
            # One .json (STAC item) per scene; the other six files share its stem
            if name.endswith(".json"):
                scene_ids.append(name.removesuffix(".json"))

        token = root.find("s3:NextContinuationToken", S3_NS)
        if token is None:
            return scene_ids
        query["continuation-token"] = token.text


def fetch_footprint(client, scene_id: str, missing_ok: bool = False):
    """
    Scene footprint from its STAC item. The rest of the item has known defects, so only geometry is used.
    missing_ok=True returns None for a scene that isn't in the archive, instead of raising.
    """
    resp = (
        client.get(f"{JAXA_L22_BUCKET_URL}/{JAXA_L22_PREFIX}{scene_id}.json")
        .build()
        .send()
    )
    if missing_ok and resp.status in (403, 404):
        return None
    if resp.status != 200:
        raise RuntimeError(f"{resp.status} for {scene_id}.json")
    return unwrap_antimeridian(shape(resp.json()["geometry"]))


def scene_row(scene: dict, footprint) -> dict:
    """A table row: a scene parsed from its ID (parse_scene_id), plus its file URLs and footprint."""
    base = f"{JAXA_L22_BUCKET_URL}/{JAXA_L22_PREFIX}"
    return scene | {
        "URL": f"{base}{scene['Granule Name']}_HH_SLP.tif",
        "HV URL": f"{base}{scene['Granule Name']}_HV_SLP.tif"
        if scene["Polarization"] == "HH+HV"
        else None,
        "MSK URL": f"{base}{scene['Granule Name']}_MSK.tif",
        "Footprint WKT": footprint.wkt,
    }


def print_summary(df: pl.DataFrame) -> None:
    """Print the main columns of every scene."""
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


@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class SearchResult(BaseSearchResult):
    """PALSAR-2 ScanSAR L2.2 scenes found by search or looked up by ID, with how they were found."""

    modes: (
        tuple[str, ...] | None
    )  # beam modes searched (None: all, and for scenes looked up by ID)

    label = "ALOS-2 PALSAR-2 L2.2"
    polarization_choices = ("HH", "HV")
    csv_folder = ALOS2_GRANULE_CSV_PATH

    def acquisition_date(self) -> pl.Expr:
        return pl.col("Acquisition Date")

    def csv_name(self, request_info: str) -> str:
        if self.aoi is None:
            return f"ALOS-2_L2.2{self.location_part}_from_ids_requestMade{request_info}.csv"
        return f"ALOS-2_L2.2{self.location_part}_granules_{self.start}-{self.end}_requestMade{request_info}.csv"

    def download(
        self,
        convert: bool = True,
        clip: bool = False,
        bbox: list[float] | None = None,
        db: bool = False,
        mask: bool = False,
        speckle: SpeckleFilter | None = None,
        crs: str | None = None,
        out_dir: Path | str = ALOS2_GEOTIFF_PATH,
        overwrite: bool = False,
        keep_source: bool = False,
        workers: int = ALOS2_DOWNLOAD_WORKERS,
    ) -> "SearchResult":
        """
        Get the result's scenes as GeoTIFFs, as alos2-access does: the result's polarizations (see filter), or HH
        and HV where a scene has HV, up to `workers` scenes at a time with a progress bar. No login needed.
        - convert: True (default) writes calibrated gamma0 GeoTIFFs, optionally in dB, with a speckle filter and in
          crs (default: the scene's UTM zone), to out_dir. False downloads each scene's original GeoTIFFs (~400 MB
          per polarization) instead, whole.
        - clip: crop the GeoTIFFs to the AOI (or to bbox, [min_lon, min_lat, max_lon, max_lat], which a result
          from from_ids needs). A small enough crop (see pipeline.read_remotely) is read straight from JAXA's
          bucket, so only that part of each file is downloaded; a bigger one downloads whole files and crops them.
        - mask: with convert, set layover, shadow and invalid pixels to NaN (each scene's ~1 MB mask is downloaded
          for it); with convert=False, also download each scene's mask, as "MSK File".
        - keep_source: keep the downloaded .tifs (and masks) after converting (default: delete them).
        - overwrite: reconvert GeoTIFFs that already exist (default: keep them, and skip their download).
        Returns a new result whose .scenes has an "HH GeoTIFF" and "HV GeoTIFF" column (with convert=False, "HH
        File", "HV File" and, with mask, "MSK File") holding each scene's files (empty if it failed or the scene
        has no HV); .geotiffs (or .files) lists them.
        """
        pols = self.polarizations or ("HH", "HV")
        if not convert:
            if clip:
                raise ValueError(
                    "clip=True needs convert=True: clipping reads just the AOI and converts it to a GeoTIFF; "
                    "original files are only downloaded whole"
                )
            return self._download_originals(mask, workers)
        if workers < 1:
            raise ValueError("workers must be at least 1")
        crop_bbox = self.clip_bbox(clip, bbox)
        columns = [f"{p} GeoTIFF" for p in pols]
        scenes = self.scenes.unique(
            subset="Granule Name", keep="first", maintain_order=True
        )
        if scenes.is_empty():
            return self._with_geotiffs({}, columns)

        remote, reason = read_remotely(crop_bbox)
        how = (
            "reading only the cropped area remotely"
            if remote
            else "downloading whole files"
        )
        print(f"{self.label}: {how} ({reason})")
        options = ConvertOptions(
            polarizations=tuple(pols),
            db=db,
            mask=mask,
            speckle=speckle,
            crs=crs,
            out_dir=out_dir,
            overwrite=overwrite,
            keep_source=keep_source,
        )
        results, failures = run_parallel(
            scene_to_geotiffs,
            {
                row["Granule Name"]: (
                    row["Granule Name"],
                    (row, remote, crop_bbox, self.location, options),
                )
                for row in scenes.iter_rows(named=True)
            },
            workers=workers,
            errors=SCENE_ERRORS,
        )
        tifs = {
            (name,): {f"{pol} GeoTIFF": path for pol, path in res.items()}
            for name, res in results.items()
            if res
        }
        n_tifs = sum(len(t) for t in tifs.values())
        print(f"\nDone. {n_tifs} GeoTIFFs written, {len(failures)} scenes failed.")
        for name, err in failures:
            print(f"  {name}: {err}")
        return self._with_geotiffs(tifs, columns)

    def _download_originals(self, mask: bool, workers: int) -> "SearchResult":
        """download(convert=False): each scene's original GeoTIFFs (and masks), as "<pol> File" columns."""
        kinds = list(self.polarizations or ("HH", "HV")) + (["MSK"] if mask else [])
        downloaded = set(
            download_scenes(
                self.scenes,
                polarizations=self.polarizations or ("HH", "HV"),
                mask=mask,
                workers=workers,
            )
        )
        files = {}
        for row in self.scenes.iter_rows(named=True):
            for kind in kinds:
                url = row[URL_COLUMNS[kind]]
                path = ALOS2_TIF_PATH / f"{file_name(url)}.tif" if url else None
                if path in downloaded:
                    files.setdefault((row["Granule Name"],), {})[f"{kind} File"] = path
        return self._with_files(files, [f"{kind} File" for kind in kinds])


def from_aoi(
    aoi: AoiInput,
    start: str,
    end: str,
    modes: list[str] | None = None,
    polarizations: PolarizationInput | None = None,
    location: str | None = None,
    workers: int = 16,
) -> SearchResult:
    """
    PALSAR-2 ScanSAR L2.2 scenes in JAXA's public archive intersecting aoi (a SEARCH_AOIS name, a bbox string or
    tuple, or a shapely geometry in lon/lat) between start and end (YYYY-MM-DD, inclusive), oldest first,
    optionally only the given beam modes and only scenes with every one of polarizations ("HH" and/or "HV"; HV
    means dual-pol scenes). location labels the result (and the name of a CSV saved with save_csv); it defaults
    to the AOI's name, if given by name. Returns a SearchResult: the scenes (.scenes) and the search's settings.
    """
    aoi, name = resolve_aoi(aoi)
    location = location or name
    _, min_lat, _, max_lat = aoi.bounds
    start_date, end_date = date.fromisoformat(start), date.fromisoformat(end)

    with SyncClientBuilder().build() as client:
        scene_ids = list_scene_ids(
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

    rows = [
        scene_row(scene, footprint)
        for scene, footprint in zip(candidates, footprints)
        if footprint.intersects(aoi)
    ]
    df = pl.DataFrame(rows, schema=SCHEMA).sort("Acquisition Date")
    if polarizations is not None:
        polarizations = normalize_polarizations(polarizations)
        unknown = [
            p for p in polarizations if p not in SearchResult.polarization_choices
        ]
        if unknown:
            raise ValueError(
                f"unknown polarization(s) {', '.join(unknown)}; choose from "
                f"{', '.join(SearchResult.polarization_choices)}"
            )
        n_any = df.height
        df = df.filter(has_polarizations(polarizations))
        print(
            f"{df.height} of {n_any} scenes have {'+'.join(polarizations)} (only those are kept)"
        )

    if df.is_empty():
        print(
            "No PALSAR-2 L2.2 scenes intersect this AOI in the date range. JAXA's free ScanSAR "
            "archive mostly covers tropical land, coasts and polar regions; open ocean and much of "
            "the US, Europe and the Middle East are rarely or never observed."
        )
    print_summary(df)

    return SearchResult(
        scenes=df,
        aoi=aoi,
        start=start,
        end=end,
        location=location,
        n_found=df.height,
        polarizations=polarizations,
        modes=tuple(modes) if modes else None,
    )


def from_ids(scene_ids: list[str], workers: int = 16) -> SearchResult:
    """
    The PALSAR-2 ScanSAR L2.2 scenes with these IDs (e.g. ALOS2585563700-250327_WBDR2.2GUD; a file name or URL
    containing one also works), from JAXA's public archive, oldest first: the same columns as from_aoi,
    footprints included. IDs the archive doesn't have are listed. Returns a SearchResult with no AOI.
    """
    wanted, not_ids = [], []
    for value in scene_ids:
        m = SCENE_RE.search(value)
        if m is None:
            not_ids.append(value)
        elif m.group(0) not in wanted:
            wanted.append(m.group(0))
    if not_ids:
        raise ValueError(
            "these aren't PALSAR-2 L2.2 scene IDs (like ALOS2585563700-250327_WBDR2.2GUD): "
            + ", ".join(not_ids)
        )
    if not wanted:
        raise ValueError("give at least one scene ID")

    with SyncClientBuilder().build() as client:
        with ThreadPoolExecutor(workers) as pool:
            footprints = list(
                pool.map(lambda s: fetch_footprint(client, s, missing_ok=True), wanted)
            )

    rows = [
        scene_row(parse_scene_id(scene_id), footprint)
        for scene_id, footprint in zip(wanted, footprints)
        if footprint is not None
    ]
    df = pl.DataFrame(rows, schema=SCHEMA).sort("Acquisition Date")

    missing = [s for s, footprint in zip(wanted, footprints) if footprint is None]
    if missing:
        print(
            f"{len(missing)} of {len(wanted)} IDs aren't in JAXA's archive: "
            + ", ".join(missing)
        )
    print_summary(df)
    return SearchResult._from_ids(df, modes=None)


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
        "--polarization",
        "--pol",
        nargs="+",
        type=str.upper,
        choices=list(SearchResult.polarization_choices),
        help="Only scenes with all of these polarizations (HV: dual-pol scenes only). Defaults to every scene.",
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
        modes=args.mode,
        polarizations=args.polarization,
        location=args.location,
    )
    result.save_csv(request_date)


if __name__ == "__main__":
    main()
