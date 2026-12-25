"""
What a search returns: the scenes it found, plus the search that found them. Each sensor's search module
subclasses BaseSearchResult as SearchResult, adding its own search settings (e.g. s1grd.search.SearchResult has
mode).

Results are frozen: their attributes can't be reassigned, so the scenes always match the AOI, dates and settings
recorded with them. Fewer scenes come from filter, head, tail and with_scenes, which return a new result with
every attribute updated together; a wider date range or more polarizations come from searching again.

Also the helpers every search uses to take its AOI: resolve_aoi turns a SEARCH_AOIS name, a bbox or a shapely
geometry into one geometry, and query_geometry makes a version of it simple enough to send to a catalogue.
"""

from dataclasses import dataclass, replace
from datetime import date
from pathlib import Path
from typing import ClassVar

import geopandas as gpd
import polars as pl
import shapely
from shapely.geometry import box
from shapely.geometry.base import BaseGeometry

from sar_toolbox.utils.geometry import footprints
from sar_toolbox.utils.variables import REQUEST_DATE, SEARCH_AOIS

# Most vertices sent to a catalogue in one search; more detailed AOIs are sent as their convex hull or bounding
# box, which can make a request URL too long otherwise
MAX_QUERY_VERTICES = 200

# What from_aoi() accepts as an AOI
AoiInput = str | tuple[float, ...] | list[float] | BaseGeometry
# What from_aoi() and filter() accept as polarizations: one ("VH") or several (["VV", "VH"])
PolarizationInput = str | list[str] | tuple[str, ...]


# eq=False: the generated __eq__ would compare DataFrames with ==, which is element-wise in polars, not a bool.
# repr=False: keep the summary __repr__ below; subclasses need it too, or their generated __repr__ replaces it.
# kw_only=True: subclasses can add fields without defaults after the base's.
@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class BaseSearchResult:
    # One row per scene (per vignette for S1 WV)
    scenes: pl.DataFrame
    # The area searched, in lon/lat (a box for a bbox or a SEARCH_AOIS name); None for a result built from scene
    # IDs (from_ids), which has no AOI
    aoi: BaseGeometry | None
    # YYYY-MM-DD; filter(start=...) can move it later. From IDs: the earliest scene's date (None if no scenes)
    start: str | None
    # YYYY-MM-DD; filter(end=...) can move it earlier. From IDs: the latest scene's date (None if no scenes)
    end: str | None
    location: str | None  # AOI name or location label, if one was given
    n_found: (
        int  # scenes the search or lookup found, so a filtered result can say "2 of 4"
    )
    polarizations: tuple[str, ...] | None = (
        None  # only these (every scene has all of them); None: all
    )

    # Subclasses override:
    label = "SAR"  # shown in the summary
    row_noun = "scenes"
    key_columns: ClassVar[tuple[str, ...]] = ("Granule Name",)  # identify a row
    polarization_choices: ClassVar[tuple[str, ...] | None] = (
        None  # None: filtering by polarization isn't supported
    )
    csv_folder: ClassVar[
        Path
    ]  # where save_csv writes (the sensor's *_GRANULE_CSV_PATH)

    @classmethod
    def _from_ids(cls, scenes: pl.DataFrame, **settings):
        """
        A result of scenes looked up by ID rather than searched for: no AOI, and the dates of its earliest and
        latest scenes as start and end. settings are the sensor's own fields (e.g. mode for s1grd).
        """
        result = cls(
            scenes=scenes,
            aoi=None,
            start=None,
            end=None,
            location=None,
            n_found=scenes.height,
            **settings,
        )
        if not scenes.height:
            return result
        days = scenes.select(result.acquisition_date()).to_series()
        return replace(result, start=days.min().isoformat(), end=days.max().isoformat())

    @property
    def bbox(self) -> tuple[float, float, float, float] | None:
        """The AOI's bounds, (min_lon, min_lat, max_lon, max_lat): what convert crops to. None without an AOI."""
        return self.aoi.bounds if self.aoi is not None else None

    @property
    def footprints(self) -> gpd.GeoDataFrame:
        """
        The scenes' footprints as a GeoDataFrame in lon/lat (EPSG:4326): one row per scene (per vignette for S1 WV),
        with .scenes' other columns, so it always matches this result's scenes (after filter, head, ...). The
        footprints come from each scene's catalogue with the search or lookup; nothing more is fetched.
        """
        return footprints(self.scenes)

    def acquisition_date(self) -> pl.Expr:
        """Each scene's acquisition date (UTC) as a polars Date expression; subclasses override."""
        raise NotImplementedError

    # ---- Saving: from_aoi and from_ids don't write files; save_csv does, when asked (the commands always do) ----

    @property
    def location_part(self) -> str:
        """The location label as it goes in a CSV's name ("_<location>"), or "" without one."""
        return f"_{self.location}" if self.location else ""

    def csv_name(self, request_info: str) -> str:
        """The CSV's file name (each sensor names its own); request_info is the time it's saved, in the name."""
        raise NotImplementedError

    def save_csv(self, request_info: str = REQUEST_DATE) -> Path:
        """
        Write .scenes (as they are now: filtered, or with downloaded files' columns) as a CSV in the sensor's
        granule folder, named for the search (or from_ids) and request_info, and return its path. The download
        commands (--granule-file) and the viewer notebook read these.
        """
        self.csv_folder.mkdir(parents=True, exist_ok=True)
        path = self.csv_folder / self.csv_name(request_info)
        self.scenes.write_csv(path)
        print(f"Saved {path}")
        return path

    # ---- Downloaded files and GeoTIFFs: kept as columns of .scenes, so filtering keeps them lined up with their
    # scenes. download(convert=False) adds "File" columns (the original files); download() adds "GeoTIFF" columns.

    def _columns_ending(self, suffix: str) -> list[str]:
        return [
            c for c in self.scenes.columns if c == suffix or c.endswith(f" {suffix}")
        ]

    def _paths_in(self, cols: list[str]) -> list[Path]:
        if not cols:
            return []
        return [
            Path(value)
            for row in self.scenes.select(cols).iter_rows()
            for value in row
            if value is not None
        ]

    @property
    def file_columns(self) -> list[str]:
        """The .scenes columns download(convert=False) added: "File", or one per polarization such as "VH File"."""
        return self._columns_ending("File")

    @property
    def files(self) -> list[Path]:
        """Every downloaded original file of the result's scenes, scene by scene (empty until download)."""
        return self._paths_in(self.file_columns)

    @property
    def geotiff_columns(self) -> list[str]:
        """The .scenes columns download() added: "GeoTIFF", or one per polarization such as "VH GeoTIFF"."""
        return self._columns_ending("GeoTIFF")

    @property
    def geotiffs(self) -> list[Path]:
        """Every GeoTIFF download() wrote for the result's scenes, scene by scene (empty until download)."""
        return self._paths_in(self.geotiff_columns)

    def _attach(
        self,
        paths: dict[tuple, dict[str, Path]],
        columns: list[str],
        replaces: list[str],
    ):
        """
        A new result with columns added to .scenes holding each scene's paths. paths maps a scene's key_columns
        values to {column: path}; scenes missing from it (a failure), and columns a scene has no path for, are
        left empty. The replaces columns (from an earlier download) are dropped first.
        """
        keys = list(self.key_columns)
        table = pl.DataFrame(
            [
                dict(zip(keys, key))
                | {c: str(p[c]) if c in p else None for c in columns}
                for key, p in paths.items()
            ],
            schema={k: self.scenes.schema[k] for k in keys}
            | {c: pl.String for c in columns},
        )
        scenes = self.scenes.drop(replaces).join(
            table, on=keys, how="left", maintain_order="left"
        )
        return replace(self, scenes=scenes)

    def _with_files(self, files: dict[tuple, dict[str, Path]], columns: list[str]):
        """A new result with the downloaded original files as "File" columns (see _attach)."""
        return self._attach(files, columns, self.file_columns)

    def _with_geotiffs(self, tifs: dict[tuple, dict[str, Path]], columns: list[str]):
        """A new result with the GeoTIFFs download() wrote as "GeoTIFF" columns (see _attach)."""
        return self._attach(tifs, columns, self.geotiff_columns)

    def clip_bbox(
        self, clip: bool, bbox: list[float] | tuple | None = None
    ) -> list[float] | None:
        """
        The [min_lon, min_lat, max_lon, max_lat] download(clip=True) crops to: bbox if given, otherwise the
        result's AOI bounds. None without clip. Raises if clip is asked for with neither (a from_ids result has
        no AOI, so it needs bbox).
        """
        if not clip:
            return None
        if bbox is not None:
            return [float(v) for v in bbox]
        if self.bbox is None:
            raise ValueError(
                "this result has no AOI (it was looked up by ID), so clip=True needs bbox=[min_lon, min_lat, "
                "max_lon, max_lat]"
            )
        return list(self.bbox)

    def download(self):
        """
        Download the result's scenes and convert them to GeoTIFFs (each sensor's SearchResult defines it, with
        its own conversion options): clip=True crops them to the AOI (or bbox=), reading only that part of each
        file where the sensor allows; convert=False downloads the original files instead.
        """
        # TODO: the sensors' download(convert=True) methods share their structure (a task per scene, remote or
        # whole-file reads, run_parallel, GeoTIFF columns, the summary printed at the end), and their
        # <sensor>/pipeline.py modules share their shape (ConvertOptions, read_remotely, scene_to_geotiffs); move
        # the shared part here, leaving each sensor its own pipeline and options.
        raise NotImplementedError

    def __len__(self) -> int:
        return self.scenes.height

    def __repr__(self) -> str:
        if self.aoi is None:
            kind, aoi = "lookup", "  From IDs (no AOI)\n"
        else:
            where = f"{self.location} " if self.location else ""
            bbox = ", ".join(f"{v:g}" for v in self.bbox)
            shape = (
                ""
                if is_box(self.aoi)
                else f"{self.aoi.geom_type}, {shapely.get_num_coordinates(self.aoi)} vertices, bounds "
            )
            kind, aoi = "search", f"  AOI: {where}({shape}{bbox})\n"
        dates = f"{self.start} to {self.end}" if self.start else "no dates"
        count = (
            f"{len(self)}"
            if len(self) == self.n_found
            else f"{len(self)} of {self.n_found}"
        )
        pols = f", {'+'.join(self.polarizations)} only" if self.polarizations else ""
        n_files, n_tifs = len(self.files), len(self.geotiffs)
        downloaded = (
            f"  Downloaded: {n_files} file{'' if n_files == 1 else 's'}\n"
            if self.file_columns
            else ""
        ) + (
            f"  Converted: {n_tifs} GeoTIFF{'' if n_tifs == 1 else 's'}\n"
            if self.geotiff_columns
            else ""
        )
        return (
            f"{self.label} {kind}: {count} {self.row_noun}{pols}, {dates}\n"
            f"{aoi}"
            f"{downloaded}"
        ).rstrip("\n")

    # ---- Narrowing: each returns a new result, with every attribute updated together ----

    def filter(
        self,
        *predicates: pl.Expr,
        polarizations: PolarizationInput | None = None,
        start: str | None = None,
        end: str | None = None,
    ):
        """
        A new result with fewer scenes:
        - predicates: polars expressions, as in DataFrame.filter, e.g. pl.col("Online")
        - polarizations: only these (e.g. "VH" or ["VV", "VH"]); scenes without all of them are dropped. Must
          be among the result's current polarizations, if it already has some.
        - start, end (YYYY-MM-DD, inclusive): a narrower date range, within the current one
        filter only ever narrows: for more scenes, polarizations or dates, search again.
        """
        scenes = self.scenes.filter(*predicates) if predicates else self.scenes
        changes = {}

        if polarizations is not None:
            pols = normalize_polarizations(polarizations)
            if self.polarization_choices is None:
                raise ValueError(
                    f"{self.label} results can't be filtered by polarization"
                )
            unknown = [p for p in pols if p not in self.polarization_choices]
            if unknown:
                raise ValueError(
                    f"unknown polarization(s) {', '.join(unknown)}; choose from "
                    f"{', '.join(self.polarization_choices)}"
                )
            if self.polarizations is not None:
                removed = [p for p in pols if p not in self.polarizations]
                if removed:
                    raise ValueError(
                        f"this result only has {', '.join(self.polarizations)}, so it can't be filtered to "
                        f"{', '.join(removed)}; search again for other polarizations"
                    )
            before = scenes
            scenes = scenes.filter(has_polarizations(pols))
            if before.height and not scenes.height:
                found = ", ".join(sorted(before["Polarization"].unique().drop_nulls()))
                print(f"No scenes have {'+'.join(pols)} (these have: {found})")
            # Downloaded files and GeoTIFFs of the polarizations filtered out go too (e.g. "VV File" when keeping VH)
            scenes = scenes.drop(
                [
                    f"{p} {kind}"
                    for p in self.polarization_choices
                    for kind in ("File", "GeoTIFF")
                    if p not in pols and f"{p} {kind}" in scenes.columns
                ]
            )
            changes["polarizations"] = pols

        if start is not None or end is not None:
            if self.start is None:
                raise ValueError(
                    "this result has no scenes, so there are no dates to narrow"
                )
            new_start, new_end = start or self.start, end or self.end
            for value in (new_start, new_end):
                date.fromisoformat(value)  # raises ValueError if not YYYY-MM-DD
            if not self.start <= new_start <= new_end <= self.end:
                raise ValueError(
                    f"{new_start} to {new_end} isn't within this result's {self.start} to {self.end}; filter "
                    "only narrows the dates (search again for a wider range)"
                )
            day = self.acquisition_date()
            scenes = scenes.filter(
                day.is_between(
                    date.fromisoformat(new_start), date.fromisoformat(new_end)
                )
            )
            changes |= {"start": new_start, "end": new_end}

        return replace(self, scenes=scenes, **changes)

    def head(self, n: int = 5):
        """A new result with the first n scenes."""
        return replace(self, scenes=self.scenes.head(n))

    def tail(self, n: int = 5):
        """A new result with the last n scenes."""
        return replace(self, scenes=self.scenes.tail(n))

    def sort(self, *by, **kwargs):
        """A new result with the scenes reordered; arguments as in DataFrame.sort, e.g. sort("Product Start")."""
        return replace(self, scenes=self.scenes.sort(*by, **kwargs))

    def with_scenes(self, scenes: pl.DataFrame):
        """
        A new result holding scenes: any DataFrame made from this result's .scenes (e.g. joined or reshaped
        with polars). Its rows must all be scenes this result already has, identified by key_columns; extra
        columns are kept.
        """
        missing_cols = [c for c in self.key_columns if c not in scenes.columns]
        if missing_cols:
            raise ValueError(f"scenes needs the column(s) {', '.join(missing_cols)}")
        keys = list(self.key_columns)
        unknown = (
            scenes.select(keys)
            .unique()
            .join(self.scenes.select(keys).unique(), on=keys, how="anti")
        )
        if unknown.height:
            raise ValueError(
                f"{unknown.height} row(s) aren't scenes in this result, e.g. "
                f"{unknown.row(0, named=True)}; with_scenes only takes rows from this result"
            )
        return replace(self, scenes=scenes)


def parse_bbox(bbox: str) -> tuple[float, float, float, float]:
    """'min_lon,min_lat,max_lon,max_lat' as a tuple of floats."""
    min_lon, min_lat, max_lon, max_lat = (float(v) for v in bbox.split(","))
    return min_lon, min_lat, max_lon, max_lat


def normalize_polarizations(polarizations: PolarizationInput) -> tuple[str, ...]:
    """'vh' or ['VV', 'vh'] as ('VH',) or ('VV', 'VH'), upper case, without repeats."""
    if isinstance(polarizations, str):
        polarizations = [polarizations]
    pols = tuple(dict.fromkeys(p.strip().upper() for p in polarizations))
    if not pols:
        raise ValueError("give at least one polarization")
    return pols


def has_polarizations(pols: tuple[str, ...]) -> pl.Expr:
    """
    True for scenes whose Polarization column lists every one of pols. The column is the catalogue's own text,
    e.g. "VV&VH" (CDSE) or "HH+HV" (ALOS-2), so it's split into its two-letter codes first.
    """
    codes = pl.col("Polarization").str.extract_all(r"[HV]{2}")
    return pl.all_horizontal([codes.list.contains(p) for p in pols])


def polarizations_in(scenes: pl.DataFrame, choices: tuple[str, ...]) -> list[str]:
    """The polarizations any of scenes has (from its Polarization column), in the order of choices."""
    present = set(
        scenes.select(pl.col("Polarization").str.extract_all(r"[HV]{2}").explode())
        .to_series()
        .drop_nulls()
    )
    return [p for p in choices if p in present]


def is_box(geom: BaseGeometry) -> bool:
    """True if geom is an axis-aligned rectangle (e.g. made from a bbox)."""
    return geom.geom_type == "Polygon" and geom.equals(box(*geom.bounds))


def resolve_aoi(aoi: AoiInput) -> tuple[BaseGeometry, str | None]:
    """
    A search's AOI as a lon/lat geometry, plus its name if it was given by name. Accepts:
    - a name from SEARCH_AOIS, e.g. "drc-test-area" (its bbox)
    - a bbox string, "min_lon,min_lat,max_lon,max_lat"
    - a bbox tuple or list, (min_lon, min_lat, max_lon, max_lat)
    - a shapely geometry in lon/lat (EPSG:4326), e.g. a polygon loaded from a GeoJSON
    """
    name = None
    if isinstance(aoi, str):
        if "," in aoi:
            geom = box(*parse_bbox(aoi))
        elif aoi in SEARCH_AOIS:
            name = aoi
            geom = box(*parse_bbox(SEARCH_AOIS[aoi]["bbox"]))
        else:
            raise ValueError(
                f"{aoi!r} is neither a bbox ('min_lon,min_lat,max_lon,max_lat') nor an AOI name; names are "
                f"{', '.join(sorted(SEARCH_AOIS))}"
            )
    elif isinstance(aoi, (tuple, list)):
        if len(aoi) != 4:
            raise ValueError(
                f"a bbox needs 4 numbers (min_lon, min_lat, max_lon, max_lat), not {len(aoi)}"
            )
        geom = box(*(float(v) for v in aoi))
    elif isinstance(aoi, BaseGeometry):
        geom = aoi
    else:
        raise TypeError(
            "aoi must be a SEARCH_AOIS name, a bbox string, tuple or list, or a shapely geometry, not "
            f"{type(aoi).__name__}"
        )

    if geom.is_empty:
        raise ValueError("the AOI is empty")
    min_x, min_y, max_x, max_y = geom.bounds
    if not (-180 <= min_x <= max_x <= 180 and -90 <= min_y <= max_y <= 90):
        raise ValueError(
            f"the AOI's bounds {geom.bounds} aren't longitude/latitude; give it in EPSG:4326 (e.g. "
            "gdf.to_crs(4326) first)"
        )
    return geom, name


def query_geometry(aoi: BaseGeometry) -> BaseGeometry:
    """
    The AOI as sent to a catalogue: itself if it's a point or polygon of at most MAX_QUERY_VERTICES vertices,
    otherwise its convex hull, or failing that its bounding box. Both contain the AOI, so the catalogue returns
    every scene the AOI would, plus perhaps a few that only touch the hull or box; searches that have each
    scene's footprint drop those by checking the footprint against the AOI itself.
    """
    for candidate in (aoi, aoi.convex_hull):
        if (
            candidate.geom_type in ("Point", "Polygon")
            and shapely.get_num_coordinates(candidate) <= MAX_QUERY_VERTICES
        ):
            return candidate
    return box(*aoi.bounds)
