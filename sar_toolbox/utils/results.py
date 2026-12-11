"""
What a search returns: the scenes it found, plus the search that found them. Each sensor's search module
subclasses BaseSearchResult as SearchResult, adding its own search settings (e.g. s1grd.search.SearchResult has
mode).

Results are frozen: their attributes can't be reassigned, so the scenes always match the AOI, dates and settings
recorded with them. A different date range or set of scenes comes from searching again (or, later, from methods
that return a new result with every attribute updated together).

Also the helpers every search uses to take its AOI: resolve_aoi turns a SEARCH_AOIS name, a bbox or a shapely
geometry into one geometry, and query_geometry makes a version of it simple enough to send to a catalogue.
"""

from dataclasses import dataclass
from pathlib import Path

import polars as pl
import shapely
from shapely.geometry import box
from shapely.geometry.base import BaseGeometry

from sar_toolbox.utils.variables import SEARCH_AOIS

# Most vertices sent to a catalogue in one search; more detailed AOIs are sent as their convex hull or bounding
# box, which can make a request URL too long otherwise
MAX_QUERY_VERTICES = 200

# What search() accepts as an AOI
AoiInput = str | tuple[float, ...] | list[float] | BaseGeometry


# eq=False: the generated __eq__ would compare DataFrames with ==, which is element-wise in polars, not a bool.
# repr=False: keep the summary __repr__ below; subclasses need it too, or their generated __repr__ replaces it.
# kw_only=True: subclasses can add fields without defaults after the base's.
@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class BaseSearchResult:
    # One row per scene (per vignette for S1 WV): the same table saved to csv_path
    scenes: pl.DataFrame
    aoi: BaseGeometry  # the area searched, in lon/lat (a box for a bbox or a SEARCH_AOIS name)
    start: str  # YYYY-MM-DD
    end: str  # YYYY-MM-DD
    location: str | None  # AOI name or location label, if one was given
    csv_path: Path  # the search's saved CSV

    # Shown in the summary; subclasses override
    label = "SAR"
    row_noun = "scenes"

    @property
    def bbox(self) -> tuple[float, float, float, float]:
        """The AOI's bounds, (min_lon, min_lat, max_lon, max_lat): what convert crops to."""
        return self.aoi.bounds

    def __len__(self) -> int:
        return self.scenes.height

    def __repr__(self) -> str:
        where = f"{self.location} " if self.location else ""
        bbox = ", ".join(f"{v:g}" for v in self.bbox)
        shape = (
            ""
            if is_box(self.aoi)
            else f"{self.aoi.geom_type}, {shapely.get_num_coordinates(self.aoi)} vertices, bounds "
        )
        return (
            f"{self.label} search: {len(self)} {self.row_noun}, {self.start} to {self.end}\n"
            f"  AOI: {where}({shape}{bbox})\n"
            f"  Saved: {self.csv_path}"
        )


def parse_bbox(bbox: str) -> tuple[float, float, float, float]:
    """'min_lon,min_lat,max_lon,max_lat' as a tuple of floats."""
    min_lon, min_lat, max_lon, max_lat = (float(v) for v in bbox.split(","))
    return min_lon, min_lat, max_lon, max_lat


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
