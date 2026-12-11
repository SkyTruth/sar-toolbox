"""
What a search returns: the scenes it found, plus the search that found them. Each sensor's search module
subclasses BaseSearchResult as SearchResult, adding its own search settings (e.g. s1grd.search.SearchResult has
mode).

Results are frozen: their attributes can't be reassigned, so the scenes always match the bbox, dates and settings
recorded with them. A different date range or set of scenes comes from searching again (or, later, from methods
that return a new result with every attribute updated together).
"""

from dataclasses import dataclass
from pathlib import Path

import polars as pl


# eq=False: the generated __eq__ would compare DataFrames with ==, which is element-wise in polars, not a bool.
# repr=False: keep the summary __repr__ below; subclasses need it too, or their generated __repr__ replaces it.
# kw_only=True: subclasses can add fields without defaults after the base's.
@dataclass(frozen=True, eq=False, repr=False, kw_only=True)
class BaseSearchResult:
    # One row per scene (per vignette for S1 WV): the same table saved to csv_path
    scenes: pl.DataFrame
    bbox: tuple[float, float, float, float]  # (min_lon, min_lat, max_lon, max_lat)
    start: str  # YYYY-MM-DD
    end: str  # YYYY-MM-DD
    location: str | None  # AOI name or location label, if one was given
    csv_path: Path  # the search's saved CSV

    # Shown in the summary; subclasses override
    label = "SAR"
    row_noun = "scenes"

    def __len__(self) -> int:
        return self.scenes.height

    def __repr__(self) -> str:
        where = f"{self.location} " if self.location else ""
        bbox = ", ".join(f"{v:g}" for v in self.bbox)
        return (
            f"{self.label} search: {len(self)} {self.row_noun}, {self.start} to {self.end}\n"
            f"  AOI: {where}({bbox})\n"
            f"  Saved: {self.csv_path}"
        )


def parse_bbox(bbox: str) -> tuple[float, float, float, float]:
    """'min_lon,min_lat,max_lon,max_lat' as a tuple of floats."""
    min_lon, min_lat, max_lon, max_lat = (float(v) for v in bbox.split(","))
    return min_lon, min_lat, max_lon, max_lat
