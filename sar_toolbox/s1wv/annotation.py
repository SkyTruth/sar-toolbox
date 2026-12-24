"""Parsing a Sentinel-1 WV vignette's annotation XML (local files only; used by both download and convert)."""

import xml.etree.ElementTree as ET
from pathlib import Path


def read_annotation(path: Path) -> dict:
    """What the converter needs from a vignette's annotation XML: centre, swath, spacing and tie points."""
    root = ET.parse(path).getroot()
    info = root.find(".//imageAnnotation/imageInformation")
    # Tie points: image line and pixel, and where they are on the ground
    tie_points = [
        {
            k: float(p.findtext(k))
            for k in ("line", "pixel", "latitude", "longitude", "height")
        }
        for p in root.findall(".//geolocationGridPoint")
    ]
    # A vignette crossing the antimeridian has longitudes near both +180 and -180: average them with the
    # negative ones shifted by +360 (179.9, 180.1), or the centre lands near 0 deg, halfway round the world
    lons = [p["longitude"] for p in tie_points]
    if lons and max(lons) - min(lons) > 180:
        lons = [x + 360 if x < 0 else x for x in lons]
    return {
        "lon": (sum(lons) / len(lons) + 180) % 360 - 180,
        "lat": sum(p["latitude"] for p in tie_points) / len(tie_points),
        "swath": root.findtext(".//adsHeader/swath"),
        "polarisation": root.findtext(".//adsHeader/polarisation"),
        "start": root.findtext(".//adsHeader/startTime"),
        "range_spacing_m": float(info.findtext("rangePixelSpacing")),
        "azimuth_spacing_m": float(info.findtext("azimuthPixelSpacing")),
        "incidence_deg": float(info.findtext("incidenceAngleMidSwath")),
        "tie_points": tie_points,
    }
