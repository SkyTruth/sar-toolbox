"""
Reading a Sentinel-1 GRD product's annotation, calibration and noise XMLs (local files), and evaluating their
lookup tables at image rows and columns. One set of XMLs per polarization, named after its measurement file.
"""

import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

import numpy as np


def sidecar_paths(product_dir: Path, measurement_name: str) -> dict[str, Path]:
    """Where a measurement file's XMLs sit in the .SAFE layout (annotation/, annotation/calibration/)."""
    stem = measurement_name.removesuffix(".tiff")
    annotation = product_dir / "annotation"
    return {
        "annotation": annotation / f"{stem}.xml",
        "calibration": annotation / "calibration" / f"calibration-{stem}.xml",
        "noise": annotation / "calibration" / f"noise-{stem}.xml",
    }


def measurement_polarization(measurement_name: str) -> str:
    """Polarization from a measurement file name, e.g. s1d-iw-grd-vh-2026...-002-cog.tiff -> VH."""
    return measurement_name.split("-")[3].upper()


def read_annotation(path: Path) -> dict:
    """What the converter needs from a measurement file's annotation XML: image size, timing and tie points."""
    root = ET.parse(path).getroot()
    header = root.find("adsHeader")
    info = root.find(".//imageAnnotation/imageInformation")
    # Tie points: image line and pixel, where they are on the ground, and the incidence angle there
    tie_points = [
        {
            k: float(p.findtext(k))
            for k in (
                "line",
                "pixel",
                "latitude",
                "longitude",
                "height",
                "incidenceAngle",
            )
        }
        for p in root.findall(".//geolocationGridPoint")
    ]
    return {
        "mission": header.findtext("missionId"),
        "mode": header.findtext("mode"),
        "polarisation": header.findtext("polarisation"),
        "start": header.findtext("startTime"),
        "stop": header.findtext("stopTime"),
        "pass": root.findtext(".//generalAnnotation/productInformation/pass"),
        "lines": int(info.findtext("numberOfLines")),
        "samples": int(info.findtext("numberOfSamples")),
        "range_spacing_m": float(info.findtext("rangePixelSpacing")),
        "azimuth_spacing_m": float(info.findtext("azimuthPixelSpacing")),
        "incidence_deg": float(info.findtext("incidenceAngleMidSwath")),
        "tie_points": tie_points,
    }


def read_ipf_version(manifest: Path) -> str | None:
    """Version of ESA's processor (IPF) that made the product, from manifest.safe; None if it isn't there."""
    if not manifest.exists():
        return None
    m = re.search(r'<safe:software[^>]*version="([^"]+)"', manifest.read_text())
    return m.group(1) if m else None


@dataclass
class VectorLut:
    """
    A lookup table given as vectors along range at a few image lines (calibration or noise vectors), each with its
    own pixel positions. Evaluated bilinearly, as ESA specifies: along each vector, then between vectors, clamped
    at the table's edges.
    """

    lines: np.ndarray
    pixels: list[np.ndarray]
    values: list[np.ndarray]

    @classmethod
    def from_vectors(cls, vectors: list, value_tag: str) -> "VectorLut":
        if not vectors:
            raise ValueError(f"no vectors with {value_tag}")
        return cls(
            lines=np.array([float(v.findtext("line")) for v in vectors]),
            pixels=[
                np.array(v.findtext("pixel").split(), dtype=float) for v in vectors
            ],
            values=[
                np.array(v.findtext(value_tag).split(), dtype=float) for v in vectors
            ],
        )

    def __call__(self, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
        """Values at every (row, col) of ascending rows x cols (len(rows) x len(cols), float64)."""
        # Only the vectors at or around these rows are needed
        i0 = max(int(np.searchsorted(self.lines, rows[0], side="right")) - 1, 0)
        i1 = min(
            int(np.searchsorted(self.lines, rows[-1], side="left")), len(self.lines) - 1
        )
        lines = self.lines[i0 : i1 + 1]
        along = np.array(
            [np.interp(cols, self.pixels[i], self.values[i]) for i in range(i0, i1 + 1)]
        )
        if len(lines) == 1:
            return np.repeat(along, len(rows), axis=0)
        j = np.clip(np.searchsorted(lines, rows, side="right") - 1, 0, len(lines) - 2)
        t = np.clip((rows - lines[j]) / (lines[j + 1] - lines[j]), 0, 1)[:, None]
        return along[j] * (1 - t) + along[j + 1] * t


def read_calibration(path: Path, lut_name: str) -> VectorLut:
    """One of the calibration XML's lookup tables: sigmaNought, betaNought, gamma or dn."""
    return VectorLut.from_vectors(
        ET.parse(path).getroot().findall(".//calibrationVector"), lut_name
    )


@dataclass
class NoiseLut:
    """
    Thermal noise power (in DN^2) at each pixel: the range noise vectors times, from IPF 2.9 (March 2018) on, the
    azimuth noise vectors. Each azimuth vector covers one block of lines and range samples of one subswath, so
    noise is removed per subswath, including the scalloping in EW and IW cross-pol.
    """

    range: VectorLut
    # (first line, last line, first sample, last sample, lines, values) per azimuth vector
    azimuth: list[tuple[int, int, int, int, np.ndarray, np.ndarray]]

    def __call__(self, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
        noise = self.range(rows, cols)
        for (
            first_line,
            last_line,
            first_sample,
            last_sample,
            lines,
            values,
        ) in self.azimuth:
            r = (rows >= first_line) & (rows <= last_line)
            c = (cols >= first_sample) & (cols <= last_sample)
            if r.any() and c.any():
                noise[np.ix_(r, c)] *= np.interp(rows[r], lines, values)[:, None]
        return noise


def read_noise(path: Path) -> NoiseLut:
    root = ET.parse(path).getroot()
    vectors = root.findall(".//noiseRangeVector")
    if vectors:
        rng = VectorLut.from_vectors(vectors, "noiseRangeLut")
    else:
        # Before IPF 2.9 there were only range vectors, under another name
        rng = VectorLut.from_vectors(root.findall(".//noiseVector"), "noiseLut")
    azimuth = [
        (
            int(v.findtext("firstAzimuthLine")),
            int(v.findtext("lastAzimuthLine")),
            int(v.findtext("firstRangeSample")),
            int(v.findtext("lastRangeSample")),
            np.array(v.findtext("line").split(), dtype=float),
            np.array(v.findtext("noiseAzimuthLut").split(), dtype=float),
        )
        for v in root.findall(".//noiseAzimuthVector")
    ]
    return NoiseLut(rng, azimuth)
