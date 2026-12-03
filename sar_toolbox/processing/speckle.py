"""
Speckle filtering for any sensor's SAR imagery: Lee, Kuan or refined Lee.

Functions take a 2D numpy array of linear intensity (power: |SLC|^2, sigma0, gamma0, beta0, or GRD DN^2), not
amplitude or dB, so convert before filtering and take dB afterwards. NaN marks no data: it's left out of every
window's statistics and stays NaN in the output, so scene edges don't bleed into valid pixels.

Large scenes (e.g. a full NISAR frame) are filtered block by block with speckle_filter_block, which reads a margin
of window // 2 pixels around each block so the result matches filtering the whole scene at once.

estimate_enl measures an image's equivalent number of looks, the speckle level every filter here needs.
"""

import argparse
import math
from dataclasses import dataclass
from statistics import NormalDist

import numpy as np

METHODS = {"lee": "Lee", "kuan": "Kuan", "refined-lee": "Refined Lee"}

# Refined Lee (Lee 1981) filters each pixel with the half of a 7x7 window on its own side of the strongest edge
# through it, found from the means of nine 3x3 sub-windows
REFINED_WINDOW = 7
# The 8 sides a 7x7 window can be split toward, as (row, col) steps, in opposite pairs: N/S, W/E, NW/SE, NE/SW
SIDES = [(-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (1, 1), (-1, 1), (1, -1)]
_DY, _DX = np.mgrid[-3:4, -3:4]
# Per side, the half of the 7x7 window toward it, centre line included (28 pixels)
HALF_WINDOWS = np.stack([sy * _DY + sx * _DX >= 0 for sy, sx in SIDES])
# Pixels per row chunk of the refined filter, which holds ~15 float64 copies of its input
REFINED_CHUNK_PIXELS = 2_000_000

# estimate_enl: tile width in pixels, and the percentile of the tiles' variance / mean^2 taken as speckle alone
ENL_TILE = 16
ENL_PERCENTILE = 10


def box_mean(a, size: int):
    """
    Mean over a size x size window centred on each pixel, via summed-area tables. NaNs are left out (a window
    of only NaNs gives NaN); edges are reflected.
    """
    r = size // 2
    valid = np.isfinite(a)
    values = np.pad(np.where(valid, a, 0).astype("float64"), r, mode="reflect")
    counts = np.pad(valid.astype("float64"), r, mode="reflect")

    def window_sums(x):
        c = np.pad(x.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
        return c[size:, size:] - c[:-size, size:] - c[size:, :-size] + c[:-size, :-size]

    n = window_sums(counts)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(n > 0, window_sums(values) / n, np.nan)


def check_window(window: int, method: str = "lee") -> None:
    if window < 3 or window % 2 == 0:
        raise ValueError(f"window must be odd and at least 3, not {window}")
    if method == "refined-lee" and window != REFINED_WINDOW:
        raise ValueError(
            f"refined Lee's window is {REFINED_WINDOW}x{REFINED_WINDOW}, not {window}x{window}"
        )


def _box_sum(a, half: int):
    """Sum of `a` over the (2*half+1)^2 window around each pixel; outside the array counts as 0."""
    h, w = a.shape
    p = np.pad(a, half)
    rows = sum(p[i : i + h] for i in range(2 * half + 1))
    return sum(rows[:, j : j + w] for j in range(2 * half + 1))


def _shifted(padded, dy: int, dx: int, pad: int):
    """View of an array padded by `pad` on every side, moved so each pixel sees its neighbour at (dy, dx)."""
    h, w = padded.shape[0] - 2 * pad, padded.shape[1] - 2 * pad
    return padded[pad + dy : pad + dy + h, pad + dx : pad + dx + w]


def _refined_stats(intensity):
    """refined_stats on one chunk of rows."""
    valid = np.isfinite(intensity)
    x = np.where(valid, intensity, 0)
    h, w = x.shape

    n3 = _box_sum(valid.astype("float64"), 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean3 = _box_sum(x, 1) / n3
    sub_mean = np.pad(mean3, 2, constant_values=np.nan)

    # Of the four orientations, the one whose opposite sub-windows differ most; then the side whose sub-window is
    # closer to the centre one, which is the side of the edge the pixel is on
    direction = np.zeros((h, w), "uint8")
    steepest = np.full((h, w), -1.0)
    for k in range(4):
        a, b = (
            _shifted(sub_mean, 2 * sy, 2 * sx, 2) for sy, sx in SIDES[2 * k : 2 * k + 2]
        )
        gradient = np.abs(a - b)
        toward_b = np.abs(b - mean3) < np.abs(a - mean3)
        # False where a sub-window is missing (array edge, no data)
        better = gradient > steepest
        direction[better] = (2 * k + toward_b)[better]
        steepest[better] = gradient[better]

    # Sums over each pixel's own half window, one neighbour offset at a time
    xp, vp = np.pad(x, 3), np.pad(valid, 3)
    n, s, s2 = (np.zeros((h, w)) for _ in range(3))
    for oy in range(REFINED_WINDOW):
        for ox in range(REFINED_WINDOW):
            use = HALF_WINDOWS[:, oy, ox][direction] & vp[oy : oy + h, ox : ox + w]
            xs = np.where(use, xp[oy : oy + h, ox : ox + w], 0)
            n += use
            s += xs
            s2 += xs * xs
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = s / n
        var = np.maximum(s2 / n - mean**2, 0)
    return mean, var


def refined_stats(intensity):
    """
    Mean and variance of each pixel's refined window (Lee 1981, after the Earth Engine version by Guido Lemoine): the
    half of the 7x7 window around it that lies on its own side of the strongest edge through it, 28 pixels with the
    centre line. The edge is the one of four orientations (N-S, W-E and the two diagonals) whose opposite 3x3
    sub-windows, two pixels either side of the centre, differ most; the side is the one whose sub-window mean is closer
    to the centre 3x3's. Statistics on either side of a coastline or slick edge are then never mixed.

    NaN (and outside the array) is left out. Works in row chunks of REFINED_CHUNK_PIXELS, each read with 3 rows of
    overlap, so the result matches doing the whole array at once while memory stays bounded.
    """
    intensity = np.asarray(intensity, dtype="float64")
    h, w = intensity.shape
    mean, var = np.empty((h, w)), np.empty((h, w))
    m = REFINED_WINDOW // 2
    step = max(16, REFINED_CHUNK_PIXELS // max(w, 1))
    for r0 in range(0, h, step):
        r1 = min(r0 + step, h)
        top, bottom = max(r0 - m, 0), min(r1 + m, h)
        chunk_mean, chunk_var = _refined_stats(intensity[top:bottom])
        mean[r0:r1] = chunk_mean[r0 - top : r1 - top]
        var[r0:r1] = chunk_var[r0 - top : r1 - top]
    return mean, var


def speckle_filter(intensity, window: int, enl: float, method: str = "lee"):
    """
    Lee, Kuan or refined Lee speckle filter. All move each pixel from its window mean towards its own value by
    k = (local variance of the true backscatter) / (local variance), so uniform areas (e.g. flat sea) are smoothed
    towards the mean while edges and bright targets, where variance is well above speckle's, are kept more. The
    window mean is preserved, so calibration is unaffected.

    They differ only in how they estimate the backscatter's variance from the observed one, with speckle's squared
    coefficient of variation Cu^2 = 1 / ENL and the window's Ci^2 = variance / mean^2:
    - "lee" (Lee 1980) linearises the multiplicative speckle model: k = 1 - Cu^2 / Ci^2, which approaches 1 at
      strong targets, so they're kept as they are.
    - "kuan" (Kuan et al. 1985) uses the exact model: k = (1 - Cu^2 / Ci^2) / (1 + Cu^2), at most 1 / (1 + Cu^2),
      so even the strongest targets are pulled part way to the window mean (halfway for single-look data).
    - "refined-lee" (Lee 1981) is "lee" with each pixel's statistics taken from its refined window instead of a square
      one (see refined_stats); window must be 7. It smooths uniform areas about as much as a 5x5 "lee" while keeping
      coastlines and slick edges sharp, and keeps strong targets as "lee" does. (SNAP, PolSARpro and Earth Engine's
      Refined Lee use Kuan's k instead, which dims point targets by up to 3 dB on single-look data.)

    window: odd window size in pixels (e.g. 5 for 5x5).
    enl: the image's equivalent number of looks, i.e. how strong its speckle is; lower smooths more. It's ~1 for
    single-look data and below the nominal look count for multilooked data whose pixels are correlated, so it's
    best measured per product, e.g. with estimate_enl.
    """
    check_window(window, method)
    if enl <= 0:
        raise ValueError(f"enl must be positive, not {enl}")
    if method not in METHODS:
        raise ValueError(f"method must be one of {list(METHODS)}, not {method!r}")
    cu2 = 1 / enl
    intensity = np.asarray(intensity, dtype="float64")
    if method == "refined-lee":
        mean, var = refined_stats(intensity)
    else:
        mean = box_mean(intensity, window)
        var = np.maximum(box_mean(intensity**2, window) - mean**2, 0)
    var_x = np.maximum(var - mean**2 * cu2, 0)
    if method == "kuan":
        var_x /= 1 + cu2
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.clip(np.where(var > 0, var_x / var, 0), 0, 1)
    return mean + k * (intensity - mean)


def estimate_enl(
    intensity, tile: int = ENL_TILE, percentile: float = ENL_PERCENTILE
) -> float:
    """
    Equivalent number of looks (ENL) of an image of linear intensity: mean^2 / variance where the ground is uniform,
    i.e. 1 / (speckle's squared coefficient of variation). Measured on tile x tile tiles with no missing data.
    Texture, edges and targets only ever add variance, so the speckle level is read from the most uniform tiles (the
    `percentile`-th percentile of variance / mean^2) rather than the typical one.

    Picking the most uniform tiles also picks those where sampling noise happened to lower the variance, which alone
    would overstate the ENL by ~15% with 16-pixel tiles. That is corrected for, so the estimate is unbiased on pure
    speckle. It still needs some of the image to be uniform (open sea is ideal): on all-textured ground it reads low.
    """
    a = np.asarray(intensity, dtype="float64")
    h, w = a.shape[0] // tile * tile, a.shape[1] // tile * tile
    tiles = (
        a[:h, :w]
        .reshape(h // tile, tile, w // tile, tile)
        .swapaxes(1, 2)
        .reshape(-1, tile * tile)
    )
    tiles = tiles[np.isfinite(tiles).all(axis=1)]
    mean = tiles.mean(axis=1)
    cv2 = tiles[mean > 0].var(axis=1, ddof=1) / mean[mean > 0] ** 2
    cv2 = cv2[cv2 > 0]
    if cv2.size < 100:
        raise ValueError(
            f"too little valid data to estimate the ENL: {cv2.size} whole {tile}x{tile} tiles, at least 100 needed"
        )
    raw = 1 / np.percentile(cv2, percentile)
    # For speckle with L looks, a tile's variance / mean^2 scatters around 1 / L with relative standard deviation
    # sqrt(2 / (n - 1) + 2 / (L n)) (n pixels per tile), so its p-th percentile sits z_p of those away from 1 / L.
    # The spread depends a little on L itself, so solve by iterating from the raw estimate.
    n = tile * tile
    z = NormalDist().inv_cdf(percentile / 100)
    enl = raw
    for _ in range(5):
        enl = raw * (1 + z * math.sqrt(2 / (n - 1) + 2 / (enl * n)))
    return float(enl)


def speckle_filter_block(
    read,
    row0: int,
    nrows: int,
    col0: int,
    ncols: int,
    height: int,
    width: int,
    window: int,
    enl: float,
    method: str = "lee",
):
    """
    Speckle-filter rows row0:row0+nrows and columns col0:col0+ncols of an image too large to filter at once.
    read(r0, r1, c0, c1) must return linear intensity for rows r0:r1 and columns c0:c1 (NaN for no data);
    it's called once, for the block plus a margin of window // 2 pixels on every side (clipped to the
    height x width image), so pixels at the block's edges see the same neighbours as when filtering the whole
    image. Returns the filtered block (nrows x ncols, float64).
    """
    m = window // 2
    r0, r1 = max(row0 - m, 0), min(row0 + nrows + m, height)
    c0, c1 = max(col0 - m, 0), min(col0 + ncols + m, width)
    filtered = speckle_filter(read(r0, r1, c0, c1), window, enl, method)
    return filtered[row0 - r0 : row0 - r0 + nrows, col0 - c0 : col0 - c0 + ncols]


@dataclass(frozen=True)
class SpeckleFilter:
    """
    A speckle filter choice, as set by --lee, --kuan or --refined-lee: method (a key of METHODS) and odd window size
    (7 for refined-lee).
    """

    method: str
    window: int

    def __post_init__(self):
        if self.method not in METHODS:
            raise ValueError(
                f"method must be one of {list(METHODS)}, not {self.method!r}"
            )
        check_window(self.window, self.method)

    @property
    def tag(self) -> str:
        """File name tag, e.g. lee5, kuan7 or refined-lee7."""
        return f"{self.method}{self.window}"

    def describe(self, enl: float) -> str:
        """SPECKLE_FILTER GeoTIFF tag value, e.g. "Lee 5x5, ENL 9"."""
        return (
            f"{METHODS[self.method]} {self.window}x{self.window}, ENL {round(enl, 1):g}"
        )

    def apply(self, intensity, enl: float):
        return speckle_filter(intensity, self.window, enl, self.method)

    def apply_block(self, read, row0, nrows, col0, ncols, height, width, enl: float):
        return speckle_filter_block(
            read, row0, nrows, col0, ncols, height, width, self.window, enl, self.method
        )


def odd_window(value: str) -> int:
    """argparse type for --lee/--kuan: an odd window size of at least 3."""
    n = int(value)
    if n < 3 or n % 2 == 0:
        raise argparse.ArgumentTypeError(f"must be odd and at least 3, not {n}")
    return n


class _SpeckleAction(argparse.Action):
    """Stores --lee/--kuan [WINDOW] or --refined-lee as a SpeckleFilter in args.speckle."""

    def __init__(self, option_strings, dest, method, **kwargs):
        super().__init__(option_strings, dest, **kwargs)
        self.method = method

    def __call__(self, parser, namespace, values, option_string=None):
        # --refined-lee takes no window (it's always 7x7), so values is then []
        window = REFINED_WINDOW if self.method == "refined-lee" else values
        setattr(namespace, self.dest, SpeckleFilter(self.method, window))


def add_speckle_arguments(parser: argparse.ArgumentParser, default_window: int) -> None:
    """
    --lee [WINDOW], --kuan [WINDOW] or --refined-lee (args.speckle: a SpeckleFilter, or None), shared by every
    sensor's scripts.
    """
    group = parser.add_mutually_exclusive_group()
    for method, name in METHODS.items():
        if method == "refined-lee":
            group.add_argument(
                "--refined-lee",
                dest="speckle",
                action=_SpeckleAction,
                method=method,
                nargs=0,
                help=f"Apply a refined Lee speckle filter: Lee on the half of a {REFINED_WINDOW}x{REFINED_WINDOW} "
                "window on each pixel's side of the nearest edge, so coastlines and slick edges stay sharp "
                f"(~5x slower than --lee). Adds _refined-lee{REFINED_WINDOW} to the file name.",
            )
            continue
        group.add_argument(
            f"--{method}",
            dest="speckle",
            action=_SpeckleAction,
            method=method,
            nargs="?",
            const=default_window,
            type=odd_window,
            metavar="WINDOW",
            help=f"Apply a {name} speckle filter; optional odd window size (default {default_window}, i.e. "
            f"{default_window}x{default_window}). Adds _{method}<WINDOW> to the file name.",
        )
