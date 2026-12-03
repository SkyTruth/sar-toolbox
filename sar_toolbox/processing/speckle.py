"""
Speckle filtering for any sensor's SAR imagery: Lee or Kuan.

Functions take a 2D numpy array of linear intensity (power: |SLC|^2, sigma0, gamma0, beta0, or GRD DN^2), not
amplitude or dB, so convert before filtering and take dB afterwards. NaN marks no data: it's left out of every
window's statistics and stays NaN in the output, so scene edges don't bleed into valid pixels.

Large scenes (e.g. a full NISAR frame) are filtered block by block with speckle_filter_block, which reads a margin
of window // 2 pixels around each block so the result matches filtering the whole scene at once.
"""

import argparse
from dataclasses import dataclass

import numpy as np

METHODS = {"lee": "Lee", "kuan": "Kuan"}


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


def check_window(window: int) -> None:
    if window < 3 or window % 2 == 0:
        raise ValueError(f"window must be odd and at least 3, not {window}")


def speckle_filter(intensity, window: int, enl: float, method: str = "lee"):
    """
    Lee or Kuan speckle filter. Both move each pixel from its window mean towards its own value by
    k = (local variance of the true backscatter) / (local variance), so uniform areas (e.g. flat sea) are smoothed
    towards the mean while edges and bright targets, where variance is well above speckle's, are kept more. The
    window mean is preserved, so calibration is unaffected.

    They differ only in how they estimate the backscatter's variance from the observed one, with speckle's squared
    coefficient of variation Cu^2 = 1 / ENL and the window's Ci^2 = variance / mean^2:
    - "lee" (Lee 1980) linearises the multiplicative speckle model: k = 1 - Cu^2 / Ci^2, which approaches 1 at
      strong targets, so they're kept as they are.
    - "kuan" (Kuan et al. 1985) uses the exact model: k = (1 - Cu^2 / Ci^2) / (1 + Cu^2), at most 1 / (1 + Cu^2),
      so even the strongest targets are pulled part way to the window mean (halfway for single-look data).

    window: odd window size in pixels (e.g. 5 for 5x5).
    enl: the image's equivalent number of looks, i.e. how strong its speckle is; lower smooths more. It's ~1 for
    single-look data and below the nominal look count for multilooked data whose pixels are correlated, so it's
    best measured per product, e.g. as mean^2 / variance over uniform areas.
    """
    check_window(window)
    if enl <= 0:
        raise ValueError(f"enl must be positive, not {enl}")
    if method not in METHODS:
        raise ValueError(f"method must be one of {list(METHODS)}, not {method!r}")
    cu2 = 1 / enl
    intensity = np.asarray(intensity, dtype="float64")
    mean = box_mean(intensity, window)
    var = np.maximum(box_mean(intensity**2, window) - mean**2, 0)
    var_x = np.maximum(var - mean**2 * cu2, 0)
    if method == "kuan":
        var_x /= 1 + cu2
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.clip(np.where(var > 0, var_x / var, 0), 0, 1)
    return mean + k * (intensity - mean)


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
    """A speckle filter choice, as set by --lee or --kuan: method ("lee" or "kuan") and odd window size."""

    method: str
    window: int

    def __post_init__(self):
        if self.method not in METHODS:
            raise ValueError(
                f"method must be one of {list(METHODS)}, not {self.method!r}"
            )
        check_window(self.window)

    @property
    def tag(self) -> str:
        """File name tag, e.g. lee5 or kuan7."""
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
    """Stores --lee/--kuan [WINDOW] as a SpeckleFilter in args.speckle."""

    def __init__(self, option_strings, dest, method, **kwargs):
        super().__init__(option_strings, dest, **kwargs)
        self.method = method

    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, SpeckleFilter(self.method, values))


def add_speckle_arguments(parser: argparse.ArgumentParser, default_window: int) -> None:
    """--lee [WINDOW] or --kuan [WINDOW] (args.speckle: a SpeckleFilter, or None), shared by every sensor's scripts."""
    group = parser.add_mutually_exclusive_group()
    for method, name in METHODS.items():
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
