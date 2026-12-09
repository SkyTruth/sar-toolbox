"""
Convert Sentinel-1 GRD measurement files (IW GRDH or EW GRDM) to calibrated, geocoded GeoTIFFs. The mode, and
with it the pixel size and speckle level, comes from the product name (config.settings_from_name).

Per polarization, in radar geometry and in row blocks (so whole scenes never have to fit in memory):
1. Calibration with the product's lookup tables: DN^2 / A_sigma^2 (or A_gamma for gamma0).
2. Optional speckle filter (--lee / --kuan / --refined-lee), on linear values.
3. Thermal noise removal: the calibrated noise, noise / A^2, is subtracted, and values are raised to
   MIN_BACKSCATTER where noise wins: sigma0 = (DN^2 - noise) / A_sigma^2.
   The filter runs before this because speckle is purely multiplicative only with the noise still in, at the
   mode's ENL. After subtracting, dark cross-pol sea reads as an ENL of ~0.5, which the filter would
   take for texture and barely smooth.
   "dn" skips calibration and noise removal, and keeps the product's own DN, which is what Cerulean's model reads.
4. Geocoding onto a north-up grid with a thin-plate spline through the annotation's tie points, using bilinear
   resampling at the product's own pixel size. There is no terrain correction, so positions on high ground are
   off; sea level is exact. The grid is aligned to multiples of the pixel size, so scenes and crops from
   different dates line up.
"""

import argparse
import os
import re
import warnings
from pathlib import Path

import numpy as np
import rasterio
from rasterio.control import GroundControlPoint
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.errors import NotGeoreferencedWarning
from rasterio.transform import Affine, GCPTransformer, from_origin
from rasterio.warp import calculate_default_transform, reproject, transform_bounds
from rasterio.warp import transform as transform_coords
from rasterio.windows import Window

from sar_toolbox.processing.speckle import SpeckleFilter, add_speckle_arguments
from sar_toolbox.providers.cdse import CdseAuth
from sar_toolbox.s1grd.annotation import (
    measurement_polarization,
    read_annotation,
    read_calibration,
    read_ipf_version,
    read_noise,
    sidecar_paths,
)
from sar_toolbox.s1grd.config import (
    MIN_BACKSCATTER,
    QUANTITIES,
    S1_ATTRIBUTION,
    S1_GRD_GEOTIFF_PATH,
    S1_GRD_SAFE_PATH,
    settings_from_name,
)
from sar_toolbox.utils.geometry import epsg_crs, utm_crs
from sar_toolbox.utils.raster import is_url
from sar_toolbox.utils.variables import SPECKLE_WINDOW

# GDAL settings for reading CDSE's Cloud-Optimized GeoTIFFs over HTTP: no directory listings or HEAD requests,
# and merged/multiplexed tile range requests. The login token is added per scene.
REMOTE_GDAL_ENV = {
    "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
    "CPL_VSIL_CURL_USE_HEAD": "NO",
    "GDAL_HTTP_MERGE_CONSECUTIVE_RANGES": "YES",
    "GDAL_HTTP_MULTIPLEX": "YES",
    "GDAL_HTTP_VERSION": "2",
}
# A measurement URL (download.measurement_url): .../Nodes(<product>.SAFE)/Nodes(measurement)/Nodes(<file>)/$value
MEASUREMENT_URL_RE = re.compile(
    r"Nodes\(([^()]+)\.SAFE\)/Nodes\(measurement\)/Nodes\(([^()]+\.tiff)\)"
)
# Rows of radar geometry processed at a time (each block holds several float64 copies of ~25,000 columns)
BLOCK_ROWS = 512
# Radar-geometry pixels added around a crop's footprint, so its edges have neighbours to resample from
CROP_MARGIN = 16
# Threads GDAL warps each output block with
WARP_THREADS = min(os.cpu_count() or 1, 8)
# GDAL's block cache, in bytes (rasterio.Env passes GDAL_CACHEMAX to GDALSetCacheMax64, which takes bytes, not
# MB). Its default, 5% of RAM, adds ~1.5 GB per conversion on a 32 GB machine for no speed-up, and access runs
# several conversions at once
GDAL_CACHE_BYTES = 256 * 2**20


def resolve_source(source) -> tuple[Path | str, str, str]:
    """
    (source, product name, measurement file name) for a measurement URL (read remotely), a local measurement
    .tiff path, or a bare file name looked up in S1_GRD_SAFE_PATH/<product>/measurement/.
    """
    if is_url(source):
        m = MEASUREMENT_URL_RE.search(str(source))
        if m is None:
            raise ValueError(f"{source} is not a CDSE measurement file URL")
        return str(source), m.group(1), m.group(2)
    path = Path(source)
    if not path.exists():
        name = path.name if path.name.endswith(".tiff") else f"{path.name}.tiff"
        matches = list(S1_GRD_SAFE_PATH.glob(f"*/measurement/{name}"))
        if matches:
            path = matches[0]
    if not path.exists():
        raise FileNotFoundError(f"{source} not found; download it first")
    return path, path.parent.parent.name, path.name


def scene_crs(lon: float, lat: float) -> CRS:
    """UTM zone of a point, or polar stereographic (UPS) beyond 84 degrees, where UTM isn't defined."""
    if abs(lat) >= 84:
        return CRS.from_epsg(32661 if lat > 0 else 32761)
    return utm_crs(lon, lat)


def tie_point_gcps(ann: dict, crs: CRS, row_off: int = 0, col_off: int = 0):
    """
    The annotation's tie points as GCPs in crs (metres, so the spline is smooth across the antimeridian, unlike
    longitude), for an image starting at row_off, col_off. Tie points mark pixel centres; GCP rows and columns
    count from the image's top-left corner.
    """
    tie = ann["tie_points"]
    xs, ys = transform_coords(
        "EPSG:4326", crs, [p["longitude"] for p in tie], [p["latitude"] for p in tie]
    )
    return [
        GroundControlPoint(
            row=p["line"] - row_off + 0.5,
            col=p["pixel"] - col_off + 0.5,
            x=x,
            y=y,
            z=p["height"],
        )
        for p, x, y in zip(tie, xs, ys)
    ]


def radar_window(ann: dict, gcps, crs: CRS, bbox: list[float] | None) -> Window:
    """The block of radar geometry covering a lon/lat bbox (plus CROP_MARGIN), or the whole image."""
    full = Window(0, 0, ann["samples"], ann["lines"])
    if bbox is None:
        return full
    # The bbox's outline, densified so its curved sides in radar geometry are covered
    t = np.linspace(0, 1, 21)
    min_lon, min_lat, max_lon, max_lat = bbox
    lons = np.concatenate(
        [
            min_lon + t * (max_lon - min_lon),
            np.full_like(t, max_lon),
            max_lon - t * (max_lon - min_lon),
            np.full_like(t, min_lon),
        ]
    )
    lats = np.concatenate(
        [
            np.full_like(t, min_lat),
            min_lat + t * (max_lat - min_lat),
            np.full_like(t, max_lat),
            max_lat - t * (max_lat - min_lat),
        ]
    )
    xs, ys = transform_coords("EPSG:4326", crs, lons, lats)
    with GCPTransformer(gcps, tps=True) as tf:
        rows, cols = tf.rowcol(xs, ys)
    r0 = max(int(np.min(rows)) - CROP_MARGIN, 0)
    c0 = max(int(np.min(cols)) - CROP_MARGIN, 0)
    r1 = min(int(np.max(rows)) + CROP_MARGIN, ann["lines"])
    c1 = min(int(np.max(cols)) + CROP_MARGIN, ann["samples"])
    if r1 <= r0 or c1 <= c0:
        raise ValueError(f"bbox {bbox} does not overlap the scene")
    return Window(c0, r0, c1 - c0, r1 - r0)


def make_reader(src, paths: dict[str, Path], quantity: str):
    """
    Two functions:
    - read(r0, r1, c0, c1) gives calibrated linear power for image rows r0:r1 and columns c0:c1, with the thermal
      noise still in (float64, NaN for no data). For "dn" it gives DN^2, so DN can be filtered and resampled as
      power.
    - denoise(block, r0, c0) removes the calibrated noise from such a block, in place, and applies the
      MIN_BACKSCATTER floor. It does nothing for "dn".
    """
    lut_name = QUANTITIES[quantity]
    calibration = read_calibration(paths["calibration"], lut_name) if lut_name else None
    noise = read_noise(paths["noise"]) if lut_name else None

    def read(r0, r1, c0, c1):
        dn = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0)).astype("float64")
        power = dn * dn
        if calibration is not None:
            power /= (
                calibration(
                    np.arange(r0, r1, dtype="float64"),
                    np.arange(c0, c1, dtype="float64"),
                )
                ** 2
            )
        power[dn == 0] = np.nan  # DN 0 is no data (outside the swath)
        return power

    def denoise(block, r0, c0):
        if calibration is None:
            return
        rows = np.arange(r0, r0 + block.shape[0], dtype="float64")
        cols = np.arange(c0, c0 + block.shape[1], dtype="float64")
        block -= noise(rows, cols) / calibration(rows, cols) ** 2
        np.maximum(block, MIN_BACKSCATTER, out=block)  # NaN (no data) stays NaN

    return read, denoise


def output_grid(
    ann: dict,
    window: Window,
    work_crs: CRS,
    dst_crs: CRS,
    pixel_size_m: float,
    bbox: list[float] | None,
):
    """
    (transform, width, height) of the output: the window's footprint (clipped to bbox, for a crop) on dst_crs,
    with pixel_size_m pixels aligned to multiples of the pixel size. A geographic dst_crs gets about the same
    resolution, unaligned.
    """
    gcps = tie_point_gcps(ann, work_crs, int(window.row_off), int(window.col_off))
    resolution = {"resolution": pixel_size_m} if dst_crs.is_projected else {}
    transform, width, height = calculate_default_transform(
        work_crs,
        dst_crs,
        int(window.width),
        int(window.height),
        gcps=gcps,
        SRC_METHOD="GCP_TPS",
        **resolution,
    )
    if not dst_crs.is_projected:
        return transform, width, height
    left, top = transform.c, transform.f
    right, bottom = left + width * pixel_size_m, top - height * pixel_size_m
    if bbox is not None:
        b_left, b_bottom, b_right, b_top = transform_bounds(
            "EPSG:4326", dst_crs, *bbox, densify_pts=21
        )
        left, bottom = max(left, b_left), max(bottom, b_bottom)
        right, top = min(right, b_right), min(top, b_top)
    px = pixel_size_m
    left, bottom = np.floor(left / px) * px, np.floor(bottom / px) * px
    right, top = np.ceil(right / px) * px, np.ceil(top / px) * px
    return (
        from_origin(left, top, px, px),
        round((right - left) / px),
        round((top - bottom) / px),
    )


def output_path(
    product_name: str,
    polarization: str,
    quantity: str = "sigma0",
    db: bool = False,
    speckle: SpeckleFilter | None = None,
    dst_crs: str | None = None,
    aoi_name: str | None = None,
    out_dir: Path | str | None = None,
) -> Path:
    """
    GeoTIFF path for one polarization of a product, with a tag for each option so outputs never collide, e.g.
    <product>_VH_sigma0.tif or <product>_VH_gamma0_lee5_dB_<aoi>.tif (the AOI name last, for crops).
    """
    suffix = quantity
    if speckle:
        suffix += f"_{speckle.tag}"
    if db:
        suffix += "_dB"
    # CRS before the AOI name: the viewer notebook finds crops by the name ending in _<aoi>
    if dst_crs:
        suffix += f"_epsg{CRS.from_user_input(dst_crs).to_epsg()}"
    if aoi_name:
        suffix += f"_{aoi_name}"
    return (
        Path(out_dir or S1_GRD_GEOTIFF_PATH)
        / f"{product_name}_{polarization}_{suffix}.tif"
    )


def convert_scene_to_geotiff(
    source: Path | str,
    quantity: str = "sigma0",
    db: bool = False,
    bbox: list[float] | None = None,
    aoi_name: str = "crop",
    out_dir: Path | str | None = None,
    overwrite: bool = False,
    dst_crs: str | None = None,
    speckle: SpeckleFilter | None = None,
    remove_tiff: bool = False,
    auth: CdseAuth | None = None,
) -> Path:
    """
    Convert one polarization of a GRD scene to a geocoded GeoTIFF of sigma0 (default), gamma0 (quantity="gamma0")
    or the product's own DN (quantity="dn", uint16 with 0 as nodata, as Cerulean reads GRD).

    source is a measurement .tiff (a path, or a file name looked up in S1_GRD_SAFE_PATH), whose annotation,
    calibration and noise XMLs sit beside it in the .SAFE layout that download writes; or the measurement file's
    CDSE URL (download.measurement_url), which reads only the part of the file a bbox needs, with the XMLs
    already downloaded (download.download_sidecars) and auth for the login.
    db writes sigma0/gamma0 in dB. bbox ([min_lon, min_lat, max_lon, max_lat]) crops, and aoi_name is added to the
    file name. The output is on the UTM zone of the scene's centre (of the bbox's, for a crop) unless dst_crs
    (e.g. "EPSG:4326") is given. speckle (e.g. SpeckleFilter("lee", 5)) filters with the mode's speckle_enl.
    IW or EW, and with it the pixel size and speckle level, comes from the product name.
    """
    if quantity not in QUANTITIES:
        raise ValueError(
            f"quantity must be one of {list(QUANTITIES)}, not {quantity!r}"
        )
    if db and quantity == "dn":
        raise ValueError("dn is written as DN, not dB")
    source, product_name, measurement_name = resolve_source(source)
    settings = settings_from_name(product_name)
    remote = is_url(source)
    paths = sidecar_paths(S1_GRD_SAFE_PATH / product_name, measurement_name)
    for kind, path in paths.items():
        if not path.exists():
            raise FileNotFoundError(
                f"{kind} file {path} not found; download the scene with s1-grd-download"
            )
    ann = read_annotation(paths["annotation"])
    polarization = measurement_polarization(measurement_name)

    out_path = output_path(
        product_name,
        polarization,
        quantity,
        db,
        speckle,
        dst_crs,
        aoi_name if bbox else None,
        out_dir,
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.exists() and not overwrite:
        print(f"    Skipping {out_path.name} (already exists)")
        return out_path

    # Tie points are fitted in the scene centre's UTM zone; the output goes on the crop's (or scene's) zone
    tie = ann["tie_points"]
    centre_lon, centre_lat = (
        tie[len(tie) // 2]["longitude"],
        tie[len(tie) // 2]["latitude"],
    )
    work_crs = scene_crs(centre_lon, centre_lat)
    if dst_crs:
        out_crs = CRS.from_user_input(dst_crs)
    elif bbox:
        out_crs = scene_crs((bbox[0] + bbox[2]) / 2, (bbox[1] + bbox[3]) / 2)
    else:
        out_crs = work_crs

    # Write to partial files so a failed conversion never looks complete: radar geometry first, then the output
    part = out_path.with_suffix(".tif.part")
    radar = out_path.with_suffix(".radar.tif.part")
    gdal_env = {"GDAL_CACHEMAX": GDAL_CACHE_BYTES}
    if remote:
        auth = auth or CdseAuth()
        gdal_env |= REMOTE_GDAL_ENV | {
            "GDAL_HTTP_HEADERS": f"Authorization: Bearer {auth.token()}"
        }
    try:
        with rasterio.Env(**gdal_env):
            with rasterio.open(f"/vsicurl/{source}" if remote else source) as src:
                window = radar_window(
                    ann, tie_point_gcps(ann, work_crs), work_crs, bbox
                )
                write_radar(
                    src,
                    paths,
                    quantity,
                    ann,
                    window,
                    work_crs,
                    speckle,
                    settings,
                    radar,
                )

            transform, width, height = output_grid(
                ann, window, work_crs, out_crs, settings.pixel_size_m, bbox
            )
            tags = {
                "ATTRIBUTION": f"{S1_ATTRIBUTION} {ann['start'][:4]}",
                "SCENE_ID": product_name,
                "MEASUREMENT": measurement_name,
                "MISSION": ann["mission"],
                "MODE": ann["mode"],
                "POLARIZATION": polarization,
                "PASS": ann["pass"],
                "START_TIME": ann["start"],
                "INCIDENCE_ANGLE_MID_SWATH_DEG": f"{ann['incidence_deg']:.2f}",
                "IPF_VERSION": read_ipf_version(
                    S1_GRD_SAFE_PATH / product_name / "manifest.safe"
                )
                or "unknown",
                "UNITS": units(quantity, db, paths["calibration"]),
                "CALIBRATION": calibration_note(quantity),
                "SPECKLE_FILTER": speckle.describe(settings.speckle_enl)
                if speckle
                else "none",
            }
            write_output(
                radar, part, out_crs, transform, width, height, quantity, db, tags
            )
    except Exception:
        part.unlink(missing_ok=True)
        radar.unlink(missing_ok=True)
        raise
    radar.unlink()
    part.replace(out_path)

    if remove_tiff and not remote:
        Path(source).unlink()
    return out_path


def units(quantity: str, db: bool, calibration_path: Path) -> str:
    if quantity != "dn":
        return f"{quantity} ({'dB' if db else 'linear power'})"
    # The beta0 constant is the same across a GRD image but differs by satellite (e.g. IW: 449.6 on S1C and 507.6
    # on S1D in 2026), so DN from different satellites aren't directly comparable
    beta = np.concatenate(read_calibration(calibration_path, "betaNought").values)
    if np.ptp(beta) <= 1e-6 * beta.max():
        return f"GRD DN (amplitude): beta0 = DN^2 / {beta[0]:.6g}^2"
    return (
        "GRD DN (amplitude): beta0 = DN^2 / A^2, A from the calibration XML's betaNought table "
        f"({beta.min():.6g} to {beta.max():.6g})"
    )


def calibration_note(quantity: str) -> str:
    if quantity == "dn":
        return "none (the product's own DN; thermal noise left in)"
    return (
        f"calibrated with the {QUANTITIES[quantity]} LUT, then thermal noise removed with the noise LUTs (after "
        f"any speckle filter); values below {MIN_BACKSCATTER:g} (where noise exceeds the signal) set to "
        f"{MIN_BACKSCATTER:g}"
    )


def write_radar(
    src, paths, quantity, ann, window: Window, work_crs, speckle, settings, radar: Path
) -> None:
    """
    Calibrated linear values for the window, in radar geometry, with GCPs. They are speckle-filtered (optionally),
    then noise-removed.
    """
    read, denoise = make_reader(src, paths, quantity)
    h, w = int(window.height), int(window.width)
    r_off, c_off = int(window.row_off), int(window.col_off)
    # Located by its GCPs, which are set after opening, so rasterio would warn that it has no geotransform
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", NotGeoreferencedWarning)
        dst = rasterio.open(
            radar,
            "w",
            driver="GTiff",
            height=h,
            width=w,
            count=1,
            dtype="float32",
            nodata=float("nan"),
            tiled="YES",
            blockxsize=512,
            blockysize=512,
            BIGTIFF="yes",
        )
    with dst:
        dst.gcps = (tie_point_gcps(ann, work_crs, r_off, c_off), work_crs)
        for r in range(0, h, BLOCK_ROWS):
            n = min(BLOCK_ROWS, h - r)
            if speckle:
                # Read with a margin (from the whole image) so block and crop edges are filtered as in the scene
                block = speckle.apply_block(
                    read,
                    r_off + r,
                    n,
                    c_off,
                    w,
                    ann["lines"],
                    ann["samples"],
                    settings.speckle_enl,
                )
            else:
                block = read(r_off + r, r_off + r + n, c_off, c_off + w)
            denoise(block, r_off + r, c_off)
            dst.write(block.astype("float32"), 1, window=Window(0, r, w, n))


def write_output(
    radar: Path, part: Path, crs, transform, width, height, quantity, db, tags
) -> None:
    """
    Warp the radar-geometry file onto the output grid, in row blocks, as float32 (or uint16 DN), with overviews.
    Each block is warped on its own (GDAL reads only the radar pixels it needs), so memory stays flat.
    """
    dn = quantity == "dn"
    with (
        rasterio.open(radar) as src,
        rasterio.open(
            part,
            "w",
            driver="GTiff",
            height=height,
            width=width,
            count=1,
            dtype="uint16" if dn else "float32",
            crs=crs,
            transform=transform,
            nodata=0 if dn else float("nan"),
            tiled="YES",
            compress="DEFLATE",
            interleave="BAND",
            predictor=2 if dn else 3,
            BIGTIFF="yes",
            NUM_THREADS="ALL_CPUS",  # compress tiles in parallel: single-threaded, compression takes most of the time
        ) as dst,
    ):
        gcps, gcp_crs = src.gcps
        for r in range(0, height, 2048):
            win = Window(0, r, width, min(2048, height - r))
            block = np.full((int(win.height), width), np.nan, dtype="float32")
            # rasterio's WarpedVRT ignores GCPs, so each block is warped with reproject instead
            reproject(
                rasterio.band(src, 1),
                block,
                gcps=gcps,
                src_crs=gcp_crs,
                src_nodata=np.nan,
                dst_transform=transform * Affine.translation(0, r),
                dst_crs=crs,
                dst_nodata=np.nan,
                resampling=Resampling.bilinear,
                num_threads=WARP_THREADS,
                SRC_METHOD="GCP_TPS",
            )
            if dn:
                # Back from power to DN; 0 is nodata, so real pixels are at least 1
                block = np.where(
                    np.isnan(block), 0, np.clip(np.round(np.sqrt(block)), 1, 65535)
                )
                block = block.astype("uint16")
            elif db:
                with np.errstate(invalid="ignore"):
                    block = 10 * np.log10(block)
            dst.write(block, 1, window=win)
        dst.update_tags(**tags)

    # Overviews so full scenes render quickly when zoomed out (skipped for small crops)
    with (
        rasterio.Env(COMPRESS_OVERVIEW="DEFLATE", GDAL_NUM_THREADS="ALL_CPUS"),
        rasterio.open(part, "r+") as dst,
    ):
        factors = [2**i for i in range(1, 10) if max(dst.shape) / 2**i >= 256]
        if factors:
            dst.build_overviews(
                factors, Resampling.nearest if dn else Resampling.average
            )
            dst.update_tags(
                ns="rio_overview", resampling="nearest" if dn else "average"
            )


def convert_scenes_to_geotiff(sources: list, **kwargs) -> list[Path]:
    """Convert a list of measurement files (see convert_scene_to_geotiff for the options)."""
    tifs: list[Path] = []
    failures: list[tuple[str, str]] = []
    for i, source in enumerate(sources, start=1):
        name = Path(str(source)).name
        print(f"Converting {i}/{len(sources)} {name}")
        try:
            tifs.append(convert_scene_to_geotiff(source, **kwargs))

        # OSError: missing/unreadable tiff or XML, or tif write failure (includes RasterioIOError)
        # ValueError: unreadable lookup table, or bbox outside the scene
        except (OSError, ValueError) as exc:
            print(f"  FAILED: {exc}")
            failures.append((name, str(exc)))

    print(f"\nDone. {len(tifs)} converted, {len(failures)} failed.")
    for name, err in failures:
        print(f"  {name}: {err}")
    return tifs


def add_quantity_arguments(parser: argparse.ArgumentParser) -> None:
    """--gamma0 / --dn (sigma0 by default) and --db."""
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--gamma0",
        dest="quantity",
        action="store_const",
        const="gamma0",
        default="sigma0",
        help="Write gamma0 (sigma0 / cos(incidence angle), on the ellipsoid; no terrain flattening) instead of "
        "sigma0. Adds _gamma0 to the file name in place of _sigma0.",
    )
    group.add_argument(
        "--dn",
        dest="quantity",
        action="store_const",
        const="dn",
        help="Write the product's own DN (uint16, 0 = nodata), uncalibrated and with thermal noise left in: what "
        "Cerulean's model reads from GRD. Adds _dn to the file name.",
    )
    parser.add_argument(
        "--db", action="store_true", help="Write sigma0 or gamma0 in dB (10*log10)."
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert downloaded Sentinel-1 IW GRDH or EW GRDM measurement files to calibrated, geocoded "
        "GeoTIFFs (noise-removed sigma0 by default). The mode comes from each file's name."
    )
    parser.add_argument(
        "--tiff",
        "--infile",
        dest="tiff",
        nargs="+",
        required=True,
        help=f"One or more measurement .tiff files (looked up in {S1_GRD_SAFE_PATH}/*/measurement/).",
    )
    parser.add_argument(
        "--inspect",
        action="store_true",
        help="Print the measurement file's annotation summary instead of converting.",
    )
    add_quantity_arguments(parser)
    parser.add_argument(
        "--bbox",
        nargs=4,
        type=float,
        metavar=("MIN_LON", "MIN_LAT", "MAX_LON", "MAX_LAT"),
        help="Crop to this lon/lat box at conversion time.",
    )
    parser.add_argument(
        "--aoi-name",
        help="Appended to the output name; required with --bbox so different crops don't share a file name.",
    )
    parser.add_argument(
        "--remove-tiff",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Remove each measurement .tiff after a successful conversion (default: False). The small XMLs stay.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Reconvert even if the GeoTIFF already exists (e.g. after changing --bbox).",
    )
    parser.add_argument(
        "--crs",
        type=epsg_crs,
        help="Output CRS as an EPSG code, e.g. EPSG:4326 or EPSG:3857 (default: the UTM zone of the scene's "
        "centre, or of the crop's).",
    )
    parser.add_argument(
        "--out-dir",
        "--outdir",
        "--outpath",
        dest="out_dir",
        default=S1_GRD_GEOTIFF_PATH,
        help=f"Folder to write GeoTIFFs to; created if missing. Defaults to {S1_GRD_GEOTIFF_PATH}.",
    )
    add_speckle_arguments(parser, SPECKLE_WINDOW)
    args = parser.parse_args()

    if args.bbox and not args.aoi_name:
        parser.error("--aoi-name is required with --bbox")
    if args.db and args.quantity == "dn":
        parser.error("--db can't be used with --dn")

    if args.inspect:
        for tiff in args.tiff:
            _, product_name, name = resolve_source(tiff)
            ann = read_annotation(
                sidecar_paths(S1_GRD_SAFE_PATH / product_name, name)["annotation"]
            )
            print({k: v for k, v in ann.items() if k != "tie_points"})
        return
    convert_scenes_to_geotiff(
        args.tiff,
        quantity=args.quantity,
        db=args.db,
        bbox=args.bbox,
        aoi_name=args.aoi_name,
        out_dir=args.out_dir,
        overwrite=args.overwrite,
        dst_crs=args.crs,
        speckle=args.speckle,
        remove_tiff=args.remove_tiff,
    )
