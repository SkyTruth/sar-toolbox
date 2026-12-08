"""
The Constant False Alarm Rate (CFAR) detection of vessels and offshore infrastructure, after Global Fishing Watch's
Sentinel-1 detector (Paolo et al. 2024, "Satellite mapping reveals extensive industrial activity at sea", Nature 625:
85-91; code at https://github.com/GlobalFishingWatch/paper-industrial-activity/tree/main/detector). GFW's runs on Earth
Engine over Sentinel-1 GRD; this is a numpy port that runs on any converted GeoTIFF (NISAR, PALSAR-2, Sentinel-1 WV).

    sar-cfar --scene SCENE [SCENE ...]

GFW computes at 20 m (resolution), so finer GeoTIFFs are averaged to about that first (2x2 for 10 m NISAR frequency A).
GFW's fixed-infrastructure runs use threshold 21, window_inner 140 m, window_outer 200 m and dilation 45 m, on a median
of many scenes.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from rasterio import Affine
from rasterio.features import rasterize
from rasterio.warp import transform as warp_transform
from rasterio.windows import Window

# GFW's vessel settings (detect_vessels.py): standard deviations above the ring mean, the ring's inner and outer
# half-widths (GFW's window_inner / window_outer, the radius of Earth Engine's square kernel), and the dilation
# half-width that merges nearby candidates, all in meters; and the pixel size GFW computes at
GFW_THRESHOLD = 22.0
GFW_WINDOW_INNER_M = 200.0
GFW_WINDOW_OUTER_M = 600.0
GFW_DILATION_M = 60.0
GFW_RESOLUTION_M = 20.0
# GFW shrinks each scene's footprint by 500 m (foot_buffer) and keeps 1 km from shore (shore_buffer)
GFW_EDGE_BUFFER_M = 500.0
GFW_LAND_BUFFER_M = 1000.0

# Pixels with less than this share of their ring valid (scene edge, land) aren't tested
MIN_RING_FRACTION = 0.5
# Processing-grid pixels per row block, which bounds memory on full scenes (a few float64 copies of each block)
CFAR_BLOCK_PIXELS = 8_000_000
# More candidate pixels than this means land or other bright clutter in the scene; it fails with an error instead
CFAR_MAX_CANDIDATES = 1_000_000
# Candidates per batch when building the dilated patches (each candidate covers (2 * dilation + 1)^2 pixels)
CENTROID_BATCH = 100_000


def box_sums(a, halves):
    """
    Sums of `a` over the (2*h+1)^2 box around each pixel, for each half-width h in `halves`, from one summed-area
    table, so the cost doesn't grow with the box. Outside the array counts as 0.
    """
    pad = max(halves)
    h, w = a.shape
    ii = np.zeros((h + 2 * pad + 1, w + 2 * pad + 1))
    ii[pad + 1 : pad + 1 + h, pad + 1 : pad + 1 + w] = a
    np.cumsum(ii, axis=0, out=ii)
    np.cumsum(ii, axis=1, out=ii)
    sums = []
    for half in halves:
        n, trim = 2 * half + 1, pad - half
        v = ii[trim : ii.shape[0] - trim, trim : ii.shape[1] - trim]
        sums.append(v[n:, n:] - v[:-n, n:] - v[n:, :-n] + v[:-n, :-n])
    return sums


def ring_sum(a, inner: int, outer: int):
    """Sum of `a` over each pixel's ring: the (2*outer+1)^2 box around it minus the (2*inner+1)^2 box."""
    outer_sum, inner_sum = box_sums(a, (outer, inner))
    return outer_sum - inner_sum


def cfar_candidates(
    intensity,
    inner: int,
    outer: int,
    threshold: float,
    testable=None,
    min_ring_fraction: float = MIN_RING_FRACTION,
    min_intensity: float | None = None,
):
    """
    Steps 1-2 on a 2-D array of linear intensity (NaN = no data): the pixels at or above their ring's mean plus
    `threshold` standard deviations. inner and outer are the ring's half-widths in pixels. No-data pixels count in
    no ring, and pixels whose ring is less than min_ring_fraction valid aren't tested; nor are pixels where the
    optional boolean `testable` is False. With min_intensity, pixels dimmer than it aren't candidates either; they
    still count in their neighbours' rings.

    Returns the candidate mask and each pixel's ring mean and standard deviation.
    """
    if not 0 < inner < outer:
        raise ValueError(
            f"the ring needs 0 < inner < outer pixels, not {inner} and {outer}"
        )
    valid = np.isfinite(intensity)
    x = np.where(valid, intensity, 0.0)
    n = ring_sum(valid.astype("float64"), inner, outer)
    ring_pixels = (2 * outer + 1) ** 2 - (2 * inner + 1) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = ring_sum(x, inner, outer) / n
        std = np.sqrt(np.maximum(ring_sum(x * x, inner, outer) / n - mean**2, 0))
        hits = (
            valid
            & (n >= min_ring_fraction * ring_pixels)
            & (std > 0)
            & (x >= mean + threshold * std)
        )
    if testable is not None:
        hits &= testable
    if min_intensity is not None:
        hits &= x >= min_intensity
    return hits, mean, std


def link_labels(rows, cols, reach: int):
    """
    Cluster numbers (from 0) for pixels given by row and column, linking any two no more than `reach` pixels apart
    in both rows and columns. With reach 1 that is 8-connectivity; with reach 2 * d + 1 it is 8-connectivity of the
    pixels after dilating them by a (2*d+1)^2 square, without building the dilated raster.
    """
    n = rows.size
    if n == 0:
        return np.zeros(0, "int64")
    rows, cols = rows.astype("int64"), cols.astype("int64")
    # Linear index, with room for `reach` columns past the last one so offsets never wrap into the next row
    stride = int(cols.max()) + reach + 1
    key = rows * stride + cols
    order = np.argsort(key)
    sorted_key = key[order]

    # Each linked pair, found from its first pixel in scan order
    first, second = [], []
    for dy in range(reach + 1):
        for dx in range(-reach, reach + 1):
            if dy == 0 and dx <= 0:
                continue
            target = key + dy * stride + dx
            pos = np.minimum(np.searchsorted(sorted_key, target), n - 1)
            found = sorted_key[pos] == target
            first.append(np.nonzero(found)[0])
            second.append(order[pos[found]])
    i, j = np.concatenate(first), np.concatenate(second)

    # Union-find in bulk: hook the larger root of every pair still split onto the smaller, then point every pixel
    # at its root, until no pair is split
    parent = np.arange(n)
    while i.size:
        pi, pj = parent[i], parent[j]
        split = pi != pj
        if not split.any():
            break
        i, j, pi, pj = i[split], j[split], pi[split], pj[split]
        low = np.minimum(pi, pj)
        np.minimum.at(parent, pi, low)
        np.minimum.at(parent, pj, low)
        while True:
            grand = parent[parent]
            if np.array_equal(grand, parent):
                break
            parent = grand
    return np.unique(parent, return_inverse=True)[1]


def dilated_centroids(rows, cols, labels, dilation: int):
    """
    Where GFW places each cluster: the centroid of its dilated patch, the union of the (2*dilation+1)^2 squares
    around its pixels, as (row, col) in pixel coordinates (0.5 = centre of the first pixel). Patches of different
    clusters never touch (their pixels would have been linked), so each is built on its own, in batches.
    """
    n_clusters = int(labels.max()) + 1 if labels.size else 0
    count, row_sum, col_sum = (np.zeros(n_clusters) for _ in range(3))
    order = np.argsort(labels, kind="stable")
    rows, cols, labels = rows[order], cols[order], labels[order]
    offsets = np.arange(-dilation, dilation + 1)
    dy, dx = (d.ravel() for d in np.meshgrid(offsets, offsets, indexing="ij"))
    stride = int(cols.max()) + 2 * dilation + 2 if labels.size else 1
    i0 = 0
    while i0 < labels.size:
        # Whole clusters only, so a pixel shared by two of a cluster's squares is never counted twice
        i1 = min(i0 + CENTROID_BATCH, labels.size)
        i1 = int(np.searchsorted(labels, labels[i1 - 1], side="right"))
        r = (rows[i0:i1, None] + dy).ravel()
        c = (cols[i0:i1, None] + dx).ravel()
        lab = np.repeat(labels[i0:i1], dy.size)
        _, keep = np.unique((r + dilation) * stride + c + dilation, return_index=True)
        r, c, lab = r[keep], c[keep], lab[keep]
        count += np.bincount(lab, minlength=n_clusters)
        row_sum += np.bincount(lab, weights=r, minlength=n_clusters)
        col_sum += np.bincount(lab, weights=c, minlength=n_clusters)
        i0 = i1
    return row_sum / count + 0.5, col_sum / count + 0.5


def group_candidates(
    rows, cols, value, mean, std, dilation: int, sieve: bool = False
) -> dict:
    """
    Steps 3-4: GFW's detections from candidate pixels (row, col, intensity, ring mean and std), as a dict of arrays
    with one entry per detection: the dilated patch's centroid (row, col), its number of candidate pixels, its
    brightest pixel's intensity, ring mean and ring std, and its score: the highest of its pixels' scores (standard
    deviations above each pixel's own ring mean). A dimmer pixel can stand out more against its ring than the
    brightest, so score can exceed (peak - mean) / std; keeping score >= k keeps the detections with a candidate
    at threshold k.
    """
    if sieve and rows.size:
        touching = link_labels(rows, cols, 1)
        keep = np.bincount(touching)[touching] >= 2
        rows, cols, value, mean, std = (a[keep] for a in (rows, cols, value, mean, std))
    labels = link_labels(rows, cols, 2 * dilation + 1)
    if not labels.size:
        empty = np.zeros(0)
        return dict.fromkeys(
            ["row", "col", "n_pixels", "peak", "mean", "std", "score"], empty
        )
    row_c, col_c = dilated_centroids(rows, cols, labels, dilation)
    count = np.bincount(labels)
    # Brightest pixel of each cluster: the last of its cluster when sorted by cluster, then intensity
    peak = np.lexsort((value, labels))[np.cumsum(count) - 1]
    with np.errstate(divide="ignore", invalid="ignore"):
        pixel_score = (value - mean) / std
    score = np.full(count.size, -np.inf)
    np.fmax.at(score, labels, pixel_score)  # fmax skips NaN from 0/0
    return {
        "row": row_c,
        "col": col_c,
        "n_pixels": count,
        "peak": value[peak],
        "mean": mean[peak],
        "std": std[peak],
        "score": score,
    }


def window_pixels(
    pixel_m: float,
    window_inner_m: float,
    window_outer_m: float,
    dilation_m: float,
    edge_buffer_m: float,
) -> dict:
    """The settings in meters as whole pixels at pixel_m: ring half-widths, dilation and edge buffer."""
    inner = max(1, round(window_inner_m / pixel_m))
    return {
        "inner": inner,
        "outer": max(inner + 1, round(window_outer_m / pixel_m)),
        "dilation": max(0, round(dilation_m / pixel_m)),
        "edge": max(0, math.ceil(edge_buffer_m / pixel_m)),
    }


def near_no_data(valid, edge: int):
    """Pixels within `edge` pixels (a square) of a no-data pixel. Outside the array doesn't count as no data."""
    if edge == 0:
        return np.zeros(valid.shape, bool)
    (count,) = box_sums((~valid).astype("float64"), (edge,))
    return count > 0.5


def db_to_intensity(min_db: float | None) -> float | None:
    """A minimum brightness in dB as linear intensity, the scale the test runs on (None: no minimum)."""
    return None if min_db is None else 10 ** (min_db / 10)


def detect_array(
    intensity,
    pixel_m: float,
    threshold: float = GFW_THRESHOLD,
    window_inner_m: float = GFW_WINDOW_INNER_M,
    window_outer_m: float = GFW_WINDOW_OUTER_M,
    dilation_m: float = GFW_DILATION_M,
    sieve: bool = False,
    edge_buffer_m: float = GFW_EDGE_BUFFER_M,
    min_db: float | None = None,
) -> dict:
    """
    GFW's CFAR on an in-memory 2-D array of linear intensity (NaN = no data) with square pixels pixel_m meters wide.
    Pixels within edge_buffer_m of no data aren't tested. With min_db, only pixels at least that bright (in dB of the
    array's own units, e.g. sigma0) can be candidates. Returns group_candidates' dict of per-detection arrays, in the
    array's pixel coordinates. For GeoTIFFs, detect_geotiff also averages to GFW's 20 m, masks land and works block
    by block.
    """
    intensity = np.asarray(intensity, dtype="float64")
    px = window_pixels(
        pixel_m, window_inner_m, window_outer_m, dilation_m, edge_buffer_m
    )
    valid = np.isfinite(intensity) & (intensity > 0)
    intensity = np.where(valid, intensity, np.nan)
    hits, mean, std = cfar_candidates(
        intensity,
        px["inner"],
        px["outer"],
        threshold,
        testable=~near_no_data(valid, px["edge"]),
        min_intensity=db_to_intensity(min_db),
    )
    rr, cc = np.nonzero(hits)
    return group_candidates(
        rr, cc, intensity[rr, cc], mean[rr, cc], std[rr, cc], px["dilation"], sieve
    )


def value_kind(src, stem: str) -> str:
    """How a converted GeoTIFF stores backscatter: "db", "amplitude" (Sentinel-1 DN: WV, or IW/EW --dn) or "intensity"."""
    units = src.tags().get("UNITS", "")
    if "(dB)" in units or "_dB" in stem:
        return "db"
    if "amplitude" in units:
        return "amplitude"
    return "intensity"


def read_grid_rows(src, top: int, bottom: int, factor: int, kind: str):
    """
    Rows top:bottom of the processing grid, whose pixels are factor x factor blocks of the GeoTIFF's, as linear
    intensity with NaN for no data (masked, NaN, zero or negative). A block is the mean of its valid pixels, or no
    data if fewer than half are valid.
    """
    r0, r1 = top * factor, min(bottom * factor, src.height)
    block = src.read(1, window=Window(0, r0, src.width, r1 - r0), masked=True)
    block = block.astype("float64").filled(np.nan)
    if kind == "db":
        block = 10 ** (block / 10)
    elif kind == "amplitude":
        block = block**2
    block[~(block > 0)] = np.nan
    if factor == 1:
        return block
    h, w = math.ceil(block.shape[0] / factor), math.ceil(src.width / factor)
    block = np.pad(
        block,
        ((0, h * factor - block.shape[0]), (0, w * factor - block.shape[1])),
        constant_values=np.nan,
    )
    blocks = block.reshape(h, factor, w, factor)
    valid = np.isfinite(blocks)
    n = valid.sum(axis=(1, 3))
    total = np.where(valid, blocks, 0).sum(axis=(1, 3))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(2 * n >= factor**2, total / n, np.nan)


def load_land(path: Path, crs, bounds, buffer_m: float):
    """
    Land polygons from a local vector file (anything geopandas reads: .shp, .gpkg, .geojson, ...) as a GeoSeries in
    the scene's CRS, limited to the scene's bounds and grown by buffer_m. None if no land is in the scene.
    """
    # geopandas is slow to import, so only load it when a land mask is used
    import geopandas as gpd
    from shapely.geometry import box

    # Padded so polygons just outside the scene still reach in once buffered
    area = gpd.GeoSeries([box(*bounds).buffer(buffer_m + 1000)], crs=crs)
    land = gpd.read_file(path, bbox=area)
    if land.empty:
        return None
    # Clip before reprojecting: a continent-sized polygon doesn't survive being put into one UTM zone
    land = land.clip(tuple(area.to_crs(land.crs).total_bounds)).geometry.to_crs(crs)
    if buffer_m:
        land = land.buffer(buffer_m)
    land = land[~land.is_empty]
    return None if land.empty else land


def to_db(value: float) -> float | None:
    """Intensity in dB for the GeoJSON properties; None where it's undefined, since JSON has no NaN."""
    return round(10 * math.log10(value), 2) if value > 0 else None


def find_geotiff(scene: Path | str) -> Path:
    """A GeoTIFF as given, or a bare file name looked up in each sensor's GeoTIFF folder."""
    path = Path(scene).expanduser()
    if path.exists():
        return path
    if path.parent == Path("."):
        # Imported here so the detector itself works without a data folder set up
        from sar_toolbox.alos2.config import ALOS2_GEOTIFF_PATH
        from sar_toolbox.nisar.config import NISAR_GEOTIFF_PATH
        from sar_toolbox.s1ew_grd.config import S1EW_GRD_GEOTIFF_PATH
        from sar_toolbox.s1iw_grd.config import S1IW_GRD_GEOTIFF_PATH
        from sar_toolbox.s1wv.config import S1WV_GEOTIFF_PATH

        for folder in (
            NISAR_GEOTIFF_PATH,
            ALOS2_GEOTIFF_PATH,
            S1WV_GEOTIFF_PATH,
            S1IW_GRD_GEOTIFF_PATH,
            S1EW_GRD_GEOTIFF_PATH,
        ):
            if (folder / path.name).exists():
                return folder / path.name
    raise FileNotFoundError(f"{scene} not found")


def detect_geotiff(
    tif_path: Path | str,
    threshold: float = GFW_THRESHOLD,
    window_inner_m: float = GFW_WINDOW_INNER_M,
    window_outer_m: float = GFW_WINDOW_OUTER_M,
    dilation_m: float = GFW_DILATION_M,
    resolution_m: float = GFW_RESOLUTION_M,
    sieve: bool = False,
    edge_buffer_m: float = GFW_EDGE_BUFFER_M,
    land_mask: Path | str | None = None,
    land_buffer_m: float = GFW_LAND_BUFFER_M,
    out_dir: Path | str | None = None,
    overwrite: bool = False,
    min_db: float | None = None,
) -> Path:
    """
    Run GFW's CFAR over a converted backscatter GeoTIFF (linear, dB, or Sentinel-1 amplitude DN; on a projected grid) and
    write the detections as lon/lat points to <name>_cfar.geojson, next to the GeoTIFF unless out_dir is given.

    Pixels finer than resolution_m are averaged in whole blocks to about it first (0 keeps the GeoTIFF's pixels).
    Pixels within edge_buffer_m of the GeoTIFF's no data aren't tested. land_mask is a local vector file of land
    polygons; land, grown by land_buffer_m, is left out of both the test and every background ring.

    min_db (not in GFW's method; None, the default, turns it off) lets only pixels at least that bright be
    candidates. It is compared in the GeoTIFF's own backscatter (e.g. sigma0 or gamma0) after averaging to
    resolution_m. DN GeoTIFFs are uncalibrated, so it can't be used on them.
    """
    tif_path = Path(tif_path)
    stem = tif_path.stem
    out_dir = Path(out_dir) if out_dir else tif_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{stem}_cfar.geojson"
    if out_path.exists() and not overwrite:
        print(f"    Skipping {out_path.name} (already exists)")
        return out_path

    # NISAR products other than GSLC/GCOV (coherence, soil moisture) aren't backscatter
    if stem.startswith("NISAR_") and stem.split("_")[3] not in ("GSLC", "GCOV"):
        raise ValueError(
            f"CFAR needs backscatter (GSLC or GCOV), not {stem.split('_')[3]}"
        )

    found = []  # per block: rows, cols, intensity, ring mean, ring std of the candidates
    n_found = 0
    with rasterio.open(tif_path) as src:
        if src.crs is None or not src.crs.is_projected:
            raise ValueError(
                f"{tif_path.name} is not on a projected (meter) grid; run CFAR on a GeoTIFF converted without --crs"
            )
        kind = value_kind(src, stem)
        if min_db is not None and kind == "amplitude":
            raise ValueError(
                f"{tif_path.name} holds uncalibrated DN, so --min-db can't be applied to it; leave --min-db out for "
                "DN GeoTIFFs"
            )
        native_m = max(abs(src.res[0]), abs(src.res[1]))
        factor = max(1, round(resolution_m / native_m)) if resolution_m else 1
        pixel_m = native_m * factor
        transform = src.transform * Affine.scale(factor)
        height, width = math.ceil(src.height / factor), math.ceil(src.width / factor)
        px = window_pixels(
            pixel_m, window_inner_m, window_outer_m, dilation_m, edge_buffer_m
        )
        land = (
            load_land(Path(land_mask), src.crs, src.bounds, land_buffer_m)
            if land_mask
            else None
        )
        crs, tags = src.crs, src.tags()
        # Filtering changes the clutter statistics the threshold was tuned for
        speckle = tags.get("SPECKLE_FILTER", "none")
        if speckle != "none":
            print(
                f"    Warning: {tif_path.name} is speckle filtered ({speckle}), but the threshold was tuned on "
                "unfiltered imagery, so expect extra detections; for detection, convert the scene without "
                "--lee, --kuan or --refined-lee"
            )

        # Row blocks so a full scene never has to fit in memory, each read with enough rows above and below that
        # the rows kept come out the same as if the whole scene were processed at once
        halo = max(px["outer"], px["edge"])
        step = max(256, CFAR_BLOCK_PIXELS // width)
        for r0 in range(0, height, step):
            r1 = min(r0 + step, height)
            top, bottom = max(0, r0 - halo), min(height, r1 + halo)
            block = read_grid_rows(src, top, bottom, factor, kind)
            valid = np.isfinite(block)
            if not valid[r0 - top : r1 - top].any():
                continue
            testable = ~near_no_data(valid, px["edge"])
            if land is not None:
                block_transform = transform * Affine.translation(0, top)
                west, north = block_transform * (0, 0)
                east, south = block_transform * (width, bottom - top)
                shapes = land.cx[west:east, south:north]
                if len(shapes):
                    on_land = rasterize(
                        shapes,
                        out_shape=block.shape,
                        transform=block_transform,
                        dtype="uint8",
                    )
                    block[on_land == 1] = np.nan

            hits, mean, std = cfar_candidates(
                block,
                px["inner"],
                px["outer"],
                threshold,
                testable,
                min_intensity=db_to_intensity(min_db),
            )
            hits[: r0 - top] = False
            hits[r1 - top :] = False
            rr, cc = np.nonzero(hits)
            n_found += rr.size
            if n_found > CFAR_MAX_CANDIDATES:
                raise ValueError(
                    f"over {CFAR_MAX_CANDIDATES:,} pixels passed the test in {tif_path.name}, so this isn't sea "
                    "clutter alone; mask land with --land-mask or raise --threshold"
                )
            found.append((rr + top, cc, block[rr, cc], mean[rr, cc], std[rr, cc]))

    if found:
        rows, cols, value, mean, std = (np.concatenate(a) for a in zip(*found))
    else:
        rows, cols = np.zeros(0, "int64"), np.zeros(0, "int64")
        value, mean, std = np.zeros(0), np.zeros(0), np.zeros(0)
    targets = group_candidates(rows, cols, value, mean, std, px["dilation"], sieve)

    features = []
    if targets["row"].size:
        lons, lats = warp_transform(
            crs, "EPSG:4326", *(transform * (targets["col"], targets["row"]))
        )
        pixel_area = pixel_m * pixel_m
        for i in np.argsort(-targets["score"]):
            peak_db, background_db = (
                to_db(targets["peak"][i]),
                to_db(targets["mean"][i]),
            )
            score = float(targets["score"][i])
            features.append(
                {
                    "type": "Feature",
                    "geometry": {
                        "type": "Point",
                        "coordinates": [round(lons[i], 6), round(lats[i], 6)],
                    },
                    "properties": {
                        "n_pixels": int(targets["n_pixels"][i]),
                        "area_m2": round(float(targets["n_pixels"][i] * pixel_area)),
                        "peak_db": peak_db,
                        "background_db": background_db,
                        "contrast_db": None
                        if None in (peak_db, background_db)
                        else round(peak_db - background_db, 2),
                        "score": round(score, 1) if math.isfinite(score) else None,
                    },
                }
            )

    collection = {
        "type": "FeatureCollection",
        # How the file was made, kept with it so detections can be traced to their settings
        "cfar": {
            "method": "Global Fishing Watch CFAR (Paolo et al. 2024), numpy port",
            "source": tif_path.name,
            "threshold": threshold,
            "window_inner_m": window_inner_m,
            "window_outer_m": window_outer_m,
            "dilation_m": dilation_m,
            "resolution_m": resolution_m,
            "pixel_m": pixel_m,
            "pixels": px,
            "sieve": sieve,
            "min_db": min_db,
            "edge_buffer_m": edge_buffer_m,
            "land_mask": Path(land_mask).name if land_mask else None,
            "land_buffer_m": land_buffer_m if land_mask else None,
        },
        "features": features,
    }
    # e.g. the JAXA credit on PALSAR-2 GeoTIFFs
    if "ATTRIBUTION" in tags:
        collection["cfar"]["attribution"] = tags["ATTRIBUTION"]
    if speckle != "none":
        collection["cfar"]["speckle_filter"] = speckle
    out_path.write_text(json.dumps(collection))

    print(f"    {len(features)} targets -> {out_path.name}")
    return out_path


def positive(value: str) -> float:
    """argparse type for meters and the threshold."""
    number = float(value)
    if number <= 0:
        raise argparse.ArgumentTypeError(f"must be positive, not {value}")
    return number


def non_negative(value: str) -> float:
    """argparse type for buffers, dilation and resolution, where 0 turns the step off."""
    number = float(value)
    if number < 0:
        raise argparse.ArgumentTypeError(f"must be 0 or more, not {value}")
    return number


def existing_file(value: str) -> Path:
    """argparse type for --land-mask, so a wrong path fails before any scene is processed."""
    path = Path(value).expanduser()
    if not path.exists():
        raise argparse.ArgumentTypeError(f"{value} not found")
    return path


def main():
    parser = argparse.ArgumentParser(
        description="Detect vessels and offshore infrastructure in converted SAR GeoTIFFs with Global Fishing "
        "Watch's CFAR detector (defaults: GFW's Sentinel-1 vessel settings)."
    )
    parser.add_argument(
        "--scene",
        "--infile",
        dest="scene",
        nargs="+",
        required=True,
        help="One or more converted GeoTIFFs (a bare file name is looked up in data/nisar_geotiffs/, "
        "data/alos2_geotiffs/ and data/s1wv_geotiffs/). Linear, dB or S1 WV DN; not reprojected with --crs.",
    )
    group = parser.add_argument_group("CFAR settings")
    group.add_argument(
        "--threshold",
        type=positive,
        default=GFW_THRESHOLD,
        help="Standard deviations above the ring mean for a pixel to be a candidate (default: %(default)s, GFW's "
        "vessel setting; 21 for infrastructure). Tuned on Sentinel-1 VH; other sensors likely need their own.",
    )
    group.add_argument(
        "--window-inner-m",
        type=positive,
        default=GFW_WINDOW_INNER_M,
        help="Half-width of the box left out around each pixel, in meters (default: %(default)s; 140 for "
        "infrastructure).",
    )
    group.add_argument(
        "--window-outer-m",
        type=positive,
        default=GFW_WINDOW_OUTER_M,
        help="Half-width of the box whose ring outside the inner one gives the background, in meters "
        "(default: %(default)s; 200 for infrastructure).",
    )
    group.add_argument(
        "--dilation-m",
        type=non_negative,
        default=GFW_DILATION_M,
        help="Candidates are grown by this many meters and touching ones merged into one target "
        "(default: %(default)s; 45 for infrastructure).",
    )
    group.add_argument(
        "--resolution-m",
        type=non_negative,
        default=GFW_RESOLUTION_M,
        help="Average finer pixels in whole blocks to about this size first, as GFW computes at 20 m "
        "(default: %(default)s; 0 keeps the GeoTIFF's pixels).",
    )
    group.add_argument(
        "--sieve",
        action="store_true",
        help="Drop candidates that touch no other candidate (GFW's use_seive; off in its runs).",
    )
    group.add_argument(
        "--min-db",
        type=float,
        metavar="DB",
        help="Only pixels at least this bright can be candidates, in dB of the GeoTIFF's own backscatter (e.g. "
        "gamma0 for ALOS-2 and NISAR GCOV), after averaging to --resolution-m. Not part of GFW's method, and off "
        "by default. 0 suits Sentinel-1 co-pol sigma0; L-band and cross-pol targets are often dimmer. Can't be "
        "used on DN GeoTIFFs.",
    )
    group.add_argument(
        "--edge-buffer-m",
        type=non_negative,
        default=GFW_EDGE_BUFFER_M,
        help="Don't test pixels this close to the scene's no data (default: %(default)s).",
    )
    group.add_argument(
        "--land-mask",
        type=existing_file,
        help="Local vector file of land polygons (.shp, .gpkg, .geojson, ...). Without it, land in a scene is "
        "searched too.",
    )
    group.add_argument(
        "--land-buffer-m",
        type=non_negative,
        default=GFW_LAND_BUFFER_M,
        help="Grow the land mask by this many meters, to drop shoreline returns (default: %(default)s).",
    )
    parser.add_argument(
        "--out-dir",
        "--outdir",
        dest="out_dir",
        help="Folder to write the detections to; created if missing. Defaults to each GeoTIFF's own folder.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Detect again even if the .geojson already exists (e.g. after changing a setting).",
    )
    args = parser.parse_args()
    if args.window_inner_m >= args.window_outer_m:
        parser.error("--window-inner-m must be smaller than --window-outer-m")

    outputs: list[Path] = []
    failures: list[tuple[str, str]] = []
    for i, scene in enumerate(args.scene, start=1):
        name = Path(scene).name
        print(f"Detecting {i}/{len(args.scene)} {name}")
        try:
            outputs.append(
                detect_geotiff(
                    find_geotiff(scene),
                    threshold=args.threshold,
                    window_inner_m=args.window_inner_m,
                    window_outer_m=args.window_outer_m,
                    dilation_m=args.dilation_m,
                    resolution_m=args.resolution_m,
                    sieve=args.sieve,
                    edge_buffer_m=args.edge_buffer_m,
                    land_mask=args.land_mask,
                    land_buffer_m=args.land_buffer_m,
                    out_dir=args.out_dir,
                    overwrite=args.overwrite,
                    min_db=args.min_db,
                )
            )
        # OSError: missing/unreadable GeoTIFF or write failure; ValueError: not backscatter, not projected, too many
        # candidates, --min-db on DN; RuntimeError: unreadable land mask
        except (OSError, ValueError, RuntimeError) as exc:
            print(f"  FAILED: {exc}")
            failures.append((name, str(exc)))

    print(f"\nDone. {len(outputs)} scenes searched, {len(failures)} failed.")
    for name, err in failures:
        print(f"  {name}: {err}")


if __name__ == "__main__":
    main()
