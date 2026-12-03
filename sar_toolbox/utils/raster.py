"""Raster helpers shared by the sensors' GeoTIFF conversions."""

from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from rasterio.windows import Window


def is_url(source) -> bool:
    return str(source).startswith(("http://", "https://"))


def to_output(block, db: bool = False):
    """Complex SLC -> intensity |z|^2 (optionally dB); always float32."""
    if np.iscomplexobj(block):
        block = block.real**2 + block.imag**2  # same as abs(z)**2, cheaper
    block = block.astype("float32", copy=False)
    if db:
        with np.errstate(divide="ignore", invalid="ignore"):
            block = np.where(block > 0, 10 * np.log10(block), np.nan).astype("float32")
    return block


def reproject_tif(
    src_path: Path, dst_path: Path, dst_crs: str, db: bool = False
) -> None:
    """Warp a float32 GeoTIFF of linear values into dst_crs in row blocks, converting to dB after resampling."""
    with (
        rasterio.open(src_path) as src,
        WarpedVRT(src, crs=dst_crs, resampling=Resampling.bilinear) as vrt,
        rasterio.open(
            dst_path,
            "w",
            driver="GTiff",
            height=vrt.height,
            width=vrt.width,
            count=1,
            dtype="float32",
            crs=vrt.crs,
            transform=vrt.transform,
            nodata=src.nodata,
            tiled="YES",
            compress="DEFLATE",
            interleave="BAND",
            predictor=3,
            BIGTIFF="yes",
        ) as dst,
    ):
        for r in range(0, vrt.height, 2048):
            win = Window(0, r, vrt.width, min(2048, vrt.height - r))
            dst.write(to_output(vrt.read(1, window=win), db), 1, window=win)
        dst.update_tags(**src.tags())  # keep e.g. ALOS-2 attribution
