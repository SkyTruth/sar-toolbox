"""
One Sentinel-1 WV vignette to a GeoTIFF: download its measurement file and XMLs (from ASF or CDSE), then convert it.
Shared by s1wv-access and SearchResult.download(), so both behave the same. Vignettes are ~20 km and their files
can't be read in parts, so each one is downloaded and converted whole.
"""

from dataclasses import dataclass
from pathlib import Path

from sar_toolbox.processing.speckle import SpeckleFilter
from sar_toolbox.providers.cdse import CdseAuth
from sar_toolbox.s1wv.config import S1WV_DEFAULT_SOURCE, S1WV_GEOTIFF_PATH
from sar_toolbox.s1wv.convert import convert_vignette_to_geotiff, output_path
from sar_toolbox.s1wv.download import (
    DOWNLOAD_ERRORS,
    download_client,
    download_vignette,
    open_product,
    product_dir,
    resolve_vignette,
)

# Failures that skip one vignette rather than stopping the run
VIGNETTE_ERRORS = (*DOWNLOAD_ERRORS, ValueError)


@dataclass(frozen=True)
class ConvertOptions:
    """Where to download from, how to convert (convert_vignette_to_geotiff's options), and what to keep."""

    source: str = S1WV_DEFAULT_SOURCE  # "asf" (needs EARTHDATA_TOKEN) or "cdse" (CDSE_USERNAME/CDSE_PASSWORD)
    speckle: SpeckleFilter | None = None
    crs: str | None = None  # None: the vignette's UTM zone
    out_dir: Path | str = S1WV_GEOTIFF_PATH
    overwrite: bool = False
    keep_source: bool = False  # keep the downloaded measurement .tiff (~105 MB); the XMLs are always kept


def vignette_to_geotiff(
    row: dict, tokens: dict | None, options: ConvertOptions
) -> tuple[Path, Path]:
    """
    Download (if needed), then convert one vignette (row: a search table row). An existing GeoTIFF is kept, and
    its download skipped (unless options.overwrite). Returns (GeoTIFF, the vignette's annotation XML, which is
    kept next to where its measurement file was downloaded). Raises one of VIGNETTE_ERRORS if it fails. A
    module-level function, so it can run in a worker process; CDSE workers reuse the caller's login (tokens) and
    only ever refresh it.
    """
    auth = CdseAuth.from_state(tokens) if tokens else None
    with download_client(options.source) as client:
        product = open_product(options.source, client, row, auth)
        tiff_name = resolve_vignette(product, row)
        # Downloads keep the .SAFE layout: <product>/measurement/<file>.tiff, <product>/annotation/<file>.xml
        annotation = (
            product_dir(row["Granule Name"])
            / "annotation"
            / f"{tiff_name.removesuffix('.tiff')}.xml"
        )
        out_path = output_path(tiff_name, options.out_dir, options.speckle, options.crs)
        if out_path.exists() and not options.overwrite:
            # Already converted: skip the ~100 MB download (the SLC is usually deleted after converting)
            print(f"    Skipping {out_path.name} (already exists)")
            return out_path, annotation

        tiff = download_vignette(product, row)  # skips files already on disk
        tif = convert_vignette_to_geotiff(
            tiff,
            remove_slc=not options.keep_source,
            out_dir=options.out_dir,
            overwrite=options.overwrite,
            dst_crs=options.crs,
            speckle=options.speckle,
        )
    return tif, annotation
