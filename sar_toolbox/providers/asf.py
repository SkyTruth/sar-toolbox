"""
Alaska Satellite Facility (ASF) search API. ASF hosts NISAR, Sentinel-1, ALOS PALSAR, UAVSAR and other SAR
datasets behind one API; each sensor package picks the dataset and product type and decides what to do with
the results.
"""

import polars as pl

ASF_API_BASE = "https://api.daac.asf.alaska.edu/services/search/param"
ASF_OUT = "csv"


def search_granules(
    dataset: str,
    processing_level: str,
    bbox: str,
    start: str,
    end: str,
    data_maturity: str | None = None,
    out: str = ASF_OUT,
    url_base: str = ASF_API_BASE,
) -> pl.DataFrame:
    """
    Granules of one dataset and product type intersecting bbox ('min_lon,min_lat,max_lon,max_lat') between
    start and end (YYYY-MM-DD). data_maturity is only sent when given (NISAR uses it; most datasets don't).
    Results are read as CSV, so out must be "csv".
    """
    params = {"dataset": dataset, "processingLevel": processing_level}
    if data_maturity is not None:
        params["dataMaturity"] = data_maturity
    params |= {"bbox": bbox, "start": start, "end": end, "output": out}
    return pl.read_csv(f"{url_base}?" + "&".join(f"{k}={v}" for k, v in params.items()))
