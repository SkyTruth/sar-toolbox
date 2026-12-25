# About
This is a toolbox for searching, downloading, and accessing NISAR data. It began as a local, proof-of-concept exploration of NISAR data. In its current state, it is intended to assist in SkyTruth's incident response work, to facilitate the incorporation of NISAR data into workflows that currently utilize Sentinel-1 or Sentinel-2 imagery.

A general note on the NISAR data processing described below, `nisar-access` defaults to Frequency B products. These are lower resolution, and also substantially smaller than Frequency A data. The suggested workflow is to search and evaluate on Frequency B data, and only download the Frequency A as needed.

It also supports ALOS-2 PALSAR-2 ScanSAR L2.2 imagery from JAXA's public S3 bucket (no login needed); see PALSAR-2 Data Access below.

It also supports Sentinel-1 Wave mode (WV) vignettes over the open ocean, searched in the Copernicus Data Space Ecosystem (CDSE) catalogue and downloaded from ASF (or CDSE); see Sentinel-1 Wave Mode (WV) Data Access below.

It also supports Sentinel-1 Interferometric Wide swath (IW) and Extra Wide swath (EW) GRD scenes from the same archive, calibrated and noise-removed; see Sentinel-1 IW and EW GRD Data Access below.

In time, it will hopefully explore access to other less-utilized NASA data products, such as ICESat-2. 

Where possible it prioritizes the use of Rust-based libraries (e.g. polars, pyreqwest, ruff).


# Python Environment (working in this repo)

To use sar-toolbox from another project or environment instead, see [Installing in another Python environment](#installing-in-another-python-environment).

This project uses `uv` as its default Python environment manager. The checked-in
environment contract is `pyproject.toml`, `uv.lock`, and `.python-version`.

Run all commands in this README from the repository root.

1. Set up the shared environment:
```bash
uv sync --locked
```

2. Create all local, git-ignored files and directories (can be re-run, will not overwrite any already existing files/dirs).
```bash
uv run sar-setup
```
This creates `.env` (from `.env.default`), an empty `sar_toolbox/utils/aois.py`, `archive/`, and the `data/nisar_*`, `data/alos2_*`, `data/s1wv_*` and `data/s1_grd_*` folders.


Optional: Start Jupyter with the same environment:

```bash
uv run jupyter lab
```

In Cursor or VS Code notebooks, choose the Python environment from this repo's
`.venv`. If prompted for a kernel source, select `Python Environments...`, then
the interpreter under `.venv`.

# Installing in another Python environment

sar-toolbox can be installed into any Python 3.13+ environment, for example your own project's, and used from the command line or from Python.

## Install

From GitHub, as a regular package:

```bash
pip install git+https://github.com/SkyTruth/sar-toolbox.git
# or, in a uv project
uv add git+https://github.com/SkyTruth/sar-toolbox.git
```

Add `@<commit, tag or branch>` to the URL to pin a version, e.g. `git+https://github.com/SkyTruth/sar-toolbox.git@main`.

Or from a local clone, in editable mode, if you also want to change the code (edits take effect without reinstalling):

```bash
git clone https://github.com/SkyTruth/sar-toolbox.git
pip install -e path/to/sar-toolbox
# or, in a uv project
uv add --editable path/to/sar-toolbox
```

An editable install from a clone behaves exactly like working in the repo: it uses the clone's `.env`, `data/` and `sar_toolbox/utils/aois.py`, so the setup below is optional.

The map viewer notebook (`notebooks/viewer.ipynb`) also needs `ipyleaflet`, which is in the repo's `dev` dependency group rather than the package's dependencies, so install it alongside if you use the viewer: `pip install ipyleaflet` (or `uv add ipyleaflet`).

## Set up (installed from GitHub)

1. **Choose a data folder.** Every download, search CSV and GeoTIFF goes here, in one subfolder per sensor and step (`nisar_geotiffs/`, `s1wv_safe_files/`, ...). Pick a folder only sar-toolbox writes to: the `*-access` commands delete each downloaded source scene from their download subfolder once it's converted (unless you pass `--keep-h5` / `--keep-tif` / `--keep-slc` / `--keep-tiff`). sar-toolbox never picks a folder by itself. Until one is chosen, every command stops and asks for it.

   Set it, and your logins, in a `.env` file in the folder you run commands from:

   ```bash
   SAR_TOOLBOX_DATA_DIR=~/sar-toolbox-data
   EARTHDATA_TOKEN=...   # NISAR and Sentinel-1 WV; see Set up Earthdata Credentials below
   CDSE_USERNAME=...     # Sentinel-1 IW/EW, and WV with --source cdse; see Set up CDSE Credentials below
   CDSE_PASSWORD=...
   ```

   Or set them as environment variables (`export SAR_TOOLBOX_DATA_DIR=~/sar-toolbox-data`), which take precedence over `.env`. A relative path is taken from the folder you run commands from. Only a `.env` in that folder itself is read; sar-toolbox doesn't search parent folders for one.

2. **Create the folders:**

   ```bash
   sar-setup
   ```

   This creates each sensor's subfolders and an empty `aois.py` in the data folder. It never overwrites existing files.

3. **Add your AOIs** to `aois.py` in the data folder, in the format described in [Define AOIs](#define-aois). `sar-aoi` prints the bbox for a point and buffer if you need one. The test AOIs listed there are always available too.

## Use

**From the command line.** Every command in this README works the same way once the package is installed (drop the `uv run` prefix, or keep it in a uv project):

| | search | download | convert to GeoTIFF | all three |
|---|---|---|---|---|
| NISAR | `nisar-search` | `nisar-download` | `nisar-convert` | `nisar-access` |
| ALOS-2 PALSAR-2 | `alos2-search` | `alos2-download` | `alos2-convert` | `alos2-access` |
| Sentinel-1 WV | `s1wv-search` | `s1wv-download` | `s1wv-convert` | `s1wv-access` |
| Sentinel-1 IW GRDH / EW GRDM | `s1-grd-search` | `s1-grd-download` | `s1-grd-convert` | `s1-grd-access` |

`s1-grd-search` and `s1-grd-access` take `--mode iw` or `--mode ew`; `s1-grd-download` and `s1-grd-convert` get the mode from the CSV or file name.

Plus `sar-cfar` (vessel and platform detection on any converted GeoTIFF; see [Target Detection (CFAR)](#target-detection-cfar)), `sar-setup` and `sar-aoi`. Add `--help` to any of them for its options, e.g.:

```bash
s1wv-access --aoi my-aoi --sd 2025-02-01 --ed 2025-02-28
```

**From Python.** See [Python Workflows](#python-workflows) below.

# Python Workflows

Everything the commands do can be done from Python, which is handier for picking scenes, looping over AOIs, or working with the results in the same script. These examples work the same in this repo's environment and in an installed copy.

## How the package is laid out

Each sensor has its own package, with the same modules:

| Module | NISAR (`sar_toolbox.nisar`) | ALOS-2 (`sar_toolbox.alos2`) | Sentinel-1 WV (`sar_toolbox.s1wv`) | Sentinel-1 IW/EW GRD (`sar_toolbox.s1grd`) |
|---|---|---|---|---|
| `search` | `from_aoi` | `from_aoi` | `from_aoi` | `from_aoi` (`mode="iw"` or `"ew"`) |
| `search` (by ID) | `from_ids` | `from_ids` | `from_ids` | `from_ids` (IW and EW mixed) |
| `download` | `download_scenes` | `download_scenes` | `download_vignettes` | `download_scenes` |
| `convert` | `convert_scene_to_geotiff` | `convert_scene_to_geotiff` | `convert_vignette_to_geotiff` | `convert_scene_to_geotiff` |
| `pipeline` | `scene_to_geotiffs` | `scene_to_geotiffs` | `vignette_to_geotiff` | `scene_to_geotiffs` |
| `config` | data subfolders, product layouts, limits | data subfolders, calibration, speckle ENL | data subfolders, calibration, speckle ENL | data subfolders, calibration, per-mode product type, pixel size, speckle ENL and remote-read limit |

Sentinel-1 IW GRDH and EW GRDM share one package, `sar_toolbox.s1grd`, with the same modules and function names as ALOS-2 (`from_aoi`, `download_scenes`, `convert_scene_to_geotiff`).

Other useful pieces:
- `sar_toolbox.utils.variables.SEARCH_AOIS`: the AOIs (test AOIs plus your `aois.py`), each with a `"bbox"` string
- `sar_toolbox.utils.geometry.footprints`: any search or lookup table (e.g. one read from a saved CSV) as a GeoDataFrame of scene footprints; a result's `.footprints` uses it (see [Scene footprints](#scene-footprints-from-a-search-or-a-list-of-scene-ids))
- `sar_toolbox.processing.speckle.speckle_filter`: Lee, Kuan and refined Lee speckle filters on numpy arrays; `estimate_enl` measures an image's equivalent number of looks
- `sar_toolbox.processing.cfar.detect_geotiff` / `detect_array`: Global Fishing Watch's CFAR vessel and platform detector

The `pipeline` modules get one scene as GeoTIFFs: read just the AOI remotely or download the file, then convert it (with options as a `ConvertOptions`). Both `result.download()` and the `access` modules' all-in-one command-line runs (`nisar-access`, ...) use them, so they behave the same: the commands add searching an AOI, saving its CSV and the command-line options. From Python, `from_aoi()` (or `from_ids()`) then `result.download()` does the same, as below.

Things to know:
- **Search** functions (`from_aoi`) take an AOI and `YYYY-MM-DD` dates (both inclusive). They don't write any files (the `*-search` and `*-access` commands save each search as a CSV; from Python, use `result.save_csv()`). The AOI can be:
  - a name from `SEARCH_AOIS`, e.g. `from_aoi("drc-test-area", ...)`
  - a bbox string, `"min_lon,min_lat,max_lon,max_lat"`, or a tuple or list of those four numbers
  - any [shapely](https://shapely.readthedocs.io/) geometry in longitude/latitude (EPSG:4326), e.g. a polygon from a GeoJSON (`gpd.read_file(path).to_crs(4326).union_all()`) or a point

  Scenes are matched against the geometry itself, not just its bounding box. A very detailed geometry (over 200 vertices) is sent to the catalogue as its convex hull or bounding box, to keep the request short. Every search then drops scenes whose footprint misses the geometry itself. `location=` labels the result (and the name of a CSV saved from it); it defaults to the AOI's name when the AOI is given by name. ALOS-2 and Sentinel-1 IW/EW searches also take `polarizations=` (e.g. `"VH"`, or `["VV", "VH"]`): only scenes with every one of them are kept.

  Each search returns a `SearchResult` (defined in its `search` module), which holds:
  - `.scenes`: the scenes found, as a [polars](https://docs.pola.rs/) DataFrame, one row per scene (per vignette for Sentinel-1 WV).
  - `.footprints`: the same scenes as a GeoDataFrame (EPSG:4326) with each scene's footprint as its geometry, for maps and spatial work (e.g. `result.footprints.total_bounds`). It always matches `.scenes`, so a narrowed result's footprints are only its scenes'.
  - `.aoi`: the AOI as a shapely geometry (a rectangle when given as a name or bbox), and `.bbox`: its bounds as a tuple, `(min_lon, min_lat, max_lon, max_lat)`. `download(clip=True)` and the convert functions crop to the bbox, so a polygon AOI is cropped to its bounding rectangle.
  - `.start`, `.end`, `.polarizations` (`None` for all) and `.location`: the rest of the search that found them, plus each sensor's own settings (`.mode` for `s1grd`, `.modes` for `alos2`, `.processing_level` for `nisar`).

  Printing a result shows a summary, and `len(result)` is the number of rows. The attributes can't be reassigned (e.g. `result.start = ...` raises an error), so the scenes always match the search recorded with them. To narrow a result, use its methods, which each return a new result with every attribute updated together (the original is unchanged):
  - `result.filter(...)`: any polars expressions (e.g. `pl.col("Online")`), plus `polarizations=` (ALOS-2 and Sentinel-1 IW/EW; drops scenes without all of them) and `start=` / `end=` (a narrower date range). Filtering only narrows: asking for dates or polarizations outside the result's own raises an error, so search again for those.
  - `result.head(n)`, `result.tail(n)` and `result.sort(...)` (arguments as in polars)
  - `result.with_scenes(df)`: for anything else, do it to `result.scenes` with polars and pass the DataFrame back. Its rows must be scenes the result already has; extra columns (e.g. from a join) are kept.

  A narrowed result's summary says e.g. `2 of 4 scenes`.

  `result.save_csv()` writes `.scenes` as they are (narrowed, or with downloaded files' columns) to the sensor's granule folder in the data folder, named as the `*-search` commands name theirs, and returns the path. The `*-download --granule-file` commands and the viewer notebook read these.
- **Lookup by ID** functions (`from_ids`) take a list of scene names instead of an AOI, for scenes you already know (e.g. from Cerulean). They return a `SearchResult` too, with the same table and methods (`filter`, `download`, ...), but no AOI: `.aoi` and `.bbox` are `None`, so `download(clip=True)` needs `bbox=[min_lon, min_lat, max_lon, max_lat]`, and `.start` / `.end` are the dates of the earliest and latest scenes found. Names that aren't found are listed.
- Every search and lookup table has a **`Footprint WKT`** column: each scene's footprint in lon/lat, from the scene's own catalogue.
- **Download** with `result.download()`. It converts to GeoTIFFs by default, and adds `GeoTIFF` columns (`VH GeoTIFF`, `HH GeoTIFF`, `HHHH GeoTIFF`, …, or `GeoTIFF` for Sentinel-1 WV; `.geotiffs` lists them). For Sentinel-1 IW/EW, ALOS-2 and NISAR, `clip=True` crops them to the AOI, reading only that part of each file where it's small enough; Sentinel-1 WV vignettes (~20 km) are always converted whole. See each sensor's section below. With `convert=False`, it downloads the result's original files (and, for ALOS-2 and Sentinel-1 IW/EW, only its polarizations, if set) to the data folder, skipping files already there, and returns a new result with the files attached:
  - `.scenes` gains a column per polarization holding each scene's file path (`VV File`, `VH File`, … for Sentinel-1 IW/EW; `HH File`, `HV File`, and `MSK File` with `mask=True`, for ALOS-2), or a single `File` column (NISAR, Sentinel-1 WV). A cell is empty where the download failed or the scene doesn't have that polarization, so e.g. `.filter(pl.col("VH File").is_not_null())` keeps only the scenes that downloaded.
  - `.files` lists every downloaded path, scene by scene, and the summary adds `Downloaded: N files`.

  Because the paths (`GeoTIFF` or `File` columns) are columns of `.scenes`, filtering a downloaded result keeps them lined up with their scenes (`filter(polarizations="VH")` also drops the other polarizations' columns). Narrow the result first to download less, e.g. `result.filter(pl.col("Online")).head(1).download()`. Sensor options: `mask=True` for ALOS-2's layover/shadow masks, `source="cdse"` for Sentinel-1 WV (whose downloaded vignettes also get their annotation's exact footprints; see its section).

  Downloads run in parallel worker processes under a progress bar, as the `*-access` commands do, with each scene's messages printed above the bar as it finishes. `workers=` sets how many at once; the defaults are the same as the `*-access` commands': 4 for NISAR (in `nisar/config.py`) and ALOS-2 (`alos2/config.py`), 4 for Sentinel-1 IW/EW (CDSE's per-user limit, so also the maximum), and for Sentinel-1 WV 8 from ASF or 4 from CDSE (at most 4). The `download_scenes` / `download_vignettes` functions take the same `workers=`, still take a DataFrame (e.g. `result.scenes`), and return a list of paths.
- **Convert** functions take a crop `bbox` as a list of floats, `[min_lon, min_lat, max_lon, max_lat]`, and return the path of the GeoTIFF they wrote. An existing output is kept unless you pass `overwrite=True`.
- **Data folder:** if you set it from a script instead of `.env`, do it before the first `sar_toolbox` import, since settings are read on import:

  ```python
  import os
  os.environ["SAR_TOOLBOX_DATA_DIR"] = "/path/to/sar-toolbox-data"

  from sar_toolbox.alos2.search import from_aoi  # noqa: E402
  ```

## ALOS-2: search, then crop straight from JAXA's bucket

No login needed. `download()` gets each scene as calibrated gamma0 GeoTIFFs, as `alos2-access` does (optionally `db=True`, `mask=True` to set layover/shadow pixels to NaN, `speckle=`, `crs=`, `out_dir=`). With `clip=True` they're cropped to the AOI, and a small enough crop (up to 50 Mpx per file) reads only the tiles covering the AOI straight from JAXA's bucket, instead of downloading ~400 MB per polarization; bigger crops download whole files and crop them. Downloaded files are deleted after converting unless `keep_source=True`, and GeoTIFFs that already exist are kept (and their downloads skipped) unless `overwrite=True`.

```python
from pathlib import Path

import polars as pl

from sar_toolbox.alos2.search import from_aoi

aoi = "drc-test-area"
res = from_aoi(aoi, "2024-01-01", "2024-06-30")
print(res)  # summary: number of scenes, dates, AOI

# Dual-pol scenes only (those with HV), oldest to newest
dual_pol = res.filter(polarizations=["HH", "HV"]).sort("Acquisition Date")
print(dual_pol.scenes.select("Granule Name", "Acquisition Date", "Beam Mode"))

latest = dual_pol.tail(1)
clipped = latest.download(clip=True)  # linear gamma0, just the AOI: "HH GeoTIFF" and "HV GeoTIFF"
hh = Path(clipped.scenes["HH GeoTIFF"][0])
# gamma0 in dB
hv = Path(latest.download(clip=True, db=True).scenes["HV GeoTIFF"][0])
```

To get the original files instead, use `downloaded = dual_pol.download(convert=False)` (add `mask=True` for the layover/shadow masks too). Each scene's files are then in `downloaded.scenes` (`HH File`, `HV File`), and `downloaded.files` lists them all; `convert_scene_to_geotiff` converts each one.

## NISAR: search, then crop or download

Needs `EARTHDATA_TOKEN`. `download()` gets each granule as GeoTIFFs, as `nisar-access` does: one per polarization (`polarizations=`, e.g. `["HHHH", "HVHV"]` for GCOV; each product's default otherwise; ones a granule doesn't have, going by the polarization mode in its name, are skipped) of frequency B by default (lower resolution and much smaller than `frequency="A"`), optionally `db=True`, `speckle=`, `crs=`, `out_dir=`. Each `.h5` is several GB, so with `clip=True` a small enough read (see NISAR Data Access for when downloading wins) takes just those bands of the AOI straight from ASF; bigger ones download the whole `.h5` and crop it. A downloaded `.h5` is deleted after converting unless `keep_source=True`, and if a granule's GeoTIFFs already exist it isn't read or downloaded at all (unless `overwrite=True`).

```python
import polars as pl

from sar_toolbox.nisar.search import from_aoi

aoi = "wva-test-area"
res = from_aoi(aoi, "2025-11-01", "2026-11-30", processing_level="GCOV")
descending = res.filter(pl.col("Orbit Direction") == "DESCENDING")

# Just the AOI of each granule, HH and HV backscatter in dB: "HHHH GeoTIFF" and "HVHV GeoTIFF"
clipped = descending.download(clip=True, polarizations=["HHHH", "HVHV"], db=True)
clipped.geotiffs

# Or the whole .h5 files, as "File"
originals = descending.head(1).download(convert=False)
```

## Sentinel-1 WV: search, download, convert

Searching needs no login; downloading needs `EARTHDATA_TOKEN` (from ASF, the default) or `CDSE_USERNAME` and `CDSE_PASSWORD` (with `source="cdse"`). Only each vignette's files are downloaded (~100 MB), not the whole product. `download()` converts each vignette to a GeoTIFF of GRD-like DN, as `s1wv-access` does (optionally `speckle=`, `crs=`, `out_dir=`), deleting the measurement file afterwards unless `keep_source=True`; GeoTIFFs that already exist are kept, and their downloads skipped, unless `overwrite=True`. Vignettes are ~20 km and their files can't be read in parts, so they're always converted whole: `clip=True` raises an error.

```python
from sar_toolbox.s1wv.search import from_aoi

aoi = "s1wv-timor-sea-test-area"
res = from_aoi(aoi, "2025-02-01", "2025-02-28")

# One row per vignette; from ASF, or source="cdse" to use CDSE
converted = res.download()  # a "GeoTIFF" column
converted.geotiffs

originals = res.head(1).download(convert=False)  # the measurement .tiff, as "File"
```

Either way, each downloaded vignette's `Footprint WKT`, `Center Lon` and `Center Lat` are replaced with the exact ones from its own annotation (kept on disk even when the measurement file is deleted). With `source="cdse"`, vignettes in products CDSE lists as offline are skipped; they can't be downloaded from CDSE until it restores them (ASF isn't affected).

## Sentinel-1 IW and EW GRD: search, download, convert

Same login as WV. Each polarization is its own measurement file (~430–590 MB for IW). For EW, search with `mode="ew"`; the other steps get the mode from the product names.

`download()` gets each scene as GeoTIFFs, as `s1-grd-access` does: noise-removed sigma0 by default (or `quantity="gamma0"` or `"dn"`, `db=True`, `speckle=SpeckleFilter("lee", 5)`, `crs="EPSG:4326"`, `out_dir=...`). With `clip=True` they're cropped to the AOI, and a small enough crop (up to 100 Mpx per file for IW, 25 Mpx for EW) is read straight from CDSE, so only that part of each file is downloaded; bigger crops download whole files and crop them. Downloaded measurement files are deleted after converting unless `keep_source=True`, and GeoTIFFs that already exist are kept (and their downloads skipped) unless `overwrite=True`; `convert=False` downloads the original files (with their XMLs) instead. Scenes CDSE lists as offline are skipped.

```python
import polars as pl

from sar_toolbox.s1grd.search import from_aoi

aoi = "leaky-infrastructure-70111"
res = from_aoi(aoi, "2026-10-01", "2026-10-12", mode="iw")
online = res.filter(pl.col("Online"), polarizations="VH")

converted = online.head(1).download(clip=True)  # VH only, from the filter; just the AOI
print(converted.scenes.select("Granule Name", "VH GeoTIFF"))
converted.geotiffs  # the GeoTIFF paths

originals = online.head(1).download(convert=False)  # the whole measurement .tiff, as "VH File"
```

A result from `from_ids()` has no AOI, so `clip=True` needs `bbox=[min_lon, min_lat, max_lon, max_lat]`.

## Scene footprints: from a search or a list of scene IDs

Each footprint comes from the scene's own catalogue, with no downloads and no login: the CDSE catalogue for Sentinel-1, each scene's STAC item in JAXA's bucket for ALOS-2, and ASF for NISAR (whose CSV has no footprints, so the same search is also made as GeoJSON). Every result's `.footprints` is a GeoDataFrame of them, for mapping or spatial work:

```python
from sar_toolbox.alos2 import search as alos2
from sar_toolbox.nisar import search as nisar
from sar_toolbox.s1grd import search as s1grd

# Scene IDs you already have, per sensor
s1 = s1grd.from_ids(["S1C_IW_GRDH_1SDV_20261005T174047_..._COG"])
palsar = alos2.from_ids(["ALOS2639383700-260326_WBDR2.2GUD"])
gcov = nisar.from_ids(["NISAR_L2_PR_GCOV_033_057_A_175_2005_DHDH_A_..._001"])

s1.footprints  # GeoDataFrame, EPSG:4326
s1.footprints.total_bounds
```

For a table on its own (e.g. a saved CSV read back with polars), `sar_toolbox.utils.geometry.footprints(df)` does the same.

What each lookup takes (a file name or URL containing the ID also works, except for Sentinel-1 IW/EW):

| Sensor | IDs | Notes |
|---|---|---|
| Sentinel-1 IW/EW | Product names, ESA's (`..._ABCD`) or CDSE's COG copy (`..._ABCD_COG`), with or without `.SAFE` | Rows are the COG copy, which is what `s1grd` downloads |
| Sentinel-1 WV | Product names (all their vignettes) or ESA's vignette names (`s1a-wv1-slc-vv-...-003`, one vignette) | A vignette's footprint is the catalogue's at its image number, replaced by its annotation's on `download()`; the row's `Vignette Name` makes the download fetch exactly that file |
| ALOS-2 | Scene IDs (`ALOS2585563700-250327_WBDR2.2GUD`) | |
| NISAR | Granule names of the product types search offers (GCOV, GSLC, ...) | Any release; RSLC isn't offered yet (see the note in `nisar/config.py`) |

A footprint crossing the antimeridian is kept as two copies, one each side of ±180°, so it maps correctly but measures twice its area.

## Working with the results

The GeoTIFFs open with any raster library. For example, to read one with rasterio, apply a speckle filter, and save the result:

```python
import rasterio

from sar_toolbox.alos2.config import ALOS2_SPECKLE_ENL
from sar_toolbox.processing.speckle import speckle_filter

with rasterio.open(hh) as src:  # hh from the ALOS-2 example (linear values, not dB)
    gamma0 = src.read(1)  # float32 numpy array, NaN = no data
    profile = src.profile

smoothed = speckle_filter(gamma0, window=5, enl=ALOS2_SPECKLE_ENL, method="kuan")

with rasterio.open(hh.with_name(f"{hh.stem}_kuan5.tif"), "w", **profile) as dst:
    dst.write(smoothed, 1)
```

The filter expects linear intensity, not dB, and an equivalent number of looks (ENL) for the data; each sensor's `config` has one, and `estimate_enl(gamma0)` measures it from the image itself (it reads the most uniform parts, so it needs some open sea or other uniform ground). `method="refined-lee"` (with `window=7`) filters each pixel with the half of a 7×7 window on its own side of the nearest edge, which smooths uniform areas about as much as a 5×5 Lee filter while keeping coastlines and slick edges sharp. To filter during conversion instead, pass `speckle=SpeckleFilter("kuan", 5)` or `SpeckleFilter("refined-lee", 7)` (from `sar_toolbox.processing.speckle`) to any convert function. It then uses the right ENL for the product automatically.

To find vessels and platforms in a converted GeoTIFF (see [Target Detection (CFAR)](#target-detection-cfar)):

```python
import json

from sar_toolbox.processing.cfar import detect_geotiff

# hv: a cross-pol GeoTIFF; writes <name>_cfar.geojson next to it
geojson = detect_geotiff(hv)
# lon/lat points, brightest-scoring first
targets = json.loads(geojson.read_text())["features"]
```

# Repository Structure

- `sar_toolbox/nisar/`, `sar_toolbox/alos2/`, `sar_toolbox/s1wv/`, `sar_toolbox/s1grd/`: one package per sensor, each with `search`, `download`, `convert` (to GeoTIFF), and `access` (all three steps in one command) modules, plus `config.py` for its settings (data folders, calibration, limits), run as modules (see NISAR Data Access, PALSAR-2 Data Access, Sentinel-1 Wave Mode (WV) Data Access and Sentinel-1 IW and EW GRD Data Access)
- `sar_toolbox/s1grd/`: Sentinel-1 IW and EW GRD share this package; its `config.py` holds what differs between the modes (product type, pixel size, speckle ENL, remote-read limit), picked with `--mode iw` or `--mode ew`, and `annotation.py` reads the products' annotation, calibration and noise XMLs
- `sar_toolbox/providers/`: clients for the archives the data comes from, shared by any sensor they host
  - `asf.py`: Alaska Satellite Facility search API (used by `nisar.search`) and Sentinel-1 downloads, reading single files out of a product's `.zip` with HTTP range requests, with retries (used by `s1wv.download`)
  - `cdse.py`: Copernicus Data Space Ecosystem login, catalogue search and file downloads (used by `s1wv.search`, `s1grd`, and `s1wv.download` with `--source cdse`)
- `sar_toolbox/processing/`: image processing usable with any sensor's data (numpy arrays in, numpy arrays out)
  - `speckle.py`: Lee, Kuan and refined Lee speckle filters, used by every converter's `--lee` / `--kuan` / `--refined-lee`; works on linear intensity, ignores NaN (no data), and filters large scenes block by block with no seams. The two smooth uniform areas alike and differ at edges and bright targets: Lee keeps strong targets as they are, while Kuan still pulls them part way towards the local mean (halfway for single-look data, less as the ENL rises), so it smooths more around ships and edges. Refined Lee (Lee 1981, after the Earth Engine version) is Lee on the half of a 7×7 window on each pixel's side of the nearest edge, which keeps coastlines and slick edges sharper at the same smoothing and keeps strong targets like Lee (SNAP, PolSARpro and Earth Engine's Refined Lee use Kuan's weighting instead, which dims point targets). `estimate_enl` measures an image's ENL
  - `cfar.py`: Global Fishing Watch's CFAR vessel and platform detector, ported from Earth Engine to numpy (`sar-cfar`; see [Target Detection (CFAR)](#target-detection-cfar))
- `sar_toolbox/utils/aois.py`: private AOIs (git-ignored)
- `sar_toolbox/utils/generate_aoi_details.py`: interactive helper that builds an AOI entry
- `sar_toolbox/utils/raster.py`: GeoTIFF helpers shared by the converters (intensity / dB output, block-wise reprojection)
- `sar_toolbox/utils/results.py`: `BaseSearchResult`, the base of each sensor's `SearchResult` (what `search` returns: the scenes plus the search that found them)
- `sar_toolbox/utils/setup.py`: one-time setup; creates `.env`, `sar_toolbox/utils/aois.py`, `archive/`, and the `data/` folders if missing
- `sar_toolbox/utils/variables.py`: settings shared by every sensor: `.env` loading (Earthdata and CDSE logins), repo and data paths (data folder from `SAR_TOOLBOX_DATA_DIR`, default `data/`), request timestamp, default speckle window, AOIs (each sensor's own settings are in its `config.py`)
- `data/`: git-ignored except `.gitkeep`; the default data folder when working in the repo (set `SAR_TOOLBOX_DATA_DIR` in `.env` to use another)
  - `alos2_geotiffs/`: converted PALSAR-2 gamma0 GeoTIFFs
  - `alos2_granule_files/`: granule CSVs from JAXA S3 searches
  - `alos2_tif_scenes/`: downloaded PALSAR-2 source `.tif` scenes
  - `earth_access_tests/`, `other_data/`: samples for other explorations
  - `nisar_geotiffs/`: converted GeoTIFFs
  - `nisar_granule_files/`: granule CSVs from ASF searches
  - `nisar_h5_scenes/`: downloaded `.h5` scenes
  - `s1wv_geotiffs/`: converted Sentinel-1 WV GeoTIFFs (GRD-like DN)
  - `s1wv_granule_files/`: vignette CSVs from CDSE searches
  - `s1wv_safe_files/`: downloaded WV vignettes (measurement `.tiff` + XMLs), one folder per product, from either source
  - `s1_grd_geotiffs/`: converted Sentinel-1 IW and EW GRD GeoTIFFs (sigma0, gamma0 or DN)
  - `s1_grd_granule_files/`: scene CSVs from CDSE searches, named for the product type (`IW_GRDH` or `EW_GRDM`)
  - `s1_grd_safe_files/`: downloaded IW and EW GRD files (measurement `.tiff` + XMLs), one folder per product
- `notebooks/`: Jupyter notebooks (outputs should be stripped before committing)
- `archive/`: old snippets, miscellaneous code used only in local, throw-away tests (git-ignored)

Large source documents, licensed datasets, private materials, and downloaded research PDFs should not be committed to this repository unless they are clearly approved for redistribution.

# Notebook Hygiene
TODO: strip notebook outputs before commit (nbstripout filter or `.githooks/pre-commit`).

# Linting and Formatting
This project uses [Ruff](https://docs.astral.sh/ruff/) for both linting and code
formatting. Ruff is declared in the `dev` dependency group, so `uv sync` installs it
automatically.

Check the repository for lint issues:

```bash
uv run ruff check .
```

Apply the safe automatic fixes Ruff can make for the enabled rules:

```bash
uv run ruff check --fix .
```

Format the code:

```bash
uv run ruff format .
```

Verify formatting without editing files — handy as a pre-PR check:

```bash
uv run ruff format --check .
```

# NISAR Data Access
All commands below must be run from the repository root. `uv sync` installs the `sar_toolbox` package into the environment in editable mode, along with its commands (`nisar-access`, `alos2-search`, `sar-setup`, …; see `[project.scripts]` in `pyproject.toml`), so they and `import sar_toolbox` work from any directory once the environment is active (`uv run <command>`, or just `<command>` with `.venv` activated). Each command is the same as `python -m sar_toolbox.<sensor>.<step>`; `.env` and `data/` are read from and written to the repository root, or set `SAR_TOOLBOX_DATA_DIR` in `.env` to put downloads and outputs in another folder.

## Set up Earthdata Credentials
The code in this repo requires an Earthdata access token, for every download from ASF (NISAR, and Sentinel-1 WV by default). Tokens last 60 days. To generate a token follow these steps:
1. Open `.env` (created by `sar_toolbox.utils.setup`; or run `cp .env.default .env`)
2. Go to: https://urs.earthdata.nasa.gov/ and login (or create an account)
3. Go to the **Generate Token** tab
4. Click the **Generate Token** button
5. Copy the Token and paste it into the `.env` file's `EARTHDATA_TOKEN`.
6. In the `.env` set the `EARTHDATA_TOKEN_DATE` to the date the token was generated

Before downloading, the Sentinel-1 WV commands check when your token expires (read from the token itself, or `EARTHDATA_TOKEN_DATE` + 60 days): an expired token stops the run with these steps, and one expiring within 7 days prints a warning.

For Sentinel-1 WV, your Earthdata account also has to accept the license for ASF's Sentinel-1 data, once. Until it does, downloads fail with a message that says so and links to the approval page; approve it while logged in to https://urs.earthdata.nasa.gov (it's also under **Applications → Authorized Apps / EULAs** in your profile).

## Define AOIs
The search and download features of this repository depend on AOIs, currently defined by bounding boxes. AOI information should be stored in the git-ignored `sar_toolbox/utils/aois.py` (or, for an installed copy, in `aois.py` in the data folder; see [Installing in another Python environment](#installing-in-another-python-environment)). A few test AOIs (wva-test-area, drc-test-area, indian-ocean-test-area, s1wv-timor-sea-test-area) defined in sar_toolbox/utils/variables.py are always available; an AOI in aois.py with the same name overrides them. Entry format, either a bounding box or a point with a buffer:
- `"aoi-name": {"bbox": "min_lon,min_lat,max_lon,max_lat"},`
- `"aoi-name": {"point": "lon,lat", "buffer_km": 10},`: the bbox is computed as a square `buffer_km` around the point (in the point's UTM zone). If an entry has both, the point and buffer take precedence.

You can append the file directly following that format, or you can run the following code to generate one from bounds or a point plus a km buffer:
```bash
uv run sar-aoi
```

## Products
`nisar-access` and the GeoTIFF conversion support `GSLC`, `GCOV` (default), `GUNW`, `SME2`.
- `--db` applies to GSLC/GCOV only.
- `nisar-search` will also accept `GOFF` (search only; not currently supported by the geotiff conversion).


## Search, download, and convert NISAR data

```bash
uv run nisar-access --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
```
Flags:
- `--product`
- `--polarization POL [POL ...]`: one GeoTIFF per polarization; defaults per product, polarization options may not be consistent by collection
    - Can also be declared as `--pol`
    - GCOV: `HHHH`, `HVHV`, `VVVV`
    - GSLC/GUNW: `HH`, `HV`
- `--frequency A|B`: Frequency A products are higher resolution, but also larger files. Defaults to Frequency B.
    - Can also be declared as `--freq`
- `--db`: applies to GSLC/GCOV only.
- `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: apply a Lee, Kuan or refined Lee speckle filter (GSLC/GCOV only). Lee and Kuan take an optional odd window size (default 5, i.e. 5×5); refined Lee uses 7×7 windows aligned with edges. Adds `_lee<WINDOW>`, `_kuan<WINDOW>` or `_refined-lee7` to the file name. It assumes each product's speckle level, `speckle_enl` in `NISAR_PROCESSING_INFO` (GCOV ~4 for frequency A, ~28 for B, measured; GSLC 1). See `sar_toolbox/processing/speckle.py`.
- `--crop`: crops the output GeoTIFF to the AOI bbox (defaults to keeping the full scene).
- `--crs EPSG:CODE`: reprojects the output GeoTIFF, e.g. `EPSG:4326` or `EPSG:3857` (defaults to the scene's own CRS, usually UTM). The code is added to the file name, e.g. `_epsg4326`.
- `--keep-h5`: by default each downloaded `.h5` is deleted after converting
- `--out-dir`: a user defined path to an output directory, if not defined geotiffs will be written to `data/nisar_geotiffs/`
- `--overwrite`: reconvert even if the GeoTIFF already exists (e.g. after changing an AOI's bbox or `buffer_km`)
- `--workers N`: scenes processed in parallel (default 4, and recommend limiting to 4 or less). Speeds up remote reads near-linearly; whole-file downloads share bandwidth, so they gain little, and each needs ~6 GB of disk at once.

How the data is fetched: each `.h5` is several GB, but `nisar-access` only needs one band from it. When that band is small, it is read directly from ASF over HTTP instead of downloading the whole file:

For GCOV, the switch is the number of pixels read: output pixels (crop or full scene, at 10 m for frequency A or 80 m for B) × number of polarizations. Up to 60 Mpx the bands are read remotely; above that the whole `.h5` is downloaded.

| GCOV, one polarization | `--crop` (20 km AOI) | uncropped |
|---|---|---|
| Frequency A | ~4 Mpx: read remotely (~15 s/scene) | ~1,100 Mpx: download whole `.h5` (~80-100 s/scene) |
| Frequency B | ~0.06 Mpx: read remotely (~6 s/scene) | ~18 Mpx: read remotely (~12 s/scene) |

Remote reads are many small sequential requests, so their time grows with the pixels read: about 10 s + 0.9 s per million pixels (a 50 km AOI at frequency A is ~25 Mpx, ~40 s), versus ~80-100 s to download a whole `.h5` whatever is used from it. The crossover is near 80 Mpx; the 60 Mpx limit is `NISAR_REMOTE_MAX_PIXELS` in `sar_toolbox/nisar/config.py`. Times are from test scenes at ~65 MB/s. Other products read crops remotely and download full scenes. If a scene's `.h5` is already in `data/nisar_h5_scenes/` (e.g. from `--keep-h5`), it is used instead, and deleted afterwards unless `--keep-h5` is given.

### Step-by-step runs

1. Search the ASF API. Writes a CSV file to `data/nisar_granule_files/`.
    ```bash
    uv run nisar-search --processing-level PROCESSING_LEVEL --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
    OR use an ad-hoc bbox, with an optional `--location` label in the filename:
    ```bash
    uv run nisar-search --processing-level PROCESSING_LEVEL --bbox 'MIN_LON,MIN_LAT,MAX_LON,MAX_LAT' --location LABEL --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
2. Download the NISAR H5 scenes in `data/nisar_h5_scenes/`. Scenes already on disk are skipped.
    ```bash
    uv run nisar-download --granule-file GRANULE_LIST.csv
    ```
    `--granule-file` is required; a bare filename is looked up in `data/nisar_granule_files/`. `--granule NAME [NAME ...]` downloads only those granules from the CSV. `--workers N` sets how many granules download at once (default 4), with a progress bar.
3. Convert H5 to GeoTIFF in `data/nisar_geotiffs/`.
    ```bash
    uv run nisar-convert --h5 PATH/TO/H5_FILE.h5 [H5_FILE2.h5 ...]
    ```
    Flags:
    - `--polarization`
        - Can also be declared as `--pol`
    - `--frequency A|B`: defaults to B
        - Can also be declared as `--freq`
    - `--db`
    - `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: speckle filter, as above
    - `--bbox MIN_LON MIN_LAT MAX_LON MAX_LAT --aoi-name NAME`: crop, required with bbox. `--h5` also accepts ASF download URLs (the `URL` column of the search CSV), which with `--bbox` reads just that area without downloading the file.
    - `--remove-h5`
    - `--out-dir`
    - `--overwrite`
    - `--crs EPSG:CODE`: reproject the output (defaults to the scene's own CRS)
    - `--inspect`: print the H5 structure instead of converting

# PALSAR-2 Data Access
ALOS-2 PALSAR-2 ScanSAR L2.2 scenes (Aug 2014 to present) are read from JAXA's public S3 bucket, so no credentials are needed. Searches use the same AOIs as NISAR (see Define AOIs above). All commands below must be run from the repository root.

JAXA's free ScanSAR archive mostly covers tropical land, coasts and polar regions; open ocean and much of the US, Europe and the Middle East are rarely or never observed, so an empty search is common outside those areas.

Any product or figure using this data must credit JAXA (see: `ALOS2_ATTRIBUTION` in `sar_toolbox/alos2/config.py`).

## Beam Modes
- `WBD`, `WWD`, `VBD`: HH and HV
- `WBS`, `WWS`: HH only; HV is skipped for these scenes


## Search, download, and convert PALSAR-2 data

```bash
uv run alos2-access --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
```
Flags:
- `--mode MODE [MODE ...]`: only these beam modes (defaults to all)
- `--polarization POL [POL ...]`: `HH` and/or `HV`, one GeoTIFF per polarization (defaults to both)
    - Can also be declared as `--pol`
- `--db`: write gamma0 in dB
- `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: apply a Lee, Kuan or refined Lee speckle filter. Lee and Kuan take an optional odd window size (default 5, i.e. 5×5); refined Lee uses 7×7 windows aligned with edges. Adds `_lee<WINDOW>`, `_kuan<WINDOW>` or `_refined-lee7` to the file name. It assumes L2.2's measured speckle level, `ALOS2_SPECKLE_ENL` (7, the median over open sea; it varies from ~5.5 to ~9.5 across the swath); masked pixels are left out of the filter. See `sar_toolbox/processing/speckle.py`.
- `--mask`: set layover, shadow and invalid pixels to NaN (also downloads each scene's `_MSK.tif`)
- `--crop`: crops the output GeoTIFF to the AOI bbox (defaults to keeping the full scene)
- `--crs EPSG:CODE`: reprojects the output GeoTIFF, e.g. `EPSG:4326` or `EPSG:3857` (defaults to the scene's own UTM zone). The code is added to the file name, e.g. `_epsg4326`.
- `--keep-tif`: by default each downloaded source `.tif` is deleted after converting
- `--out-dir`: a user defined path to an output directory, if not defined geotiffs will be written to `data/alos2_geotiffs/`
- `--overwrite`: reconvert even if the GeoTIFF already exists (e.g. after changing an AOI's bbox or `buffer_km`)
- `--workers N`: scenes processed in parallel (default 4, and recommend limiting to 4 or less). Speeds up remote reads; whole-file downloads share bandwidth.

How the data is fetched: JAXA's L2.2 files are Cloud-Optimized GeoTIFFs (~400 MB per polarization), so with `--crop` only the tiles covering the AOI are read over HTTP instead of downloading whole files, as long as the crop is ≤ 50 Mpx per file (~175 km box at 25 m; `ALOS2_REMOTE_MAX_PIXELS` in `sar_toolbox/alos2/config.py`). A 20 km AOI takes ~1.5 s per scene for HH + HV + mask, versus ~35 s to download the whole files (JAXA's bucket downloaded at ~24 MB/s in testing). The mask (~1 MB) is always downloaded whole. Uncropped scenes, and crops above the limit, download whole files. If a source `.tif` is already in `data/alos2_tif_scenes/` (e.g. from `--keep-tif`), it is used instead, and deleted afterwards unless `--keep-tif` is given.

### Step-by-step runs

1. Search JAXA's S3 archive. Writes a CSV file to `data/alos2_granule_files/`.
    ```bash
    uv run alos2-search --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
    OR use an ad-hoc bbox, with an optional `--location` label in the filename:
    ```bash
    uv run alos2-search --bbox 'MIN_LON,MIN_LAT,MAX_LON,MAX_LAT' --location LABEL --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
    `--mode MODE [MODE ...]` limits the search to those beam modes, and `--polarization HV` (or `--pol`) to dual-pol scenes.
2. Download the PALSAR-2 scenes to `data/alos2_tif_scenes/`. Scenes already on disk are skipped.
    ```bash
    uv run alos2-download --granule-file GRANULE_LIST.csv
    ```
    `--granule-file` is required; a bare filename is looked up in `data/alos2_granule_files/`. `--granule NAME [NAME ...]` downloads only those granules from the CSV. `--polarization` (can also be declared as `--pol`) picks `HH` and/or `HV` (defaults to both). `--mask` also downloads each scene's `_MSK.tif`, needed for `--mask` at conversion. `--workers N` sets how many files download at once (default 4), with a progress bar.
3. Convert the source tifs (DN) to calibrated gamma0 GeoTIFFs in `data/alos2_geotiffs/`. A bare filename is looked up in `data/alos2_tif_scenes/`.
    ```bash
    uv run alos2-convert --tif SCENE_HH_SLP.tif [SCENE_HV_SLP.tif ...]
    ```
    Flags:
    - `--db`
    - `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: speckle filter, as above
    - `--mask`: needs the scene's `_MSK.tif` (download it with `alos2-download --mask`)
    - `--bbox MIN_LON MIN_LAT MAX_LON MAX_LAT --aoi-name NAME`: crop, required with bbox
    - `--remove-tif`
    - `--out-dir`
    - `--overwrite`
    - `--crs EPSG:CODE`: reproject the output (defaults to the scene's own UTM zone)
    - `--inspect`: print the tif's profile and tags instead of converting

# Sentinel-1 Wave Mode (WV) Data Access
Sentinel-1's Wave mode images the open ocean in small "vignettes" of about 20 × 20 km at ~5 m resolution, spaced ~100 km apart along the orbit and alternating between two incidence angles: WV1 (~23°) and WV2 (~37°). WV is only distributed as Level-1 SLC (`WV_SLC__1S`), not GRD, so it isn't in Earth Engine. Searches use the Copernicus Data Space Ecosystem (CDSE) catalogue, whose footprints locate every vignette in a product (ASF's catalogue keeps only one vignette's footprint per product). Downloads come from ASF by default: in tests (Dec 2026) it was ~5× faster per vignette than CDSE and far more consistent (median ~4–5 s vs ~23–47 s), with identical files. `--source cdse` downloads from CDSE instead. Searches use the same AOIs as NISAR (see Define AOIs above). All commands below must be run from the repository root.

Each WV product holds up to ~180 vignettes and is several GB, so only the vignettes that intersect the AOI are downloaded (~85–110 MB each), then multilooked and geocoded. Because the vignettes are far apart, a small AOI is often missed entirely; a larger AOI or longer date range helps.

Any product or figure using this data must credit Copernicus (see: `S1WV_ATTRIBUTION` in `sar_toolbox/s1wv/config.py`).

## Set up credentials
Searching needs no login. Downloading from ASF (the default) needs `EARTHDATA_TOKEN` and the accepted Sentinel-1 license (see Set up Earthdata Credentials above).

### Set up CDSE Credentials
Needed for Sentinel-1 IW/EW, and for WV with `--source cdse`. Downloading from CDSE needs a free CDSE account (https://dataspace.copernicus.eu/). Add your `CDSE_USERNAME` and `CDSE_PASSWORD` to `.env`. CDSE locks an account for a while after many logins in quick succession, so each run logs in once and reuses (and refreshes) that token for every download.

## Processing
`s1wv-convert` makes each vignette match what [Cerulean](https://github.com/SkyTruth/cerulean-cloud)'s model reads from Sentinel-1 IW GRDH: raw GRD digital numbers (DN), with no calibration, noise removal or speckle filtering.

1. **Multilook** |SLC|² to about IW GRDH resolution (`S1WV_GRD_RESOLUTION_M`, 20 m ground range × 22 m azimuth). Looks come from each vignette's pixel spacing, so WV1 gets fewer range looks than WV2.
2. **Scale to GRD-like DN.** Both GRD and WV SLC convert DN to β⁰ (radar brightness) with a single constant: β⁰ = DN² / A². So DN_GRD = √(multilooked |SLC|²) × A_GRD / A_SLC, with A_GRD = `S1_GRD_BETA0_CALIBRATION` (474, IW GRDH) and A_SLC from the vignette's calibration file (1001.15 in 2025 files). As in GRD, thermal noise is left in.
3. **Geocode** onto a north-up UTM grid with `S1WV_PIXEL_SIZE_M` (20 m) pixels, using a thin-plate spline through the annotation's tie points (sea level, so no terrain correction). Written as uint16 with 0 as nodata, like GRD, and named after the vignette's measurement file, e.g. `s1a-wv1-slc-vv-…-001.tif`.

Optional speckle filter, **`--lee [WINDOW]`**, **`--kuan [WINDOW]`** or **`--refined-lee`** (adds e.g. `_lee5`, `_kuan5` or `_refined-lee7` to the file name): a Lee, Kuan or refined Lee filter on linear intensity, in radar geometry before taking the amplitude and geocoding. Neither GRD nor Cerulean filters speckle, so it moves vignettes away from what the model was trained on. It needs the speckle level, as an equivalent number of looks (ENL). The nominal multilook count overstates it because neighbouring SLC pixels are correlated, so ENL is `S1WV_SPECKLE_ENL_FRACTION` (0.35) × the looks (~9 for a WV1 vignette's 5×5); change it in `sar_toolbox/s1wv/config.py` (lower smooths more). On test WV1 vignettes, a 5×5 Kuan filter cut speckle about 3× and kept vessel peaks (~0.5 dB lower), but it also damps real swell at wavelengths under ~300 m and partly fills in dark features such as wakes (and so slicks).

Brightness compared with IW GRD: WV2 (~37°) is inside IW's incidence range (30–46°), and its GRD-like DN on open ocean (median ~75–115 in tests) matches IW's. WV1 (~24°) is steeper than any part of an IW swath, so the sea is much brighter (median DN ~220–310) and often above 255, where Cerulean's 0–255 rescale clips it; slicks also show less contrast at WV1's incidence. A few products are HH rather than VV; see the `Polarization` column of the search CSV.

## Search, download, and convert WV data

```bash
uv run s1wv-access --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
```
Writes GRD-like DN (see Processing above). Flags:
- `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: apply a Lee, Kuan or refined Lee speckle filter; Lee and Kuan take an optional odd window size (default 5, i.e. 5×5), refined Lee uses 7×7 windows aligned with edges
- `--crs EPSG:CODE`: reprojects the output GeoTIFF, e.g. `EPSG:4326` or `EPSG:3857` (defaults to the vignette's UTM zone). The code is added to the file name, e.g. `_epsg4326`.
- `--keep-slc`: by default each downloaded measurement `.tiff` (~105 MB) is deleted after converting. The small annotation/calibration XMLs are always kept.
- `--out-dir`: a user defined path to an output directory, if not defined geotiffs will be written to `data/s1wv_geotiffs/`
- `--overwrite`: reconvert even if the GeoTIFF already exists (downloads the measurement file again if it was deleted)
- `--source asf|cdse`: where to download from (default `asf`)
- `--workers N`: vignettes processed in parallel. Default 8 from ASF, which publishes no limit (8 already filled a ~180 Mbit/s connection in tests); default and maximum 4 from CDSE, its per-user limit on concurrent downloads

Vignettes whose GeoTIFF already exists are skipped without downloading. ASF requests that fail (dropped connections, timeouts, rate limiting, server errors) are retried up to 4 times with increasing waits. Vignettes that still fail are listed at the end; to try CDSE for them, run the same command again with `--source cdse` (vignettes already done are skipped). With `--source cdse`, vignettes in products CDSE lists as offline (archived) are skipped; ASF isn't affected.

### Step-by-step runs

1. Search the CDSE catalogue. Writes a CSV file, one row per vignette intersecting the AOI, to `data/s1wv_granule_files/`.
    ```bash
    uv run s1wv-search --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
    OR use an ad-hoc bbox, with an optional `--location` label in the filename:
    ```bash
    uv run s1wv-search --bbox 'MIN_LON,MIN_LAT,MAX_LON,MAX_LAT' --location LABEL --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
2. Download the vignettes to `data/s1wv_safe_files/<product>/`, laid out like the product's `.SAFE` (measurement `.tiff` plus its annotation and calibration XMLs). Files already on disk are skipped.
    ```bash
    uv run s1wv-download --granule-file VIGNETTE_LIST.csv
    ```
    `--granule-file` is required; a bare filename is looked up in `data/s1wv_granule_files/`. `--granule NAME [NAME ...]` downloads only vignettes from those products in the CSV. `--source asf|cdse` chooses where to download from (default `asf`); vignettes that fail at ASF after retries are listed at the end, to rerun with `--source cdse`. `--workers N` sets how many vignettes download at once (default 8 from ASF, 4 from CDSE, which allows at most 4), with a progress bar.
3. Convert the measurement files to GRD-like DN GeoTIFFs in `data/s1wv_geotiffs/`. A bare filename is looked up in `data/s1wv_safe_files/*/measurement/`.
    ```bash
    uv run s1wv-convert --tiff s1a-wv1-slc-vv-...-001.tiff [...]
    ```
    Flags:
    - `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: speckle filter, as above
    - `--remove-slc`
    - `--out-dir`
    - `--overwrite`
    - `--crs EPSG:CODE`: reproject the output (defaults to the vignette's UTM zone)
    - `--inspect`: print the vignette's annotation summary (swath, polarization, incidence, spacing) instead of converting

# Sentinel-1 IW and EW GRD Data Access
Sentinel-1's two wide-swath modes, as Ground Range Detected (GRD) scenes from the Copernicus Data Space Ecosystem (CDSE):
- **Interferometric Wide swath (IW)**, `IW_GRDH`: a ~250 km swath at 10 m pixels (~20 × 22 m resolution). It's Sentinel-1's main mode over land and most coastal seas, and what Earth Engine, Cerulean and Global Fishing Watch use.
- **Extra Wide swath (EW)**, `EW_GRDM`: a ~400 km swath at 40 m pixels (~93 × 87 m resolution), mostly over polar seas and sea ice, where it's usually HH + HV.

Both are read from CDSE's Cloud-Optimized GeoTIFF copy of the archive (`IW_GRDH_1S-COG`, `EW_GRDM_1S-COG`), which can be read in parts over HTTP, so crops don't need whole files. Searches use the same AOIs as NISAR (see Define AOIs above). Logging in works as for WV (see [Set up CDSE Credentials](#set-up-cdse-credentials)). All commands below must be run from the repository root.

Any product or figure using this data must credit Copernicus (see: `S1_ATTRIBUTION` in `sar_toolbox/s1grd/config.py`).

## Processing
Each polarization (VV + VH or HH + HV) is its own measurement file and becomes its own GeoTIFF. `s1-grd-convert` writes noise-removed sigma0 by default. It works in radar geometry, in blocks of rows, so whole scenes don't need to fit in memory:

1. **Calibrate** to sigma0 with the product's calibration tables: σ⁰ = DN² / A_σ². With `--gamma0`, γ⁰ = DN² / A_γ² instead: σ⁰ / cos(incidence angle), on the ellipsoid, with no terrain flattening.
2. **Speckle filter** (optional, `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`). It runs at this point, before noise removal, because speckle is purely multiplicative only while the noise is still in. It uses the measured speckle level over open sea: an ENL of 5.1 for IW (`S1IW_GRD_SPECKLE_ENL`) and 12 for EW (`S1EW_GRD_SPECKLE_ENL`), in `sar_toolbox/s1grd/config.py`.
3. **Remove thermal noise**: subtract the calibrated noise, noise / A². The noise comes from the range noise vectors times the azimuth noise vectors, which removes the subswath scalloping in EW and IW cross-pol. Products from before 2018 (IPF < 2.9) have range vectors only. Where the noise exceeds the signal, values are raised to `MIN_BACKSCATTER` (10⁻⁵, i.e. −50 dB), so they stay valid, very dark pixels.
4. **Geocode** onto a north-up grid, with a thin-plate spline through the annotation's tie points and bilinear resampling. The grid is the UTM zone of the scene's centre (or of the AOI's, with `--crop`), at the product's own pixel size: 10 m for IW, 40 m for EW. It is aligned to multiples of the pixel size, so scenes and crops from different dates line up pixel for pixel. There is no terrain correction: sea level is exact, but ground at height h shifts by about h / tan(incidence angle) (~140 m for 100 m of height at 35°). On a test crop over Cantarell, platforms that CFAR found in IW VH and VV were a median 21–25 m from NISAR's detections of the same platforms.

**Cross-pol over calm sea is below the noise floor.** In test IW scenes, VH over open sea was −36 to −40 dB, 8–9 dB under the noise. After noise removal, about half of those pixels sit at the −50 dB floor and the rest is mostly leftover noise. Co-pol (VV, HH) is well above the noise. Ships, platforms and other bright targets stand out in both.

**`--dn`** writes the product's own digital numbers instead: uint16 with 0 as nodata, uncalibrated and with the thermal noise left in. That is what [Cerulean](https://github.com/SkyTruth/cerulean-cloud)'s model reads from GRD. The speckle filter still works on it (`s1wv-convert` makes WV vignettes match this). β⁰ = DN² / A², with A constant across a scene but different for each satellite. In 2026 IW products A is 449.6 on S1C and 507.6 on S1D, so the same backscatter is ~1 dB brighter in S1D DN. The GeoTIFF's `UNITS` tag records the scene's A.

Output files are named `<product>_<POL>_<sigma0|gamma0|dn>[_lee5][_dB][_epsg<CODE>][_<aoi>].tif`, e.g. `S1D_IW_GRDH_1SDV_20261004T120020_…_COG_VH_sigma0_dB.tif`. Each GeoTIFF's tags record the scene, mission, mode, polarization, pass, start time, mid-swath incidence angle, the processor (IPF) version, units, calibration and speckle filter.

A whole IW scene is about 28,000 × 24,000 pixels: 2.2 GB as float32 sigma0. In testing it converted in ~40 s, using ~2 GB of memory; an EW scene (12,000 × 12,500) took ~8 s. Compression and warping use all CPU cores.

## Search, download, and convert IW or EW data

```bash
uv run s1-grd-access --mode iw --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD --crop
uv run s1-grd-access --mode ew --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD --crop
```
Writes noise-removed sigma0 (see Processing above). Flags:
- `--mode iw` or `--mode ew` (required): IW GRDH or EW GRDM
- `--polarization POL [POL ...]`: `VV`, `VH`, `HH` and/or `HV`, one GeoTIFF per polarization (defaults to every polarization in the scene; ones a scene doesn't have are skipped)
    - Can also be declared as `--pol`
- `--gamma0`: write gamma0 instead of sigma0 (adds `_gamma0` in place of `_sigma0`)
- `--dn`: write the product's own DN, uncalibrated and with noise left in, as Cerulean reads it (adds `_dn`)
- `--db`: write sigma0 or gamma0 in dB (not with `--dn`)
- `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: apply a Lee, Kuan or refined Lee speckle filter. Lee and Kuan take an optional odd window size (default 5, i.e. 5×5); refined Lee uses 7×7 windows aligned with edges. Adds `_lee<WINDOW>`, `_kuan<WINDOW>` or `_refined-lee7` to the file name. See `sar_toolbox/processing/speckle.py`.
- `--crop`: crops the output GeoTIFF to the AOI bbox (defaults to keeping the full scene)
- `--crs EPSG:CODE`: reprojects the output GeoTIFF, e.g. `EPSG:4326` or `EPSG:3857` (defaults to the UTM zone of the scene's centre, or of the AOI's with `--crop`). The code is added to the file name, e.g. `_epsg4326`.
- `--keep-tiff`: by default each downloaded measurement `.tiff` is deleted after converting. The small XMLs are always kept.
- `--out-dir`: a user defined path to an output directory, if not defined geotiffs will be written to `data/s1_grd_geotiffs/`
- `--overwrite`: reconvert even if the GeoTIFF already exists (e.g. after changing an AOI's bbox or `buffer_km`)
- `--workers N`: scenes processed in parallel (default and maximum 4, CDSE's per-user limit on concurrent downloads)

How the data is fetched: each polarization's measurement file is ~430–590 MB for IW and ~110–170 MB for EW. With `--crop`, only the tiles covering the AOI are read over HTTP, as long as the crop is at most `S1IW_GRD_REMOTE_MAX_PIXELS` (100 Mpx, a 100 km box at 10 m) or `S1EW_GRD_REMOTE_MAX_PIXELS` (25 Mpx, a 200 km box at 40 m) per file. In testing, a 40 km AOI took ~10 s per IW scene for VV + VH (four scenes in 34 s with 4 workers). Downloading a whole IW file took 27–130 s; CDSE ran at 2.5–19 MB/s. Uncropped scenes, and crops above the limit, download whole files to `data/s1_grd_safe_files/<product>/`. Each polarization's annotation, calibration and noise XMLs (~3.5 MB) and the product's `manifest.safe` are always downloaded there and kept. If a measurement `.tiff` is already there (e.g. from `--keep-tiff`), it is used instead of reading remotely, and deleted afterwards unless `--keep-tiff` is given.

Things to know:
- A pass is cut into products ("slices") of ~25–30 s for IW (~170 km along track) and ~1 min for EW. An AOI across the boundary between two slices is in both products, so it gets two crops, each covering part of it, sometimes only a sliver. They aren't mosaicked.
- When CDSE has reprocessed a product, the search keeps only the most recently published copy.
- Scenes whose GeoTIFFs already exist are skipped without downloading. Offline products are listed by the search and skipped.

### Step-by-step runs
Only the search takes `--mode`. Its CSV is named for the product type (`S1_IW_GRDH_1S-COG_…` or `S1_EW_GRDM_1S-COG_…`), and download and convert go by the product names.

1. Search the CDSE catalogue. Writes a CSV file, one row per product intersecting the AOI, to `data/s1_grd_granule_files/`.
    ```bash
    uv run s1-grd-search --mode iw --aoi AOI_NAME --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
    OR use an ad-hoc bbox, with an optional `--location` label in the filename:
    ```bash
    uv run s1-grd-search --mode iw --bbox 'MIN_LON,MIN_LAT,MAX_LON,MAX_LAT' --location LABEL --sd YYYY-MM-DD --ed YYYY-MM-DD
    ```
    `--polarization POL [POL ...]` (or `--pol`) keeps only scenes with all of those polarizations, e.g. `--pol VH`.
2. Download the scenes to `data/s1_grd_safe_files/<product>/`, laid out like the product's `.SAFE`: each polarization's measurement `.tiff` plus its XMLs, and `manifest.safe`. Files already on disk are skipped.
    ```bash
    uv run s1-grd-download --granule-file GRANULE_LIST.csv
    ```
    `--granule-file` is required; a bare filename is looked up in `data/s1_grd_granule_files/`. `--granule NAME [NAME ...]` downloads only those products in the CSV. `--polarization` (can also be declared as `--pol`) picks polarizations (defaults to all of each scene's). `--workers N` sets how many scenes download at once (default and maximum 4, CDSE's per-user limit), with a progress bar.
3. Convert the measurement files to GeoTIFFs in `data/s1_grd_geotiffs/`. A bare filename is looked up in `data/s1_grd_safe_files/*/measurement/`. The mode, and with it the pixel size and speckle ENL, comes from the file name.
    ```bash
    uv run s1-grd-convert --tiff s1d-iw-grd-vh-...-002-cog.tiff [...]
    ```
    Flags:
    - `--gamma0` or `--dn`, and `--db`, as above
    - `--lee [WINDOW]`, `--kuan [WINDOW]` or `--refined-lee`: speckle filter, as above
    - `--bbox MIN_LON MIN_LAT MAX_LON MAX_LAT --aoi-name NAME`: crop, required with bbox
    - `--remove-tiff`
    - `--out-dir`
    - `--overwrite`
    - `--crs EPSG:CODE`: reproject the output (defaults to the UTM zone of the scene's centre, or the crop's)
    - `--inspect`: print the measurement file's annotation summary (mission, mode, polarization, size, incidence) instead of converting

# Target Detection (CFAR)

`sar-cfar` finds vessels and offshore infrastructure in converted GeoTIFFs from any sensor here, with the constant false alarm rate (CFAR) detector [Global Fishing Watch](https://globalfishingwatch.org/) used to map industrial activity at sea from Sentinel-1 ([Paolo et al. 2024, *Nature*](https://doi.org/10.1038/s41586-023-06825-8); [code](https://github.com/GlobalFishingWatch/paper-industrial-activity/tree/main/detector)). GFW's version runs on Google Earth Engine; this is a numpy port of its `Detector.detect`, with GFW's vessel settings as the defaults:

1. **Background** of each pixel: the mean and standard deviation of linear intensity over a square ring around it, from 200 m (`--window-inner-m`) to 600 m (`--window-outer-m`) away. Both are half-widths, as in GFW's `window_inner` / `window_outer`.
2. **Candidates**: pixels at least 22 standard deviations (`--threshold`) above that mean.
3. **Targets**: candidates within 2 × 60 m (`--dilation-m`) of each other are merged, and each target is placed at the centroid of its candidates grown by 60 m, as GFW does by dilating and vectorizing.

Like GFW, it works at 20 m (`--resolution-m`): finer GeoTIFFs are averaged to about that first (2×2 for NISAR frequency A), and coarser ones are used as they are. It skips pixels within 500 m of the scene's no data (`--edge-buffer-m`, GFW's footprint buffer) and, with `--land-mask` (a local vector file of land polygons, e.g. OpenStreetMap land polygons), land and 1 km of shore (`--land-buffer-m`). Without a land mask, land is searched too, and bright land returns (towns, ports) are detected.

```bash
uv run sar-cfar --scene NISAR_..._freqA_HVHV.tif ALOS2..._HV_SLP_gamma0.tif
uv run sar-cfar --scene ... --land-mask ~/gis/land_polygons.gpkg
# GFW's fixed-infrastructure settings (it ran them on a median of many scenes)
uv run sar-cfar --scene ... --threshold 21 --window-inner-m 140 --window-outer-m 200 --dilation-m 45
# Only pixels of at least 0 dB can be candidates
uv run sar-cfar --scene ... --min-db 0
```

Each GeoTIFF gets a `<name>_cfar.geojson` next to it (or in `--out-dir`): one point per target, brightest-scoring first, with `n_pixels` and `area_m2` (its candidate pixels), `peak_db`, `background_db` (the ring mean at the peak), `contrast_db`, and `score` (the most standard deviations any of its candidate pixels stands above its own background, comparable to `--threshold`; it can come from a different pixel than `peak_db`). A `cfar` member records the source and settings. Inputs may be linear, dB or Sentinel-1 DN, on the scene's own projected grid (not reprojected with `--crs`).

Things to know:
- GFW tuned the threshold on Sentinel-1 IW VH at 20m: noise-removed sigma0 from Earth Engine (the closest match here is an unfiltered `s1-grd-access --mode iw` VH GeoTIFF, which `sar-cfar` averages from 10m to 20m). Other sensors, polarizations and resolutions have different sea clutter, so treat 22 as a starting point. Use cross-pol where there is one (NISAR `HVHV`, PALSAR-2 `HV`, Sentinel-1 `VH` or `HV`): the sea clutter is darker there, and targets stand out more.
- `--min-db DB` (off by default, not in GFW's method) lets only pixels at least that bright be candidates, e.g. `--min-db 0` for σ⁰ ≥ 0 dB. Over very dark sea, the ring's standard deviation is so small that faint bumps pass the test, and this keeps them out. It's compared in the GeoTIFF's own backscatter (γ⁰ for ALOS-2 and NISAR GCOV), after averaging to 20m, and it can't be used on DN GeoTIFFs. The right value depends on the sensor and polarization. 
- Speckle filtering before detection changes the clutter statistics the threshold was tuned for, the filter smooths uniform sea, so the background's standard deviation shrinks and 22 standard deviations becomes a much smaller jump in brightness. Expect extra detections where nothing is visible. Run `sar-cfar` on unfiltered GeoTIFFs unless you re-tune the threshold against known targets; it warns when a GeoTIFF is filtered and records the filter in the output's `cfar` member. Filtering is opt-in and adds `_lee5`, `_kuan5` or `_refined-lee7` to the file name, so you can convert a scene twice: with a filter for viewing and without one for detection.
- Differences from GFW's Earth Engine version: ring statistics count only valid pixels (exact near no data, where GFW's fixed-area combination of two moving means isn't); no incidence-angle normalization (it doesn't change the test within a window); averaging to 20m is on linear intensity rather than dB; no Sentinel-1 border-noise footprint (the edge buffer stands in for it); land comes from a vector file instead of GFW's ocean raster. See `sar_toolbox/processing/cfar.py`.

# License
This work is licensed under the Apache License, Version 2.0. See LICENSE
