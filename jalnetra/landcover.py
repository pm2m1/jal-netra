"""Land cover for telling paddy from floods (ESA WorldCover 2021, 10 m).

Why: with a pre-monsoon reference date, every field that is flooded on purpose for
rice transplanting (Jul-Aug in Telangana) shows up as "new water". Radar cannot tell
a paddy field from a flooded field. Land cover can say where the cropland is:

  kind = "permanent_water"  >= 50 % WorldCover water/wetland: a lake the tank detector
                            missed or a shifted shoreline, not a flood
  kind = "cropland_water"   >= paddy_crop_frac cropland: most likely paddy (could also be
                            a flooded crop field; check before calling it either)
  kind = "flood"            everything else: new water on built-up land, grass, scrub,
                            bare ground or trees, which nobody floods on purpose

WorldCover is a 2021 map. Cropland boundaries change slowly, but new housing on old
farmland will be mislabelled.

Data: ESA WorldCover 10 m 2021 v200, CC-BY 4.0, (c) ESA WorldCover project / Contains
modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium.
"""
from __future__ import annotations

import json
import logging
import math
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from rasterio import features
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform_bounds
from shapely.geometry import mapping, shape

from .tanks import shp_transform

log = logging.getLogger("jalnetra")

WORLDCOVER_URL = ("https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
                  "ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")
CLASSES = {10: "tree", 20: "shrub", 30: "grass", 40: "cropland", 50: "built", 60: "bare",
           70: "snow", 80: "water", 90: "wetland", 95: "mangrove", 100: "moss"}
GDAL_HTTP = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif,.tiff,.TIF",
                 GDAL_HTTP_MAX_RETRY="5", GDAL_HTTP_RETRY_DELAY="3", VSI_CACHE="TRUE",
                 GDAL_HTTP_MULTIRANGE="YES", GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES")


def grid_from_outputs(out_dir: str | Path):
    """(crs, transform, width, height) of a pipeline output folder, from its water masks."""
    masks = sorted((Path(out_dir) / "masks").glob("water_*.tif"))
    if not masks:
        raise FileNotFoundError(f"No masks/water_*.tif in {out_dir}; run the pipeline first.")
    with rasterio.open(masks[0]) as src:
        return src.crs, src.transform, src.width, src.height


def grid_bbox_wgs84(grid) -> list[float]:
    crs, tr, w, h = grid
    x0, y1 = tr @ (0, 0)
    x1, y0 = tr @ (w, h)
    return list(transform_bounds(crs, "EPSG:4326", x0, y0, x1, y1, densify_pts=21))


def worldcover_tiles(bbox) -> list[str]:
    """3x3-degree tile names (lower-left corner) covering a WGS84 bbox."""
    w, s, e, n = bbox
    out = []
    for lat in range(int(math.floor(s / 3) * 3), int(math.ceil(n / 3) * 3), 3):
        for lon in range(int(math.floor(w / 3) * 3), int(math.ceil(e / 3) * 3), 3):
            out.append(f"{'N' if lat >= 0 else 'S'}{abs(lat):02d}{'E' if lon >= 0 else 'W'}{abs(lon):03d}")
    return out


def fetch_worldcover(grid, dest: str | Path, url: str = WORLDCOVER_URL) -> Path:
    """Read WorldCover onto the analysis grid (majority class per pixel) and save it."""
    crs, tr, w, h = grid
    out = np.zeros((h, w), np.uint8)
    for tile in worldcover_tiles(grid_bbox_wgs84(grid)):
        href = url.format(tile=tile)
        log.info("WorldCover %s", href)
        with rasterio.Env(**GDAL_HTTP), rasterio.open(href) as src, \
                WarpedVRT(src, crs=crs, transform=tr, width=w, height=h, resampling=Resampling.mode,
                          src_nodata=0, nodata=0) as vrt:
            v = vrt.read(1)
        out = np.where(out == 0, v, out)
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(dest, "w", driver="GTiff", height=h, width=w, count=1, dtype="uint8", crs=crs,
                       transform=tr, nodata=0, compress="deflate") as dst:
        dst.write(out, 1)
        dst.update_tags(source="ESA WorldCover 10m 2021 v200 (CC-BY 4.0)")
    return dest


def load_landcover(path: str | Path, grid) -> np.ndarray | None:
    p = Path(path) if path else None
    if not p or not p.exists():
        return None
    crs, tr, w, h = grid
    with rasterio.open(p) as src:
        if src.crs == crs and src.transform == tr and (src.width, src.height) == (w, h):
            return src.read(1)
        with WarpedVRT(src, crs=crs, transform=tr, width=w, height=h, resampling=Resampling.nearest) as vrt:
            return vrt.read(1)


def classify(fracs: dict, paddy_crop_frac: float) -> str:
    if fracs.get("water", 0) + fracs.get("wetland", 0) >= 0.5:
        return "permanent_water"
    if fracs.get("cropland", 0) >= paddy_crop_frac:
        return "cropland_water"
    return "flood"


def tag_floods(fc: dict, lc: np.ndarray, grid, paddy_crop_frac: float = 0.5) -> dict:
    """Add land-cover shares and `kind` to every flood polygon (in place); returns counts."""
    crs, tr, w, h = grid
    to_grid = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform
    by_date: dict[str, list[int]] = {}
    for i, f in enumerate(fc["features"]):
        by_date.setdefault(f["properties"].get("date", ""), []).append(i)
    counts: dict[str, int] = {}
    for idxs in by_date.values():           # polygons of one date never overlap
        shapes = [(mapping(shp_transform(to_grid, shape(fc["features"][i]["geometry"]))), k + 1)
                  for k, i in enumerate(idxs)]
        lab = features.rasterize(shapes, out_shape=(h, w), transform=tr, fill=0, dtype="int32",
                                 all_touched=False)
        for k, i in enumerate(idxs):
            px = lc[lab == k + 1]
            px = px[px > 0]
            n = max(px.size, 1)
            fr = {name: float((px == code).sum() / n) for code, name in CLASSES.items()}
            p = fc["features"][i]["properties"]
            p.update({"crop_frac": round(fr["cropland"], 2), "built_frac": round(fr["built"], 2),
                      "water_frac": round(fr["water"] + fr["wetland"], 2),
                      "kind": classify(fr, paddy_crop_frac) if px.size else "unknown"})
            counts[p["kind"]] = counts.get(p["kind"], 0) + 1
    return counts


def retag_outputs(out_dir: str | Path, landcover: str | Path, paddy_crop_frac: float = 0.5) -> dict:
    """Tag an existing output folder: floods.geojson kinds + scenes.csv flood_ha_noncrop."""
    import pandas as pd
    out = Path(out_dir)
    grid = grid_from_outputs(out)
    lc = load_landcover(landcover, grid)
    if lc is None:
        raise FileNotFoundError(f"{landcover} not found; run `jalnetra worldcover` first.")
    fc = json.loads((out / "floods.geojson").read_text())
    counts = tag_floods(fc, lc, grid, paddy_crop_frac)
    (out / "floods.geojson").write_text(json.dumps(fc))
    sc = out / "scenes.csv"
    if sc.exists():
        df = pd.read_csv(sc)
        px_ha = abs(grid[1].a * grid[1].e) / 1e4
        vals = []
        for d in df["date"]:
            m = out / "masks" / f"flood_{d.replace('-', '')}.tif"
            if m.exists():
                with rasterio.open(m) as src:
                    fm = src.read(1) == 1
                vals.append(round(float((fm & (lc != 40) & (lc != 80) & (lc != 90)).sum() * px_ha), 1))
            else:
                vals.append(0.0)
        df["flood_ha_noncrop"] = vals
        df.to_csv(sc, index=False)
    return counts
