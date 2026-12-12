"""Sentinel-1 (C-band, VV/VH) scenes onto the same grid as the EOS-04 stack.

Source: Microsoft Planetary Computer, collection `sentinel-1-rtc` (radiometrically
terrain-corrected gamma0, linear power, 10 m, cloud-optimized GeoTIFFs). Free and public:
blob URLs need a short-lived read token that the token API hands out without a login.

Why bother when we have EOS-04:
- More dates. Over Warangal, Jun-Nov 2025 has 30 scenes on two descending tracks
  (relative orbits 92 and 165), against 9 usable EOS-04 D_R dates.
- An independent second radar. Same physics (C-band), different sensor, polarisation
  (VV vs HH) and processing chain, so agreement is evidence and disagreement is a flag.
- It covers events EOS-04 missed: Cyclone Montha (29-30 Oct 2025) falls between the last
  EOS-04 date (27 Oct) and its next pass; Sentinel-1 flew on 31 Oct and 1 Nov.

What is written: one 2-band float32 GeoTIFF per day, band 1 = VV, band 2 = VH, linear
gamma0, nodata 0, already on the analysis grid. File name S1_YYYYMMDD_oNNN.tif (NNN =
relative orbit). The normal pipeline reads them with [calibration] mode = "linear"
(see config/warangal_s1.toml). Use ONE relative orbit per run: the two tracks look at
the ground from different angles, so mixing them adds geometry changes to the series.
"""
from __future__ import annotations

import datetime as dt
import json
import logging
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from shapely.geometry import box, shape

from .landcover import GDAL_HTTP, grid_bbox_wgs84
from .optical import stac_search

log = logging.getLogger("jalnetra")

STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"
TOKEN_URL = "https://planetarycomputer.microsoft.com/api/sas/v1/token/{collection}"
COLLECTION = "sentinel-1-rtc"
S1_NODATA = -32768.0


# ------------------------------------------------------------------------ search ----

def search_s1(bbox, start: str, end: str, url: str = STAC_URL, client=None,
              collection: str = COLLECTION) -> list[dict]:
    body = {"collections": [collection], "bbox": list(bbox), "datetime": f"{start}/{end}", "limit": 100}
    return stac_search(url, body, client)


def coverage(item: dict, bbox) -> float:
    """Share of the WGS84 bbox inside the item footprint."""
    aoi = box(*bbox)
    return float(shape(item["geometry"]).intersection(aoi).area / aoi.area)


def plan(items: list[dict], bbox, orbit: int = 0, min_cover: float = 0.95) -> dict:
    """Group items by relative orbit and day; pick one orbit.

    A day counts if its frames together cover >= min_cover of the bbox. orbit=0 picks the
    orbit with the most such days (ties: lower orbit number).
    """
    by: dict[int, dict[str, list[dict]]] = {}
    for it in items:
        p = it["properties"]
        by.setdefault(int(p["sat:relative_orbit"]), {}).setdefault(p["datetime"][:10], []).append(it)
    aoi = box(*bbox)
    summary, good = {}, {}
    for o, days in sorted(by.items()):
        ok, covs = {}, []
        for d, its in sorted(days.items()):
            foot = shape(its[0]["geometry"])
            for it in its[1:]:
                foot = foot.union(shape(it["geometry"]))
            cov = foot.intersection(aoi).area / aoi.area
            covs.append(cov)
            if cov >= min_cover:
                ok[d] = its
        good[o] = ok
        summary[o] = {"days": len(days), "full_cover_days": len(ok),
                      "max_cover": round(float(max(covs)), 3) if covs else 0.0}
    if not good:
        return {"orbit": None, "days": {}, "orbits": summary}
    if orbit == 0:
        orbit = max(good, key=lambda o: (len(good[o]), -o))
    return {"orbit": orbit, "days": good.get(orbit, {}), "orbits": summary}


# ------------------------------------------------------------------------ signing ----

class Signer:
    """Appends a Planetary Computer SAS token to blob URLs; refreshes it before expiry."""

    def __init__(self, collection: str = COLLECTION, url: str = TOKEN_URL, client=None):
        self.collection, self.url, self.client = collection, url, client
        self.token, self.expiry = None, 0.0

    def _refresh(self):
        import httpx
        cl = self.client or httpx.Client(timeout=30.0, headers={"User-Agent": "jalnetra/0.4 (academic)"})
        r = cl.get(self.url.format(collection=self.collection))
        r.raise_for_status()
        js = r.json()
        self.token = js["token"]
        exp = js.get("msft:expiry")
        try:
            self.expiry = dt.datetime.fromisoformat(exp.replace("Z", "+00:00")).timestamp() if exp else time.time() + 1800
        except ValueError:
            self.expiry = time.time() + 1800

    def __call__(self, href: str) -> str:
        if not href.startswith("http"):
            return href                                   # local file (tests, mirrors)
        if self.token is None or time.time() > self.expiry - 300:
            self._refresh()
        return href + ("&" if "?" in href else "?") + self.token


# ------------------------------------------------------------------------ reading ----

def read_linear(href: str, grid) -> np.ndarray:
    """One polarisation onto the grid, averaged in linear power. 0 = no data."""
    crs, tr, w, h = grid
    env = GDAL_HTTP if href.startswith("http") else {}
    with rasterio.Env(**env), rasterio.open(href) as src:
        src_nodata = src.nodata if src.nodata is not None else S1_NODATA
        with WarpedVRT(src, crs=crs, transform=tr, width=w, height=h, resampling=Resampling.average,
                       src_nodata=src_nodata, nodata=0) as vrt:
            a = vrt.read(1).astype("float32")
    a[~np.isfinite(a) | (a <= 0)] = 0
    return a


def _mosaic(items, key, grid, sign, retries=3):
    out = None
    for it in items:
        for attempt in range(retries):
            try:
                a = read_linear(sign(it["assets"][key]["href"]), grid)
                break
            except rasterio.errors.RasterioIOError as e:
                if attempt == retries - 1:
                    raise
                log.warning("read failed (%s); retrying", e)
                time.sleep(5 * (attempt + 1))
        out = a if out is None else np.where(out > 0, out, a)
    return out


def download(day_items: dict[str, list[dict]], grid, dest: str | Path, orbit: int, sign=None,
             skip_existing: bool = True) -> list[Path]:
    """Write S1_YYYYMMDD_oNNN.tif (VV, VH linear gamma0) for every day."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    sign = sign or Signer()
    crs, tr, w, h = grid
    written = []
    for day, its in sorted(day_items.items()):
        path = dest / f"S1_{day.replace('-', '')}_o{orbit:03d}.tif"
        if skip_existing and path.exists():
            log.info("%s exists, skipped", path.name)
            written.append(path)
            continue
        vv = _mosaic(its, "vv", grid, sign)
        vh = _mosaic(its, "vh", grid, sign)
        valid = float((vv > 0).mean())
        if valid < 0.5:
            log.warning("%s: only %.0f%% of the grid has data; skipped", day, 100 * valid)
            continue
        tmp = path.with_suffix(".part")
        with rasterio.open(tmp, "w", driver="GTiff", height=h, width=w, count=2, dtype="float32", crs=crs,
                           transform=tr, nodata=0, compress="deflate", predictor=3, tiled=True) as dst:
            dst.write(np.stack([vv, vh]))
            dst.set_band_description(1, "VV gamma0 (linear)")
            dst.set_band_description(2, "VH gamma0 (linear)")
            p = its[0]["properties"]
            dst.update_tags(source="Sentinel-1 RTC (Microsoft Planetary Computer), contains modified "
                                   "Copernicus Sentinel data", platform=p.get("platform", ""),
                            relative_orbit=str(orbit), orbit_state=p.get("sat:orbit_state", ""),
                            datetime=p["datetime"],
                            products=",".join(i["properties"].get("s1:product_identifier", i["id"]) for i in its))
        tmp.replace(path)
        log.info("%s  valid %.0f%%", path.name, 100 * valid)
        written.append(path)
    return written


def fetch(grid, start: str, end: str, dest: str | Path, orbit: int = 0, min_cover: float = 0.95,
          url: str = STAC_URL, client=None, sign=None, dry_run: bool = False) -> dict:
    bbox = grid_bbox_wgs84(grid)
    items = search_s1(bbox, start, end, url=url, client=client)
    pl = plan(items, bbox, orbit, min_cover)
    info = {"items": len(items), "min_cover": min_cover, "orbits": pl["orbits"], "orbit": pl["orbit"],
            "dates": sorted(pl["days"]), "files": []}
    if pl["orbit"] is not None and not pl["days"]:
        mc = pl["orbits"].get(pl["orbit"], {}).get("max_cover", 0)
        info["warning"] = (f"orbit {pl['orbit']} has no day covering >= {min_cover:.0%} of the AOI (best "
                           f"{mc:.0%}). Use --min-cover {max(mc - 0.02, 0):.2f} to take it with the uncovered part "
                           f"as no data.")
    if pl["orbit"] is None or dry_run:
        return info
    info["files"] = [str(p) for p in download(pl["days"], grid, dest, pl["orbit"], sign=sign)]
    (Path(dest) / "s1_items.json").write_text(json.dumps(
        {d: [i["id"] for i in its] for d, its in pl["days"].items()}, indent=1))
    return info
