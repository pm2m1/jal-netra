"""Raster I/O: read SAR GeoTIFFs, crop to AOI, convert to dB, write outputs."""
from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import Affine
from rasterio.warp import transform_bounds
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT

EPS = 1e-10


@dataclass
class Scene:
    """One SAR acquisition, already cropped and in dB."""

    date: datetime
    co_db: np.ndarray                 # co-pol (HH or VV) backscatter, dB
    cross_db: np.ndarray | None       # cross-pol (HV or VH) backscatter, dB
    transform: Affine
    crs: object
    path: str = ""

    @property
    def pixel_area_m2(self) -> float:
        return abs(self.transform.a * self.transform.e)


_DATE_PATTERNS = [
    (re.compile(r"(20\d{2})(\d{2})(\d{2})T?\d{0,6}"), "%Y%m%d"),
    (re.compile(r"(20\d{2})-(\d{2})-(\d{2})"), "%Y-%m-%d"),
    (re.compile(r"(\d{2})([A-Z]{3})(20\d{2})", re.I), "%d%b%Y"),  # e.g. 05JUL2025 (IRS style)
]


def date_from_name(name: str) -> datetime:
    """Pull an acquisition date out of a product file name."""
    for pat, fmt in _DATE_PATTERNS:
        m = pat.search(name)
        if not m:
            continue
        try:
            if fmt == "%d%b%Y":
                return datetime.strptime("".join(m.groups()).upper(), "%d%b%Y")
            if fmt == "%Y-%m-%d":
                return datetime.strptime("-".join(m.groups()), fmt)
            return datetime.strptime("".join(m.groups()[:3]), fmt)
        except ValueError:
            continue
    raise ValueError(f"Could not find a date in file name: {name}. Rename it to include YYYYMMDD.")


def guess_mode(arr: np.ndarray) -> str:
    """Guess how backscatter is stored from its value range."""
    v = arr[np.isfinite(arr) & (arr != 0)]
    if v.size == 0:
        return "db"
    p1, p50, p99 = np.percentile(v, [1, 50, 99])
    if p1 < -5 and p99 < 15:
        return "db"
    if p50 < 1.5 and p99 < 50 and p1 >= 0:
        return "linear"
    return "dn"


def to_db(arr: np.ndarray, mode: str, dn_offset_db: float = 0.0) -> np.ndarray:
    arr = arr.astype(np.float32)
    nodata = ~np.isfinite(arr) | (arr == 0)
    if mode == "auto":
        mode = guess_mode(arr)
    if mode == "db":
        out = arr
    elif mode == "linear":
        out = 10.0 * np.log10(np.maximum(arr, EPS))
    elif mode == "dn":
        out = 20.0 * np.log10(np.maximum(arr, EPS)) - dn_offset_db
    else:
        raise ValueError(f"Unknown calibration mode {mode}")
    out = out.astype(np.float32)
    out[nodata] = np.nan
    return out


def utm_crs_for(lon: float, lat: float) -> str:
    zone = int((lon + 180) // 6) + 1
    return f"EPSG:{32600 + zone if lat >= 0 else 32700 + zone}"


def target_grid(cfg: dict):
    """Common analysis grid for the AOI: (crs, transform, width, height).

    Every scene is warped onto this grid so the season stack lines up pixel-for-pixel.
    """
    bbox = cfg["aoi"].get("bbox")
    if not bbox:
        return None
    grid = cfg.get("grid", {})
    res = float(grid.get("res", 20.0))
    crs = CRS.from_user_input(grid.get("crs") or utm_crs_for((bbox[0] + bbox[2]) / 2, (bbox[1] + bbox[3]) / 2))
    xmin, ymin, xmax, ymax = transform_bounds("EPSG:4326", crs, *bbox, densify_pts=21)
    xmin, ymax = np.floor(xmin / res) * res, np.ceil(ymax / res) * res
    width = int(np.ceil((xmax - xmin) / res))
    height = int(np.ceil((ymax - ymin) / res))
    return crs, Affine(res, 0, xmin, 0, -res, ymax), width, height


def read_scene(path: str | Path, cfg: dict) -> Scene:
    """Read a GeoTIFF, warp it onto the AOI grid and return a Scene in dB.

    Resampling is bilinear on the stored values. Keep grid.res close to the product
    resolution (EOS-04 MRS ~18 m, Sentinel-1 GRD ~10-20 m) so this does not bias dB averages.
    """
    path = Path(path)
    cal = cfg["calibration"]
    grid = target_grid(cfg)
    with rasterio.open(path) as src:
        nodata = src.nodata if src.nodata is not None else 0
        bands = [cal["co_band"]]
        if cal.get("cross_band", 0) and src.count >= cal["cross_band"]:
            bands.append(cal["cross_band"])
        if grid is None:
            data = src.read(bands).astype(np.float32)
            transform, crs = src.transform, src.crs
        else:
            crs, transform, width, height = grid
            with WarpedVRT(src, crs=crs, transform=transform, width=width, height=height,
                           resampling=Resampling.bilinear, nodata=nodata,
                           src_nodata=nodata) as vrt:
                data = vrt.read(bands).astype(np.float32)
        data[data == nodata] = 0
    co_db = to_db(data[0], cal["mode"], cal["dn_offset_db"])
    cross_db = to_db(data[1], cal["mode"], cal["dn_offset_db"]) if len(bands) > 1 else None
    return Scene(date_from_name(path.name), co_db, cross_db, transform, crs, str(path))


def inspect(path: str | Path) -> dict:
    """Print stats that tell you how the file stores backscatter."""
    with rasterio.open(path) as src:
        info = {"path": str(path), "crs": str(src.crs), "size": (src.width, src.height),
                "bands": src.count, "dtype": src.dtypes[0], "res": src.res,
                "nodata": src.nodata, "descriptions": src.descriptions, "bands_stats": []}
        for b in range(1, src.count + 1):
            a = src.read(b, out_shape=(min(src.height, 1024), min(src.width, 1024))).astype(np.float64)
            v = a[np.isfinite(a) & (a != 0)]
            if src.nodata is not None:
                v = v[v != src.nodata]
            pct = np.percentile(v, [1, 50, 99]).round(3).tolist() if v.size else None
            info["bands_stats"].append({"band": b, "p1_p50_p99": pct,
                                        "guess": guess_mode(v) if v.size else None})
    return info


def write_mask(path: str | Path, mask: np.ndarray, transform: Affine, crs) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", height=mask.shape[0], width=mask.shape[1],
                       count=1, dtype="uint8", crs=crs, transform=transform,
                       compress="deflate", nodata=255) as dst:
        dst.write(mask.astype(np.uint8), 1)


def write_float(path: str | Path, arr: np.ndarray, transform: Affine, crs, count_bands=None) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    bands = arr if arr.ndim == 3 else arr[None]
    with rasterio.open(path, "w", driver="GTiff", height=bands.shape[1], width=bands.shape[2],
                       count=bands.shape[0], dtype="float32", crs=crs, transform=transform,
                       compress="deflate", nodata=np.nan) as dst:
        dst.write(bands.astype(np.float32))
