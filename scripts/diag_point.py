"""Why is (or isn't) a spot detected as water? Prints the radar evidence at one point.

Usage:
  python scripts/diag_point.py 17.98998 79.58014 --scenes data/scenes_DR --out outputs_DR --config config/warangal.toml
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import transform as warp_xy

from jalnetra.config import load_config
from jalnetra.io import read_scene, target_grid

ap = argparse.ArgumentParser()
ap.add_argument("lat", type=float)
ap.add_argument("lon", type=float)
ap.add_argument("--scenes", default="data/scenes_DR")
ap.add_argument("--out", default="outputs_DR")
ap.add_argument("--config", default="config/warangal.toml")
ap.add_argument("--radius-m", type=float, default=150.0, help="disc radius for the median")
a = ap.parse_args()

cfg = load_config(a.config)
crs, tr, w, h = target_grid(cfg)
xs, ys = warp_xy("EPSG:4326", crs, [a.lon], [a.lat])
col, row = ~tr @ (xs[0], ys[0])
row, col = int(row), int(col)
print(f"Point {a.lat}, {a.lon} -> grid row {row}, col {col} (grid {h}x{w}, {tr.a:.0f} m)")
if not (0 <= row < h and 0 <= col < w):
    raise SystemExit("Point is outside the AOI grid.")

r = max(int(a.radius_m / tr.a), 1)
yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
disc = (yy ** 2 + xx ** 2) <= r * r
r0, r1, c0, c1 = row - r, row + r + 1, col - r, col + r + 1


def win(arr):
    sub = arr[r0:r1, c0:c1]
    return sub[disc[: sub.shape[0], : sub.shape[1]]]


thr = {}
sc = Path(a.out) / "scenes.csv"
if sc.exists():
    for _, s in pd.read_csv(sc).iterrows():
        thr[s["date"]] = (s["threshold_db"], s["cross_threshold_db"])

print(f"\n--- Raw scenes (calibrated, unfiltered), median in a {a.radius_m:.0f} m disc ---")
print(f"{'file':55s} {'cover%':>6s} {'HH dB':>7s} {'HV dB':>7s} {'thrHH':>6s} {'thrHV':>6s}")
for p in sorted(Path(a.scenes).rglob("*.tif")):
    s = read_scene(p, cfg)
    co = win(s.co_db)
    cov = 100 * np.isfinite(co).mean()
    hh = np.nanmedian(co) if cov else np.nan
    hv = np.nanmedian(win(s.cross_db)) if (cov and s.cross_db is not None) else np.nan
    t = thr.get(s.date.strftime("%Y-%m-%d"), (np.nan, np.nan))
    print(f"{p.name[:55]:55s} {cov:6.0f} {hh:7.1f} {hv:7.1f} {t[0]:6.1f} {t[1]:6.1f}")

print("\n--- Pipeline outputs at the point (disc mean) ---")
out = Path(a.out)
for m in sorted((out / "masks").glob("water_*.tif")):
    with rasterio.open(m) as src:
        print(f"{m.name:28s} water fraction in disc = {win(src.read(1)).mean():.2f}")
for name in ("water_frequency.tif", "tank_labels.tif"):
    f = out / name
    if f.exists():
        with rasterio.open(f) as src:
            v = win(src.read(1))
            if name.startswith("tank"):
                labs = np.unique(v[v > 0])
                print(f"{name:28s} tank labels in disc = {labs.tolist() or 'none'}")
            else:
                print(f"{name:28s} mean = {np.nanmean(v):.2f}, max = {np.nanmax(v):.2f}")

t = cfg["tanks"]
print(f"\nRules: water if HH < thrHH (or HV < thrHV in a bed); bed if frequency >= {t['min_frequency']}; "
      f"dropped as dark land if its calmest-date median HH > {t['water_median_max_db']} dB.")
