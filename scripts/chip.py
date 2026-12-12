"""Radar picture of a small area on every date, to compare by eye with an optical image.

Usage:
  python scripts/chip.py 17.990 79.580 --km 3 --scenes data/scenes_DR --out outputs_DR --config config/warangal.toml
Writes chip_<lat>_<lon>.png: HH (dB) per date, with the pipeline's water mask outlined in cyan.
Dark = smooth surface (open water); bright = rough (land, plants, buildings, wind-ruffled water).
"""
from __future__ import annotations

import argparse
from collections import OrderedDict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from rasterio.warp import transform as warp_xy
from scipy.ndimage import uniform_filter

from jalnetra.config import load_config
from jalnetra.io import read_scene, target_grid

ap = argparse.ArgumentParser()
ap.add_argument("lat", type=float)
ap.add_argument("lon", type=float)
ap.add_argument("--km", type=float, default=3.0, help="side of the square, km")
ap.add_argument("--scenes", default="data/scenes_DR")
ap.add_argument("--out", default="outputs_DR")
ap.add_argument("--config", default="config/warangal.toml")
a = ap.parse_args()

cfg = load_config(a.config)
crs, tr, w, h = target_grid(cfg)
xs, ys = warp_xy("EPSG:4326", crs, [a.lon], [a.lat])
col, row = ~tr @ (xs[0], ys[0])
half = int(a.km * 500 / tr.a)
r0, r1 = max(int(row) - half, 0), min(int(row) + half, h)
c0, c1 = max(int(col) - half, 0), min(int(col) + half, w)

# One image per date: per pixel, take the frame that covers it (first finite value).
by_date: "OrderedDict[str, np.ndarray]" = OrderedDict()
for p in sorted(Path(a.scenes).rglob("*.tif")):
    s = read_scene(p, cfg)
    d = s.date.strftime("%Y-%m-%d")
    chip = s.co_db[r0:r1, c0:c1]
    by_date[d] = chip if d not in by_date else np.where(np.isfinite(by_date[d]), by_date[d], chip)


def ll(rr, cc):
    x, y = tr @ (c0 + cc, r0 + rr)
    lo, la = warp_xy(crs, "EPSG:4326", [x], [y])
    return la[0], lo[0]


n = len(by_date)
fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 4.6), dpi=110)
axes = np.atleast_1d(axes)
for ax, (d, chip) in zip(axes, by_date.items()):
    lin = np.nan_to_num(10 ** (chip / 10), nan=0.0)          # 3x3 mean in linear power to tame speckle
    sm = 10 * np.log10(np.maximum(uniform_filter(lin, 3), 1e-6))
    ax.imshow(np.clip(sm, -22, -2), cmap="gray", vmin=-22, vmax=-2)
    m = Path(a.out) / "masks" / f"water_{d.replace('-', '')}.tif"
    if m.exists():
        with rasterio.open(m) as src:
            wm = src.read(1)[r0:r1, c0:c1]
        ax.contour(wm == 1, levels=[0.5], colors="cyan", linewidths=0.8)
    ax.plot(int(col) - c0, int(row) - r0, "+", color="orange", ms=14, mew=2)
    ax.set_title(d)
    ny, nx = chip.shape
    ticks = [0, nx // 2, nx - 1]
    ax.set_xticks(ticks, [f"{ll(ny // 2, t)[1]:.3f}" for t in ticks], fontsize=7)
    ticks = [0, ny // 2, ny - 1]
    ax.set_yticks(ticks, [f"{ll(t, nx // 2)[0]:.3f}" for t in ticks], fontsize=7)
fig.suptitle(f"HH dB (black -22, white -2), cyan = detected water, + = {a.lat}, {a.lon}", fontsize=10)
fig.tight_layout()
out = Path(f"chip_{a.lat:.4f}_{a.lon:.4f}.png")
fig.savefig(out)
print("Wrote", out.resolve())
