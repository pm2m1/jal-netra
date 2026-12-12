"""Synthetic monsoon season of dual-pol SAR scenes with exact ground truth.

Purpose: test the pipeline end to end and compare methods *before* real data arrives.
It is not proof of real-world accuracy: the backscatter values below are typical
C-band textbook numbers, not measured Warangal statistics. Real validation needs
field visits and clear-sky optical comparisons (see README).

World model
-----------
* Land: smooth random field split into vegetation, bare soil, a city, and some
  always-dark land (sand, tarmac) as a deliberate false-alarm trap. Land gets
  brighter through the monsoon as soil moisture rises.
* Tanks: elliptical bowls. A tank's water level (0-1) rises through the season;
  water covers every bed pixel deeper than (1 - level).
* Permanent lakes and a river. One date has a river flood across the floodplain.
* Wind: on some dates a downwind half of some tanks is roughened, lifting co-pol
  water to near-land values and cross-pol a little.
* Rough urban lakes (v0.2): a few lakes beside the city whose open water is only
  about -14 dB (weeds, algae, ripples), with part of the bed under floating weeds
  (bright, not water). Modelled on Bhadrakali Lake in the real 2025 EOS-04 data, where
  the open water read -13 to -15 dB and the global detector missed it. Their outlines
  (plus every tank bed) are written to truth/lakes.geojson, like an OSM download.
* Speckle: multiplicative Gamma(L, 1/L) noise, independent per date and per pol.
"""
from __future__ import annotations

import json
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

from .io import target_grid, write_float, write_mask

# Typical C-band backscatter (dB): (co-pol, cross-pol)
CLASSES = {
    "water": (-22.0, -28.0),
    "veg": (-9.0, -15.0),
    "soil": (-13.0, -20.0),
    "city": (-3.0, -11.0),
    "dark_land": (-18.0, -24.5),
}
WIND_WATER = (-11.5, -24.0)
ROUGH_WATER = (-13.8, -20.5)     # open water of a weedy urban lake (measured-like, see docstring)
WEEDS = (-9.5, -15.5)            # floating weed mats inside the same lakes


def _field(rng, shape, sigma):
    f = gaussian_filter(rng.standard_normal(shape), sigma)
    return (f - f.mean()) / (f.std() + 1e-9)


def make_season(out_dir: str | Path, cfg: dict, n_dates: int = 13, n_tanks: int = 40,
                looks: float = 4.0, seed: int = 7, start: str = "2025-06-05",
                step_days: int = 12, flood_index: int = 7, wind_events: int = 10,
                n_rough_lakes: int = 3) -> dict:
    rng = np.random.default_rng(seed)
    crs, transform, w, h = target_grid(cfg)
    shape = (h, w)
    out = Path(out_dir)
    (out / "scenes").mkdir(parents=True, exist_ok=True)
    (out / "truth").mkdir(parents=True, exist_ok=True)
    yy, xx = np.mgrid[0:h, 0:w]

    # Land cover.
    lc = _field(rng, shape, 25)
    land = np.where(lc > 0.2, 1, 2)            # 1 veg, 2 soil
    cy, cx = h * 0.45, w * 0.5                 # "city" blob
    city = ((yy - cy) / (h * 0.08)) ** 2 + ((xx - cx) / (w * 0.07)) ** 2 < 1
    city &= _field(rng, shape, 4) > -0.8
    land[city] = 3
    dark = (_field(rng, shape, 6) > 2.3) & ~city   # small always-dark patches (false-alarm trap)
    land[dark] = 4

    # River + floodplain.
    rx = w * 0.15 + 0.08 * w * np.sin(yy / h * 3 * np.pi) + 10 * _field(rng, shape, 30)
    dist_river = np.abs(xx - rx)
    river = dist_river < 2.5
    floodplain = (dist_river < 35 + 15 * _field(rng, shape, 20)) & ~river

    # Rough urban lakes hugging the city edge: 1 = open (rough) water, 2 = weeds.
    rough_lake = np.zeros(shape, np.uint8)
    rough_label = np.zeros(shape, np.int32)
    for k in range(n_rough_lakes):
        ang = 2 * np.pi * (k + rng.uniform(0.1, 0.4)) / max(n_rough_lakes, 1)
        ra = rng.uniform(14, 22)
        ly = cy + np.sin(ang) * (h * 0.08 + ra * 0.9)
        lx = cx + np.cos(ang) * (w * 0.07 + ra * 0.9)
        r2 = ((yy - ly) / ra) ** 2 + ((xx - lx) / (ra * rng.uniform(0.6, 0.9))) ** 2
        lake = (r2 < 1) & ~floodplain & ~river
        if not lake.any():
            continue
        rough_label[lake & (rough_label == 0)] = k + 1
        # Weeds cover one side (35-55 % of the bed).
        ys, xs = np.nonzero(lake)
        proj = (xs - xs.mean()) * np.cos(ang) + (ys - ys.mean()) * np.sin(ang)
        weedy = proj > np.percentile(proj, rng.uniform(45, 65))
        rough_lake[ys, xs] = 1
        rough_lake[ys[weedy], xs[weedy]] = 2
    city &= rough_lake == 0
    land[(rough_lake > 0)] = 1
    occupied = rough_lake > 0

    # Tanks: elliptical bowls, depth in [0, 1] (1 = deepest point).
    bed_label = np.zeros(shape, np.int32)
    depth = np.zeros(shape, np.float32)
    tank_rows = []
    placed = 0
    tries = 0
    while placed < n_tanks and tries < 5000:
        tries += 1
        a = rng.uniform(6, 45)
        b = a * rng.uniform(0.45, 0.95)
        ty, tx = rng.uniform(a + 5, h - a - 5), rng.uniform(w * 0.3, w - a - 5)
        ang = rng.uniform(0, np.pi)
        y0, y1, x0, x1 = int(ty - a - 2), int(ty + a + 3), int(tx - a - 2), int(tx + a + 3)
        sl = (slice(y0, y1), slice(x0, x1))
        dy, dx = yy[sl] - ty, xx[sl] - tx
        u = (dx * np.cos(ang) + dy * np.sin(ang)) / a
        v = (-dx * np.sin(ang) + dy * np.cos(ang)) / b
        r2 = u ** 2 + v ** 2
        inside = r2 < 1
        if ((bed_label[sl][inside] > 0).any() or city[sl][inside].any() or floodplain[sl][inside].any()
                or occupied[sl][inside].any()):
            continue
        placed += 1
        # Irregular bowl: radial profile with bumps, so the shoreline is not a perfect ellipse.
        d = (1 - r2) * (1 + 0.25 * _field(rng, r2.shape, 3))
        d = np.clip(d, 0, None) / max(d[inside].max(), 1e-6)
        bed_label[sl][inside] = placed
        depth[sl][inside] = d[inside]
        perm = placed <= 2                    # two biggest early tanks stay near full
        start_lvl = rng.uniform(0.75, 0.9) if perm else rng.uniform(0.05, 0.3)
        peak_lvl = rng.uniform(0.85, 1.0) if perm else rng.uniform(0.55, 1.0)
        tank_rows.append({"label": placed, "start": start_lvl, "peak": peak_lvl,
                          "rise_at": rng.uniform(0.25, 0.55), "angle": ang})

    # Season schedule.
    t0 = datetime.fromisoformat(start)
    dates = [t0 + timedelta(days=step_days * i) for i in range(n_dates)]
    phase = np.linspace(0, 1, n_dates)
    wind = set()
    while len(wind) < wind_events:
        wind.add((int(rng.integers(1, n_dates - 1)), int(rng.integers(1, placed + 1))))

    truth_rows = []
    for i, d in enumerate(dates):
        p = phase[i]
        wet = np.zeros(shape, bool)
        rough = np.zeros(shape, bool)
        for tr in tank_rows:
            lvl = tr["start"] + (tr["peak"] - tr["start"]) / (1 + np.exp(-(p - tr["rise_at"]) * 12))
            if p > 0.85:                       # slight post-monsoon decline
                lvl -= 0.15 * (p - 0.85) / 0.15 * (tr["peak"] - tr["start"]) * 0.5
            m = (bed_label == tr["label"]) & (depth > 1 - lvl)
            wet |= m
            truth_rows.append({"date": d.strftime("%Y-%m-%d"), "label": tr["label"], "level": lvl,
                               "water_px": int(m.sum()), "bed_px": int((bed_label == tr["label"]).sum())})
            if (i, tr["label"]) in wind and m.any():
                # Roughen the downwind half of the water surface.
                ys, xs = np.nonzero(m)
                proj = (xs - xs.mean()) * np.cos(tr["angle"]) + (ys - ys.mean()) * np.sin(tr["angle"])
                sel = proj > np.percentile(proj, rng.uniform(25, 55))
                rough[ys[sel], xs[sel]] = True
        wet |= river
        wet |= rough_lake == 1
        flood = np.zeros(shape, bool)
        if i == flood_index:
            flood = floodplain.copy()
            wet |= flood

        # Backscatter in linear power.
        moist = 1.5 + 2.5 * p                                # land brightens with soil moisture (dB)
        tex = 1.5 * _field(rng, shape, 2)                    # field-to-field texture (dB)
        co = np.empty(shape, np.float32)
        cr = np.empty(shape, np.float32)
        for code, name in ((1, "veg"), (2, "soil"), (3, "city"), (4, "dark_land")):
            sel = land == code
            co[sel] = CLASSES[name][0] + moist * (name in ("veg", "soil")) + tex[sel]
            cr[sel] = CLASSES[name][1] + moist * (name in ("veg", "soil")) + tex[sel]
        water_tex = 0.8 * _field(rng, shape, 3)
        co[wet] = CLASSES["water"][0] + water_tex[wet]
        cr[wet] = CLASSES["water"][1] + water_tex[wet]
        rw = rough & wet
        co[rw] = WIND_WATER[0] + water_tex[rw]
        cr[rw] = WIND_WATER[1] + water_tex[rw]
        for code, (c0_, c1_) in ((1, ROUGH_WATER), (2, WEEDS)):
            sel = rough_lake == code
            co[sel] = c0_ + water_tex[sel]
            cr[sel] = c1_ + water_tex[sel]
        lin_co = 10 ** (co / 10) * rng.gamma(looks, 1 / looks, shape)
        lin_cr = 10 ** (cr / 10) * rng.gamma(looks, 1 / looks, shape)
        db = np.stack([10 * np.log10(lin_co), 10 * np.log10(lin_cr)]).astype(np.float32)
        # Partial swath on some dates (nodata strip).
        if i % 5 == 3:
            db[:, :, int(w * 0.9):] = np.nan
        tag = d.strftime("%Y%m%d")
        write_float(out / "scenes" / f"EOS04_MRS_L2B_SYN_{tag}.tif", db, transform, crs)
        write_mask(out / "truth" / f"water_{tag}.tif", wet, transform, crs)
        write_mask(out / "truth" / f"flood_{tag}.tif", flood, transform, crs)
        write_mask(out / "truth" / f"wind_{tag}.tif", rw, transform, crs)

    import rasterio
    with rasterio.open(out / "truth" / "tank_beds.tif", "w", driver="GTiff", height=h, width=w,
                       count=1, dtype="int32", crs=crs, transform=transform, compress="deflate") as dst:
        dst.write(bed_label, 1)
    pd.DataFrame(truth_rows).to_csv(out / "truth" / "tank_levels.csv", index=False)
    write_mask(out / "truth" / "rough_lakes.tif", rough_lake, transform, crs)   # 1 open water, 2 weeds
    _write_outlines(out / "truth" / "lakes.geojson", rough_label, bed_label, transform, crs)
    meta = {"dates": [d.strftime("%Y-%m-%d") for d in dates], "n_tanks": placed,
            "flood_date": dates[flood_index].strftime("%Y-%m-%d"),
            "wind_events": sorted([[dates[i].strftime("%Y-%m-%d"), t] for i, t in wind]),
            "looks": looks, "seed": seed, "grid": [w, h], "crs": str(crs),
            "rough_lakes": int(rough_label.max())}
    (out / "truth" / "meta.json").write_text(json.dumps(meta, indent=2))
    # Settings in calibration matching what was written (dB, band 1 co, band 2 cross).
    return meta


def _write_outlines(path: Path, rough_label: np.ndarray, bed_label: np.ndarray, transform, crs) -> None:
    """Outlines as a user would get them from OSM: the rough lakes plus every tank bed."""
    from pyproj import Transformer
    from rasterio import features
    from shapely.geometry import mapping, shape
    from shapely.ops import unary_union

    from .tanks import shp_transform
    to_wgs = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform
    feats = []
    for kind, lab in (("rough", rough_label), ("tank", bed_label)):
        geoms: dict[int, list] = {}
        for g, v in features.shapes(lab.astype("int32"), mask=lab > 0, transform=transform):
            geoms.setdefault(int(v), []).append(shape(g))
        for v in sorted(geoms):
            g = shp_transform(to_wgs, unary_union(geoms[v]))
            name = f"rough lake {v}" if kind == "rough" else f"tank {v}"
            feats.append({"type": "Feature", "geometry": mapping(g),
                          "properties": {"name": name, "kind": kind, "truth_label": v}})
    for i, f in enumerate(feats, 1):
        f["properties"]["id"] = f"L{i:03d}"
    path.write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
