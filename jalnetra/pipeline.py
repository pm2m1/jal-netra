"""End-to-end season processing: scenes in, tank fill series + flood maps out."""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from . import flood as fl
from . import lakes as lk
from . import speckle, tanks, timeseries
from .io import Scene, read_scene, write_float, write_mask
from .water import detect_water

log = logging.getLogger("jalnetra")


def load_stack(input_dir: str | Path, cfg: dict) -> list[Scene]:
    paths = sorted(p for p in Path(input_dir).rglob("*") if p.suffix.lower() in (".tif", ".tiff"))
    if not paths:
        raise FileNotFoundError(f"No GeoTIFFs found in {input_dir}")
    scenes = [read_scene(p, cfg) for p in paths]
    scenes.sort(key=lambda s: s.date)
    # Merge frames from the same day (adjacent frames of one pass): mean in linear power.
    merged: list[Scene] = []
    for s in scenes:
        if merged and merged[-1].date.date() == s.date.date():
            m = merged[-1]
            m.co_db = _nanmean_db(m.co_db, s.co_db)
            if m.cross_db is not None and s.cross_db is not None:
                m.cross_db = _nanmean_db(m.cross_db, s.cross_db)
        else:
            merged.append(s)
    shapes = {s.co_db.shape for s in merged}
    if len(shapes) != 1:
        raise ValueError(f"Scenes are on different grids {shapes}. Set [aoi].bbox so they are warped to one grid.")
    return merged


def _nanmean_db(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    la, lb = speckle.db_to_lin(a), speckle.db_to_lin(b)
    with np.errstate(invalid="ignore"):
        return speckle.lin_to_db(np.nanmean(np.stack([la, lb]), axis=0))


def filter_stack(scenes: list[Scene], cfg: dict) -> None:
    sp = cfg["speckle"]
    co = np.stack([s.co_db for s in scenes])
    has_cross = all(s.cross_db is not None for s in scenes)
    cross = np.stack([s.cross_db for s in scenes]) if has_cross else None
    if sp["multitemporal"] and len(scenes) >= 3:
        co = speckle.quegan(co, sp["window"])
        if cross is not None:
            cross = speckle.quegan(cross, sp["window"])
    looks = sp["looks"]
    if sp["multitemporal"] and len(scenes) >= 3:
        # Quegan averages speckle over the stack: effective looks ~ looks * N. Telling Lee
        # the true (higher) ENL stops it from smoothing away real texture and small tanks.
        looks = sp["looks"] * len(scenes)
    if sp["method"] == "lee":
        co = np.stack([speckle.lee(x, sp["window"], looks) for x in co])
        if cross is not None:
            cross = np.stack([speckle.lee(x, sp["window"], looks) for x in cross])
    for i, s in enumerate(scenes):
        s.co_db = co[i]
        s.cross_db = cross[i] if cross is not None else None
    if not has_cross:
        for s in scenes:
            s.cross_db = None


def _detect(s: Scene, cfg: dict, prior=None):
    w = cfg["water"]
    return detect_water(s.co_db, s.cross_db, method=w["method"], tile=w["tile"],
                        hysteresis_db=w["hysteresis_db"], min_area_px=w["min_area_px"],
                        dual_pol=w["dual_pol"], dual_pol_margin_db=w["dual_pol_margin_db"],
                        rescue_cross_offset_db=w["rescue_cross_offset_db"],
                        prior=prior, co_range=tuple(w["co_range_db"]),
                        cross_range=tuple(w["cross_range_db"]))


def run(input_dir: str | Path, out_dir: str | Path, cfg: dict, quicklooks: bool = True) -> dict:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    scenes = load_stack(input_dir, cfg)
    log.info("Loaded %d scenes %s .. %s", len(scenes), scenes[0].date.date(), scenes[-1].date.date())
    if scenes[0].crs is not None and scenes[0].crs.is_geographic:
        raise ValueError("Grid is in degrees; set [aoi].bbox so scenes are warped to UTM metres.")
    filter_stack(scenes, cfg)
    px_m2 = scenes[0].pixel_area_m2
    shape_hw = scenes[0].co_db.shape
    valid = np.stack([np.isfinite(s.co_db) for s in scenes])

    # Known lake outlines (optional): contrast rule inside each outline.
    lcfg = cfg.get("lakes", {})
    fc = lk.load_outlines(lcfg.get("outlines", ""))
    lake_lab = None
    if fc and fc["features"]:
        lake_lab, lake_props = lk.rasterize(fc, scenes[0].transform, scenes[0].crs, shape_hw)
        lake_ring = lk.rings(lake_lab, int(lcfg["ring_inner_px"]), int(lcfg["ring_outer_px"]))
        log.info("Lake outlines: %d (%d inside the grid)", len(fc["features"]), len(np.unique(lake_lab)) - 1)
    lake_refs: list = [None] * len(scenes)

    def detect(i, prior=None):
        s = scenes[i]
        r = _detect(s, cfg, prior=prior)
        if lake_lab is not None:
            add, ref = lk.contrast_water(s.co_db, lake_lab, lake_ring, lcfg["contrast_db"], lcfg["max_db"],
                                         int(lcfg["min_px"]), exclude=r.mask)
            r.mask = r.mask | add
            lake_refs[i] = ref
        return r

    # Pass 1: per-scene water.
    res = [detect(i) for i in range(len(scenes))]
    masks = np.stack([r.mask for r in res])
    freq = tanks.water_frequency(masks, valid)

    # Tank beds.
    tcfg = cfg["tanks"]
    min_px = max(int(tcfg["min_area_ha"] * 1e4 / px_m2), 1)
    names = None
    dark_land = None
    if tcfg.get("polygons"):
        labels, names = tanks.tanks_from_geojson(tcfg["polygons"], scenes[0].transform,
                                                 scenes[0].crs, scenes[0].co_db.shape)
    else:
        # Test every recurring dark body (even ones too small to report as a tank) for
        # being dark land, so those pixels can be stripped from the water masks too.
        cand = tanks.tanks_from_frequency(freq, tcfg["min_frequency"], cfg["water"]["min_area_px"])
        co_stack = np.stack([s.co_db for s in scenes])
        cand, dark_land = tanks.drop_dark_land(
            cand, masks, co_stack, tcfg["water_median_max_db"], tcfg["ambiguous_median_db"],
            tcfg["static_area_cv"], protect=None if lake_lab is None else lake_lab > 0)
        log.info("Dropped %d dark-land px", int(dark_land.sum()))
        labels = tanks.tanks_from_frequency(cand > 0, 0.5, min_px)
    if dark_land is None:
        dark_land = np.zeros_like(labels, dtype=bool)
    beds = labels > 0

    # Pass 2: dual-pol rescue inside known beds (handles fully wind-roughened tanks).
    if cfg["water"]["dual_pol"] and scenes[0].cross_db is not None and beds.any():
        res = [detect(i, prior=beds) for i in range(len(scenes))]

    # Always-dark land is not water on any date (a mapped lake outline overrides this).
    if lake_lab is not None:
        dark_land &= lake_lab == 0
    for r in res:
        r.mask &= ~dark_land
    masks = np.stack([r.mask for r in res])
    freq = tanks.water_frequency(masks, valid)

    # Per-tank series.
    rows = []
    for s, r, v in zip(scenes, res, valid):
        for t, st in tanks.tank_stats(labels, r.mask, v, px_m2).items():
            rows.append({"tank_id": f"T{t:03d}", "label": t, "date": s.date.strftime("%Y-%m-%d"), **st})
    df = pd.DataFrame(rows)
    if not df.empty:
        df = timeseries.correct(df, cfg["wind"]["spike_ratio"], cfg["wind"]["min_drop_fill"])
        df.to_csv(out / "timeseries.csv", index=False)

    # Floods.
    frac = [m[v].mean() if v.any() else 0 for m, v in zip(masks, valid)]
    ref_i = fl.pick_reference([s.date for s in scenes], frac)
    want = str(cfg["flood"].get("reference_date") or "").replace("-", "")
    if want:
        hits = [i for i, s in enumerate(scenes) if s.date.strftime("%Y%m%d") == want]
        if not hits:
            raise ValueError(f"[flood].reference_date {want} is not one of the scene dates")
        log.info("Flood reference: %s (set in config; driest scene would be %s)", want,
                 scenes[ref_i].date.strftime("%Y-%m-%d"))
        ref_i = hits[0]
    else:
        log.info("Flood reference: driest scene %s", scenes[ref_i].date.strftime("%Y-%m-%d"))
    ref_db = scenes[ref_i].co_db
    fmin_px = max(int(cfg["flood"]["min_area_ha"] * 1e4 / px_m2), 1)
    flood_feats, scene_rows = [], []
    for i, (s, r) in enumerate(zip(scenes, res)):
        fm = (fl.flood_mask(r.mask, s.co_db, ref_db, beds, cfg["flood"]["logratio_db"], fmin_px,
                            bed_labels=labels, expansion_ratio=cfg["flood"]["expansion_ratio"])
              if i != ref_i else np.zeros_like(r.mask))
        d = s.date.strftime("%Y%m%d")
        wm = r.mask.astype(np.uint8)
        wm[~valid[i]] = 255                      # 255 = no radar data on this date
        write_mask(out / "masks" / f"water_{d}.tif", wm, s.transform, s.crs)
        if fm.any():
            write_mask(out / "masks" / f"flood_{d}.tif", fm, s.transform, s.crs)
            from scipy import ndimage as ndi
            flab, _ = ndi.label(fm)
            for f in tanks.label_polygons(flab, s.transform, s.crs):
                area = float((flab == f["properties"]["label"]).sum() * px_m2 / 1e4)
                f["properties"] = {"date": s.date.strftime("%Y-%m-%d"), "area_ha": round(area, 2),
                                   "lon": f["properties"]["lon"], "lat": f["properties"]["lat"]}
                flood_feats.append(f)
        scene_rows.append({"date": s.date.strftime("%Y-%m-%d"), "file": Path(s.path).name,
                           "method": r.method, "threshold_db": round(r.threshold_db, 2),
                           "cross_threshold_db": None if r.cross_threshold_db is None else round(r.cross_threshold_db, 2),
                           "bimodal_tiles": r.n_tiles,
                           "water_ha": round(float(r.mask.sum() * px_m2 / 1e4), 1),
                           "flood_ha": round(float(fm.sum() * px_m2 / 1e4), 1),
                           "is_reference": i == ref_i})
        if quicklooks:
            _quicklook(out / "quicklooks" / f"{d}.png", s, r.mask, fm)
    pd.DataFrame(scene_rows).to_csv(out / "scenes.csv", index=False)
    import rasterio
    with rasterio.open(out / "tank_labels.tif", "w", driver="GTiff", height=labels.shape[0],
                       width=labels.shape[1], count=1, dtype="int32", crs=scenes[0].crs,
                       transform=scenes[0].transform, compress="deflate") as dst:
        dst.write(labels.astype("int32"), 1)
    write_float(out / "water_frequency.tif", freq, scenes[0].transform, scenes[0].crs)

    # Tanks GeoJSON with latest status.
    tank_feats = tanks.label_polygons(labels, scenes[0].transform, scenes[0].crs, names) if beds.any() else []
    if not df.empty:
        last = df.sort_values("date").groupby("tank_id").tail(1).set_index("tank_id")
        peak = df.groupby("tank_id")["water_ha_corr"].max()
        for f in tank_feats:
            tid = f["properties"]["id"]
            if tid in last.index:
                f["properties"].update({
                    "bed_ha": round(float(last.loc[tid, "bed_ha"]), 2),
                    "latest_date": last.loc[tid, "date"],
                    "latest_water_ha": round(float(last.loc[tid, "water_ha_corr"]), 2),
                    "latest_fill": round(float(last.loc[tid, "fill_corr"]), 3),
                    "peak_water_ha": round(float(peak.loc[tid]), 2),
                })
    (out / "tanks.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": tank_feats}))
    (out / "floods.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": flood_feats}))

    lake_flags = _lake_outputs(out, fc, lake_lab, lake_props if lake_lab is not None else [], scenes, res,
                               valid, lake_refs, px_m2, lcfg) if lake_lab is not None else {}

    volume = None
    if lake_lab is not None:
        from .volume import apply_to_outputs
        v = cfg.get("volume", {})
        volume = apply_to_outputs(out, v.get("capacities") or None, float(v.get("exponent", 1.5)),
                                  tuple(v.get("exponent_range", (1.2, 1.8))))

    flood_kinds = None
    lc_path = cfg["flood"].get("landcover", "")
    if lc_path and Path(lc_path).exists():
        from .landcover import retag_outputs
        flood_kinds = retag_outputs(out, lc_path, cfg["flood"].get("paddy_crop_frac", 0.5))
    elif lc_path:
        log.warning("Land cover %s not found; floods are not tagged (run `jalnetra worldcover`).", lc_path)

    summary = {"scenes": len(scenes), "tanks": len(tank_feats), "flood_polygons": len(flood_feats),
               "flood_kinds": flood_kinds,
               "lakes": lake_flags,
               "volume": volume,
               "reference_date": scenes[ref_i].date.strftime("%Y-%m-%d"),
               "wind_flags": int(df["wind_flag"].sum()) if not df.empty else 0,
               "out_dir": str(out)}
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary


def _lake_outputs(out: Path, fc: dict, lab: np.ndarray, props: list[dict], scenes, res, valid,
                  refs, px_m2: float, lcfg: dict) -> dict:
    """lakes_timeseries.csv + lakes.geojson (outline, latest/peak radar water, confidence flag)."""
    rows = []
    for i, (s, r) in enumerate(zip(scenes, res)):
        ref = refs[i] if refs[i] is not None else np.full(int(lab.max()) + 1, np.nan)
        for t, st in lk.lake_stats(lab, r.mask, valid[i], s.co_db, ref, px_m2).items():
            p = props[t - 1]
            rows.append({"lake_id": p["id"], "name": p.get("name", ""), "date": s.date.strftime("%Y-%m-%d"), **st})
    df = pd.DataFrame(rows)
    df.to_csv(out / "lakes_timeseries.csv", index=False)
    feats, counts = [], {}
    for t, (f, p) in enumerate(zip(fc["features"], props), 1):
        g = df[df.lake_id == p["id"]].sort_values("date") if not df.empty else df
        pr = {k: v for k, v in p.items() if not k.startswith("_")}
        from shapely.geometry import shape as _shape
        rp = _shape(f["geometry"]).representative_point()      # always inside the outline
        pr.update({"lat": round(rp.y, 6), "lon": round(rp.x, 6)})
        if g.empty:
            pr.update({"flag": "outside", "note": "Outline is outside the analysis grid."})
        else:
            pk = g.loc[g.cover.idxmax()]
            last = g.iloc[-1]
            grid_ha = float(g.outline_ha.iloc[0])
            gaps = g.rest_gap_db.dropna()
            gap = None if gaps.empty else float(gaps.median())
            fl, note = lk.flag(float(pk.cover), float(g.coverage.max()), lcfg["check_cover"],
                               gap, lcfg.get("gap_db", 2.5))
            if p.get("area_ha") and grid_ha < 0.8 * float(p["area_ha"]):
                note += f" Only {grid_ha / float(p['area_ha']):.0%} of the outline lies inside the study box."
            cons = g.contrast_db.dropna()
            pr.update({"outline_ha": round(grid_ha, 2), "latest_date": last.date,
                       "latest_water_ha": round(float(last.water_ha), 2), "latest_cover": round(float(last.cover), 3),
                       "peak_date": pk.date, "peak_water_ha": round(float(pk.water_ha), 2),
                       "peak_cover": round(float(pk.cover), 3),
                       "contrast_db": None if cons.empty else round(float(cons.median()), 2),
                       "rest_gap_db": None if gap is None else round(gap, 2),
                       "flag": fl, "note": note})
        counts[pr["flag"]] = counts.get(pr["flag"], 0) + 1
        feats.append({"type": "Feature", "geometry": f["geometry"], "properties": pr})
    (out / "lakes.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    return counts


def _quicklook(path: Path, s: Scene, water: np.ndarray, floodm: np.ndarray) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(10, 5), dpi=90)
    ax[0].imshow(np.clip(s.co_db, -25, 0), cmap="gray")
    ax[0].set_title(f"{s.date:%Y-%m-%d} co-pol (dB)")
    ax[1].imshow(np.clip(s.co_db, -25, 0), cmap="gray")
    ov = np.zeros((*water.shape, 4))
    ov[water] = (0.1, 0.5, 1.0, 0.65)
    ov[floodm] = (1.0, 0.2, 0.1, 0.8)
    ax[1].imshow(ov)
    ax[1].set_title("water (blue) / flood (red)")
    for a in ax:
        a.axis("off")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
