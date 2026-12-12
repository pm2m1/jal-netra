"""Check one flood event: radar before vs after, tested against places named in news reports.

Built for Cyclone Montha (rain 29-30 Oct 2025, tank breaches in Hanamkonda/Warangal) with the
Sentinel-1 pair 26 Oct -> 1 Nov (orbit 92) or 19 Oct -> 31 Oct (orbit 165). Works for any
same-orbit pair.

Signs of flooding the radar can give:
- new_water: water on the after date, not on the before date, and >= 3 dB darker. This is open
  water on fields, scrub, bare ground, roads, tank surroundings.
- urban_rise: built-up pixels (ESA WorldCover class 50) >= urban_rise_db BRIGHTER after. Water in
  streets between buildings makes a wall-to-water corner reflector (double bounce), so flooded
  built-up areas usually get brighter, not darker. This is a weaker sign: wet walls, parked cars,
  a different look at the same street can also brighten a pixel. Treat it as a hint.
- lake rise: cover of each mapped tank before vs after (breached / overflowing tanks).

How the news check works and what it can show:
- Every reported place (geocoded to one point) counts as a hit if a flood sign lies within
  buffer_m. The same test runs on random built-up points (controls). A method that just paints
  everything would hit the controls as often as the reports, so the comparison matters more than
  the hit rate itself.
- A colony name is a vague location (a point for a whole neighbourhood), reports are not
  exhaustive, and the radar flew 1-2 days after the peak while water was receding. A miss does
  not prove the radar is wrong, and a hit does not prove the exact street flooded.
"""
from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage as ndi

from . import lakes as lk
from . import speckle
from .io import date_from_name, read_scene, write_mask

log = logging.getLogger("jalnetra")

NOMINATIM = "https://nominatim.openstreetmap.org/search"


# ---------------------------------------------------------------------- geocoding ----

def geocode_reports(csv_path: str | Path, bbox, client=None, url: str = NOMINATIM, pause: float = 1.1,
                    overwrite: bool = False) -> pd.DataFrame:
    """Fill lat/lon of report rows with OpenStreetMap Nominatim, limited to the bbox.

    Nominatim usage policy: max 1 request/second, identify the application. Results are a
    best guess (one point per name); check them on a map and fix by hand where needed.
    """
    import httpx
    df = pd.read_csv(csv_path, dtype={"geocode_note": str})
    cl = client or httpx.Client(timeout=30.0, headers={"User-Agent": "jalnetra/0.4 (academic flood study)"})
    w, s, e, n = bbox
    for i, r in df.iterrows():
        if not overwrite and pd.notna(r.get("lat")) and pd.notna(r.get("lon")):
            continue
        q = f"{r['name']}, {r.get('area_hint', '')}, Telangana, India"
        res = cl.get(url, params={"q": q, "format": "jsonv2", "limit": 1, "viewbox": f"{w},{n},{e},{s}",
                                  "bounded": 1}).json()
        if not res:                          # second try: name only
            time.sleep(pause)
            res = cl.get(url, params={"q": f"{r['name']}, Telangana", "format": "jsonv2", "limit": 1,
                                      "viewbox": f"{w},{n},{e},{s}", "bounded": 1}).json()
        if res:
            df.at[i, "lat"], df.at[i, "lon"] = round(float(res[0]["lat"]), 6), round(float(res[0]["lon"]), 6)
            df.at[i, "geocode_note"] = f"nominatim {res[0].get('addresstype') or res[0].get('type')}: " \
                                       f"{res[0].get('display_name', '')[:80]}"
        else:
            df.at[i, "geocode_note"] = "not found; add lat/lon by hand"
        log.info("%-28s %s", r["name"], df.at[i, "geocode_note"])
        time.sleep(pause)
    # Different names that landed on the same point: Nominatim fell back to one place for both.
    has = df.lat.notna() & df.lon.notna()
    key = df.lat.round(5).astype(str) + "," + df.lon.round(5).astype(str)
    shared = has & key.duplicated(keep=False)
    for i in df.index[shared]:
        others = ", ".join(df.loc[shared & (key == key[i]) & (df.index != i), "name"])
        note = str(df.at[i, "geocode_note"]) if pd.notna(df.at[i, "geocode_note"]) else ""
        if "SHARED POINT" not in note:
            df.at[i, "geocode_note"] = f"SHARED POINT with {others}; fix by hand. " + note
    df.to_csv(csv_path, index=False)
    return df


# --------------------------------------------------------------------------- core ----

def _find(scenes_dir: Path, date: str) -> Path:
    d = date.replace("-", "")
    for p in sorted(scenes_dir.glob("*.tif")):
        if date_from_name(p.name).strftime("%Y%m%d") == d:
            return p
    raise FileNotFoundError(f"No scene for {date} in {scenes_dir}")


def _drop_small(m: np.ndarray, min_px: int) -> np.ndarray:
    lab, n = ndi.label(m)
    if n == 0:
        return m
    sizes = np.bincount(lab.ravel())
    keep = sizes >= min_px
    keep[0] = False
    return keep[lab]


def _detect(scene, cfg, lake_lab=None, lake_ring=None):
    from .pipeline import _detect as det
    r = det(scene, cfg)
    m = r.mask
    if lake_lab is not None:
        lc = cfg["lakes"]
        add, _ = lk.contrast_water(scene.co_db, lake_lab, lake_ring, lc["contrast_db"], lc["max_db"],
                                   int(lc["min_px"]), exclude=m)
        m = m | add
    return m, r


def flood_signs(pre_db, post_db, pre_water, post_water, valid, lc=None, logratio_db=-3.0,
                urban_rise_db=3.0, min_new_px=4, min_urban_px=4):
    delta = post_db - pre_db
    new = post_water & ~pre_water & (delta < logratio_db) & valid
    new = _drop_small(new, min_new_px)
    if lc is not None:
        urban = (lc == 50) & (delta > urban_rise_db) & valid
        urban = _drop_small(urban, min_urban_px)
    else:
        urban = np.zeros_like(new)
    return new, urban, delta


def _dist_m(mask: np.ndarray, px_m: float) -> np.ndarray:
    if not mask.any():
        return np.full(mask.shape, np.inf)
    return ndi.distance_transform_edt(~mask) * px_m


def check_points(lat, lon, grid, dist_new, dist_urban, buffer_m):
    from pyproj import Transformer
    crs, tr, w, h = grid
    to = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform
    out = []
    for la, lo in zip(lat, lon):
        x, y = to(lo, la)
        c, r = ~tr @ (x, y)
        c, r = int(np.floor(c)), int(np.floor(r))
        if not (0 <= r < h and 0 <= c < w):
            out.append((None, None, None, None, "outside grid"))
            continue
        dn, du = float(dist_new[r, c]), float(dist_urban[r, c])
        out.append((round(dn, 0) if np.isfinite(dn) else None, round(du, 0) if np.isfinite(du) else None,
                    bool(dn <= buffer_m), bool(du <= buffer_m), ""))
    return out


def _load_pair(scenes_dir: Path, pre: str, post: str, cfg: dict):
    p_pre, p_post = _find(scenes_dir, pre), _find(scenes_dir, post)
    s_pre, s_post = read_scene(p_pre, cfg), read_scene(p_post, cfg)
    sp = cfg["speckle"]
    for s in (s_pre, s_post):
        if sp["method"] == "lee":
            s.co_db = speckle.lee(s.co_db, sp["window"], sp["looks"])
            if s.cross_db is not None:
                s.cross_db = speckle.lee(s.cross_db, sp["window"], sp["looks"])
    return p_pre, p_post, s_pre, s_post


def _signs_for_pair(s_pre, s_post, cfg, lake_lab, lake_ring, lc, urban_rise_db, px_ha):
    wpre, _ = _detect(s_pre, cfg, lake_lab, lake_ring)
    wpost, _ = _detect(s_post, cfg, lake_lab, lake_ring)
    valid = np.isfinite(s_pre.co_db) & np.isfinite(s_post.co_db)
    min_px = max(int(round(cfg["flood"]["min_area_ha"] / px_ha)), 1)
    new, urban, delta = flood_signs(s_pre.co_db, s_post.co_db, wpre, wpost, valid, lc,
                                    cfg["flood"]["logratio_db"], urban_rise_db, min_new_px=min_px)
    # New water within 2 px of a mapped lake outline is the tank rising, reported separately.
    if lake_lab is not None:
        near_lake = ndi.binary_dilation(lake_lab > 0, iterations=2)
        new_in_lakes = new & near_lake
        new &= ~near_lake
    else:
        new_in_lakes = np.zeros_like(new)
    return {"wpre": wpre, "wpost": wpost, "valid": valid, "new": new, "urban": urban, "delta": delta,
            "new_in_lakes": new_in_lakes}


def run_event(scenes_dir: str | Path, pre: str, post: str, cfg: dict, out_dir: str | Path,
              reports: str | Path | None = None, landcover: str | Path | None = None,
              buffer_m: float = 150.0, urban_rise_db: float = 3.0, controls: int = 300, seed: int = 0,
              baseline: list[str] | None = None) -> dict:
    scenes_dir = Path(scenes_dir)
    p_pre, p_post, s_pre, s_post = _load_pair(scenes_dir, pre, post, cfg)
    crs, tr = s_pre.crs, s_pre.transform
    h, w = s_pre.co_db.shape
    grid = (crs, tr, w, h)
    px_m = abs(tr.a)
    px_ha = abs(tr.a * tr.e) / 1e4
    out = Path(out_dir) / f"event_{pre.replace('-', '')}_{post.replace('-', '')}"
    out.mkdir(parents=True, exist_ok=True)

    fc = lk.load_outlines(cfg["lakes"].get("outlines", ""))
    lake_lab = lake_ring = None
    props = []
    if fc and fc["features"]:
        lake_lab, props = lk.rasterize(fc, tr, crs, (h, w))
        lake_ring = lk.rings(lake_lab, int(cfg["lakes"]["ring_inner_px"]), int(cfg["lakes"]["ring_outer_px"]))
    lc = None
    if landcover and Path(landcover).exists():
        from .landcover import load_landcover
        lc = load_landcover(landcover, grid)

    ev = _signs_for_pair(s_pre, s_post, cfg, lake_lab, lake_ring, lc, urban_rise_db, px_ha)
    new, urban, delta, valid = ev["new"], ev["urban"], ev["delta"], ev["valid"]
    wpre, wpost, new_in_lakes = ev["wpre"], ev["wpost"], ev["new_in_lakes"]
    write_mask(out / "new_water.tif", new.astype(np.uint8), tr, crs)
    write_mask(out / "urban_rise.tif", urban.astype(np.uint8), tr, crs)

    kinds = None
    feats = []
    from .tanks import label_polygons
    for m, kind in ((new, "new_water"), (urban, "urban_rise")):
        lab, n = ndi.label(m)
        if n:
            for f in label_polygons(lab, tr, crs):
                a = float((lab == f["properties"]["label"]).sum() * px_ha)
                f["properties"] = {"sign": kind, "area_ha": round(a, 2), "lat": f["properties"]["lat"],
                                   "lon": f["properties"]["lon"], "date": post}
                feats.append(f)
    if lc is not None and feats:
        from .landcover import tag_floods
        nw = {"type": "FeatureCollection", "features": [f for f in feats if f["properties"]["sign"] == "new_water"]}
        kinds = tag_floods(nw, lc, grid, cfg["flood"].get("paddy_crop_frac", 0.5)) if nw["features"] else {}
    (out / "event.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))

    # Lakes: cover before vs after.
    lake_rows = []
    if lake_lab is not None:
        n = int(lake_lab.max())
        idx = lake_lab.ravel()
        tot = np.bincount(idx, minlength=n + 1)
        seen = np.bincount(idx, weights=valid.ravel(), minlength=n + 1)
        a = np.bincount(idx, weights=(wpre & valid).ravel(), minlength=n + 1)
        b = np.bincount(idx, weights=(wpost & valid).ravel(), minlength=n + 1)
        for t in range(1, n + 1):
            if tot[t] == 0 or seen[t] < 0.8 * tot[t]:
                continue
            p = props[t - 1]
            lake_rows.append({"lake_id": p["id"], "name": p.get("name", ""), "outline_ha": round(tot[t] * px_ha, 2),
                              "cover_before": round(a[t] / seen[t], 3), "cover_after": round(b[t] / seen[t], 3),
                              "change": round((b[t] - a[t]) / seen[t], 3)})
    lakes_df = pd.DataFrame(lake_rows)
    if not lakes_df.empty:
        lakes_df = lakes_df.sort_values("change", ascending=False)
    lakes_df.to_csv(out / "lakes_event.csv", index=False)

    # Control points: random built-up pixels (same set for the event and the baseline pair).
    rng = np.random.default_rng(seed)
    pool = np.flatnonzero(((lc == 50) if lc is not None else np.ones((h, w), bool)) & valid)
    ctrl = rng.choice(pool, size=min(controls, pool.size), replace=False) if pool.size else np.array([], int)
    cr, cc = np.unravel_index(ctrl, (h, w))

    def hit_rates(new_m, urban_m, pts):
        dn, du = _dist_m(new_m, px_m), _dist_m(urban_m, px_m)
        checks = check_points(pts.lat, pts.lon, grid, dn, du, buffer_m) if pts is not None and len(pts) else []
        c_any = (dn[cr, cc] <= buffer_m) | (du[cr, cc] <= buffer_m)
        return checks, c_any

    pts = None
    rp = None
    shared_pts = 0
    if reports and Path(reports).exists():
        rp = pd.read_csv(reports)
        pts = rp[(rp.kind != "tank") & rp.lat.notna() & rp.lon.notna()]
        key = pts.lat.round(5).astype(str) + "," + pts.lon.round(5).astype(str)
        shared_pts = int(key.duplicated(keep=False).sum())
        pts = pts[~key.duplicated(keep=False)]           # one point for two names = a failed geocode
    checks, c_any = hit_rates(new, urban, pts)
    rep_rows, rep_summary = [], None
    if rp is not None:
        for (_, r), (dnew, durb, hn, hu, note) in zip(pts.iterrows(), checks):
            rep_rows.append({"name": r["name"], "area_hint": r.get("area_hint", ""), "lat": r.lat, "lon": r.lon,
                             "still_flooded_31oct": r.get("still_flooded_31oct", ""),
                             "dist_new_water_m": dnew, "dist_urban_rise_m": durb,
                             "hit_new_water": hn, "hit_urban_rise": hu,
                             "hit_any": None if hn is None else bool(hn or hu), "note": note})
        rep_df = pd.DataFrame(rep_rows)
        rep_df.to_csv(out / "reports_check.csv", index=False)
        inside = rep_df[rep_df.note == ""] if not rep_df.empty else rep_df
        k_rep, n_rep = (int(inside.hit_any.sum()), int(len(inside))) if not inside.empty else (0, 0)
        k_c, n_c = int(c_any.sum()), int(c_any.size)
        p_val = None
        if n_rep and n_c:
            from scipy.stats import fisher_exact
            p_val = float(fisher_exact([[k_rep, n_rep - k_rep], [k_c, n_c - k_c]], alternative="greater")[1])
        rep_summary = {
            "reported_points": n_rep, "reported_hit_rate": round(k_rep / n_rep, 3) if n_rep else None,
            "reported_hit_new_water": int(inside.hit_new_water.sum()) if n_rep else 0,
            "reported_hit_urban_rise": int(inside.hit_urban_rise.sum()) if n_rep else 0,
            "control_points": n_c, "control_hit_rate": round(k_c / n_c, 3) if n_c else None,
            "control_kind": "random built-up pixels" if lc is not None else "random pixels",
            "fisher_p_reports_gt_controls": None if p_val is None else round(p_val, 4),
            "not_geocoded": int(((rp.kind != "tank") & (rp.lat.isna() | rp.lon.isna())).sum()),
            "dropped_shared_points": shared_pts}

    # No-event baseline pair: the same test where nothing happened = the method's false-alarm level.
    base = None
    if baseline:
        b_pre, b_post = baseline
        _, _, bs_pre, bs_post = _load_pair(scenes_dir, b_pre, b_post, cfg)
        bv = _signs_for_pair(bs_pre, bs_post, cfg, lake_lab, lake_ring, lc, urban_rise_db, px_ha)
        b_checks, b_c_any = hit_rates(bv["new"], bv["urban"], pts)
        b_hits = [bool(hn or hu) for (_, _, hn, hu, note) in b_checks if note == ""]
        base = {"pre": b_pre, "post": b_post,
                "new_water_ha": round(float(bv["new"].sum() * px_ha), 1),
                "urban_rise_ha": round(float(bv["urban"].sum() * px_ha), 1) if lc is not None else None,
                "reported_hit_rate": round(sum(b_hits) / len(b_hits), 3) if b_hits else None,
                "control_hit_rate": round(float(b_c_any.mean()), 3) if b_c_any.size else None}

    def _tag(path):
        with rasterio.open(path) as src:
            return src.tags().get("datetime", "")

    summ = {"pre": pre, "post": post, "pre_time_utc": _tag(p_pre), "post_time_utc": _tag(p_post),
            "new_water_ha": round(float(new.sum() * px_ha), 1),
            "new_water_in_lake_outlines_ha": round(float(new_in_lakes.sum() * px_ha), 1),
            "new_water_kinds": kinds,
            "urban_rise_ha": round(float(urban.sum() * px_ha), 1) if lc is not None else None,
            "lakes_rising": int((lakes_df.change > 0.1).sum()) if not lakes_df.empty else 0,
            "buffer_m": buffer_m, "reports": rep_summary, "baseline": base, "out_dir": str(out)}
    (out / "summary.json").write_text(json.dumps(summ, indent=2))
    _report(out, summ, lakes_df, pd.DataFrame(rep_rows), lc is not None)
    _picture(out, s_pre.co_db, s_post.co_db, delta, new, urban, pd.DataFrame(rep_rows), grid)
    return summ


def _report(out: Path, s: dict, lakes_df: pd.DataFrame, rep: pd.DataFrame, has_lc: bool) -> None:
    L = [f"# Flood event check: {s['pre']} -> {s['post']}", "",
         f"Radar times (UTC): before {s['pre_time_utc'] or 'n/a'}, after {s['post_time_utc'] or 'n/a'}.", "",
         f"- New open water outside mapped lakes: **{s['new_water_ha']} ha** "
         f"(by land cover: {s['new_water_kinds'] or 'not tagged'})",
         f"- New water inside lake outlines (tanks rising): {s['new_water_in_lake_outlines_ha']} ha",
         f"- Built-up pixels >= rise threshold brighter (possible street flooding): "
         f"{s['urban_rise_ha'] if has_lc else 'no land cover given'} ha",
         f"- Lakes with cover up by > 0.10: {s['lakes_rising']}", ""]
    b = s.get("baseline")
    if b:
        r0 = s["reports"] or {}
        L += ["## Event pair vs a no-event pair (false-alarm level)", "",
              "| | event " + f"{s['pre']} -> {s['post']}" + " | no event " + f"{b['pre']} -> {b['post']}" + " |",
              "|---|---|---|",
              f"| new open water (ha) | {s['new_water_ha']} | {b['new_water_ha']} |",
              f"| built-up brightening (ha) | {s['urban_rise_ha']} | {b['urban_rise_ha']} |",
              f"| reported places hit | {r0.get('reported_hit_rate')} | {b['reported_hit_rate']} |",
              f"| random built-up points hit | {r0.get('control_hit_rate')} | {b['control_hit_rate']} |", "",
              "If the no-event pair finds about as much, the event signal is mostly noise (speckle, soil moisture, "
              "look differences), whatever the hit rates say.", ""]
    r = s["reports"]
    if r:
        L += ["## News-reported places", "",
              f"{r['reported_points']} geocoded places (excluding tanks); {r['not_geocoded']} not geocoded; "
              f"{r.get('dropped_shared_points', 0)} dropped because two names got the same point.", "",
              f"| | hit rate (flood sign within {s['buffer_m']:.0f} m) |", "|---|---|",
              f"| reported places | **{r['reported_hit_rate']}** "
              f"({r['reported_hit_new_water']} new water, {r['reported_hit_urban_rise']} built-up rise) |",
              f"| {r['control_kind']} (n={r['control_points']}) | {r['control_hit_rate']} |", "",
              f"One-sided Fisher exact test, reported > controls: p = {r['fisher_p_reports_gt_controls']}.", "",
              "Read with care: one point per colony name, reports are not complete, the radar passed while water "
              "was receding, and built-up brightening is a weak sign.", ""]
        if not rep.empty:
            L += ["| place | area | dist new water (m) | dist built-up rise (m) | hit |", "|---|---|---|---|---|"]
            L += [f"| {x.name} | {x.area_hint} | {x.dist_new_water_m} | {x.dist_urban_rise_m} | {x.hit_any} |"
                  for x in rep.itertuples()]
            L.append("")
    if not lakes_df.empty:
        L += ["## Lakes, cover before -> after (largest rises first)", "",
              "| lake | name | outline ha | before | after | change |", "|---|---|---|---|---|---|"]
        L += [f"| {x.lake_id} | {x.name} | {x.outline_ha} | {x.cover_before} | {x.cover_after} | {x.change:+.3f} |"
              for x in lakes_df.head(25).itertuples()]
    (out / "EVENT.md").write_text("\n".join(L) + "\n")


def _picture(out: Path, pre, post, delta, new, urban, rep: pd.DataFrame, grid) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pyproj import Transformer
    crs, tr, w, h = grid
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.2), dpi=100)
    ax[0].imshow(np.clip(pre, -25, 0), cmap="gray")
    ax[0].set_title("before (co-pol dB)")
    ax[1].imshow(np.clip(post, -25, 0), cmap="gray")
    ov = np.zeros((h, w, 4))
    ov[new] = (0.1, 0.5, 1.0, 0.8)
    ov[urban] = (1.0, 0.3, 0.0, 0.8)
    ax[1].imshow(ov)
    ax[1].set_title("after: new water (blue), built-up brighter (orange)")
    im = ax[2].imshow(np.clip(delta, -8, 8), cmap="RdBu")
    ax[2].set_title("after - before (dB)")
    fig.colorbar(im, ax=ax[2], fraction=0.04)
    if not rep.empty:
        to = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform
        xs, ys, cs = [], [], []
        for x in rep.itertuples():
            if x.note:
                continue
            c, r = ~tr @ to(x.lon, x.lat)
            xs.append(c), ys.append(r), cs.append("lime" if x.hit_any else "red")
        for a in ax[1:]:
            a.scatter(xs, ys, s=18, c=cs, edgecolors="k", linewidths=0.5)
    for a in ax:
        a.axis("off")
    fig.suptitle("Points: news-reported places (green = flood sign within buffer, red = none)", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out / "event.png")
    plt.close(fig)
