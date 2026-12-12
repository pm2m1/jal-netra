"""Public website: one self-contained page for farmers, officials and reviewers.

    jalnetra name-tanks --out outputs_DR9          # once, needs internet (OpenStreetMap)
    jalnetra site --out outputs_DR9 --dest docs/index.html

The page needs no server: all data is embedded, so it can be hosted free on GitHub Pages
(serve the `docs/` folder) or opened straight from disk. Three views share one data set:

- Simple (default): search your village or tank, get one plain card in English, Telugu or
  Hindi: how full, rising or falling, how sure, any flooding nearby.
- Map & data: the full map, date slider, sortable table and CSV downloads.
- How it works: the method, the measured accuracy (read from the run's own reports, never
  typed in by hand) and the limits.

What the public sees as a "water body" is one entry per named or mapped lake (its fill is
water area / mapped outline, the closest thing to a Full Tank Level we have) plus every
radar-found tank that is not inside a mapped lake (its fill is water area / the largest
area this season's radar has seen, and the page says so).
"""
from __future__ import annotations

import json
import logging
from datetime import date
from pathlib import Path

import pandas as pd
from shapely.geometry import mapping, shape

from . import __version__
from .api import load_outputs

log = logging.getLogger("jalnetra")
TEMPLATE = Path(__file__).parent / "web" / "public.html"
HA_TOL_DEG = 0.00008        # ~9 m: polygon simplification, below the 18 m radar pixel


def _geom(g: dict, tol: float = HA_TOL_DEG) -> dict:
    s = shape(g)
    s = s if s.is_valid else s.buffer(0)
    s = s.simplify(tol, preserve_topology=True)
    m = mapping(s)

    def rnd(c):
        if isinstance(c, (list, tuple)) and c and isinstance(c[0], (int, float)):
            return [round(c[0], 5), round(c[1], 5)]
        return [rnd(x) for x in c]
    return {"type": m["type"], "coordinates": rnd(m["coordinates"])}


def _sensor(scenes: list[dict]) -> str:
    files = " ".join(str(s.get("file", "")) for s in scenes)
    if "S1_" in files:
        return "Sentinel-1 (ESA)"
    if "E04" in files or "EOS04" in files or "EOS-04" in files:
        return "EOS-04 / RISAT-1A (ISRO)"
    return "SAR"


def _round(v, n):
    return None if v is None or pd.isna(v) else round(float(v), n)


def _load_json(p: Path):
    try:
        return json.loads(p.read_text()) if p.exists() else None
    except (OSError, ValueError):
        return None


def _evidence(out: Path, event: str | Path | None) -> dict:
    """Accuracy numbers for the 'How it works' page, read from the run's own reports."""
    ev = {"optical": (_load_json(out / "validation" / "summary.json") or None),
          "sensors": _load_json(out / "sensors" / "summary.json"),
          "event": _load_json(Path(event)) if event else None, "accuracy": None}
    acc = sorted((out / "validation").glob("reference_*_accuracy.json")) if (out / "validation").exists() else []
    if acc:
        ev["accuracy"] = _load_json(acc[-1])
    keep = {"optical": ["matched_dates", "median_iou", "median_precision", "median_recall",
                        "lake_dates_used", "lake_r2", "lake_mae_ha", "lake_median_ratio"],
            "sensors": ["pairs", "median_iou", "lake_pairs", "lake_cover_mae",
                        "lake_cover_bias_a_minus_b", "lake_r2_ha", "patterns"],
            "event": ["pre", "post", "new_water_ha", "urban_rise_ha", "reports", "baseline"]}
    for k, fields in keep.items():
        if ev[k]:
            ev[k] = {f: ev[k].get(f) for f in fields if f in ev[k]}
    a = ev["accuracy"]
    if a:
        ev["accuracy"] = {"date": a.get("date"), "labelled": a.get("labelled"),
                          "cloud_excluded": a.get("cloud_excluded"),
                          "water_or_weeds": {k: a.get("water_or_weeds", {}).get(k)
                                             for k in ("users_accuracy_water", "users_accuracy_ci95",
                                                       "overall_accuracy", "overall_accuracy_ci95")}}
    return ev


def build_data(out_dir: str | Path, names_path: str | Path | None = None,
               event: str | Path | None = None, area: str = "Warangal – Hanamkonda",
               author: str = "", repo: str = "https://github.com/pm2m1/jal-netra", app_url: str = "",
               carto_key: str = "") -> dict:
    out = Path(out_dir)
    if app_url and not app_url.startswith("https://"):
        log.warning("--app-url %r is not an https:// link; leaving the app button out.", app_url)
        app_url = ""
    d = load_outputs(out)
    names = _load_json(Path(names_path)) if names_path else _load_json(out / "tank_names.json")
    names = names or {}
    tnames, lnames = names.get("tanks", {}), names.get("lakes", {})
    if not names:
        log.warning("No tank_names.json: tanks will show as codes. Run `jalnetra name-tanks --out %s`.", out)

    series = pd.DataFrame(d["series"])
    lser = pd.DataFrame(d["lake_series"])
    dates = sorted(set(series["date"]) if not series.empty else set())
    di = {x: i for i, x in enumerate(dates)}
    nd = len(dates)

    lakes = {f["properties"]["id"]: f for f in d["lakes"]["features"]
             if f["properties"].get("flag") != "outside"}
    lake_geoms = {k: shape(f["geometry"]).buffer(0) for k, f in lakes.items()}

    def link(tf) -> str | None:              # the mapped lake a tank belongs to
        tn = tnames.get(tf["properties"]["id"], {})
        if tn.get("lake_id") in lakes:
            return tn["lake_id"]
        tg = shape(tf["geometry"]).buffer(0)
        best, bid = 0.0, None
        for lid, lg in lake_geoms.items():
            if tg.intersects(lg):
                share = tg.intersection(lg).area / max(tg.area, 1e-12)
                if share >= 0.3 and share > best:
                    best, bid = share, lid
        return bid

    entries, geoms = [], {}
    tank_rows = {k: g for k, g in series.groupby("tank_id")} if not series.empty else {}
    lake_rows = {k: g for k, g in lser.groupby("lake_id")} if not lser.empty else {}
    linked: dict[str, list[str]] = {}

    for f in d["tanks"]["features"]:
        p = f["properties"]
        lid = link(f)
        if lid:
            linked.setdefault(lid, []).append(p["id"])
        fill, water, q = [None] * nd, [None] * nd, [2] * nd
        for r in tank_rows.get(p["id"], pd.DataFrame()).itertuples():
            i = di[r.date]
            fill[i], water[i] = _round(r.fill_corr, 3), _round(r.water_ha_corr, 2)
            q[i] = 1 if (bool(r.partial) or bool(r.wind_flag)) else 0
        tn = tnames.get(p["id"], {})
        entries.append({"id": p["id"], "type": "tank", "kind": p.get("kind", "tank"),
                        "name": tn.get("lake") if lid else None, "lake": lid,
                        "near": tn.get("place"), "near_km": tn.get("place_km"),
                        "town": tn.get("town"), "town_km": tn.get("town_km"),
                        "lat": p["lat"], "lon": p["lon"], "area_ha": _round(p.get("bed_ha"), 2),
                        "basis": "season", "fill": fill, "water": water, "q": q, "flag": None})
        geoms[p["id"]] = _geom(f["geometry"])

    for lid, f in lakes.items():
        p = f["properties"]
        fill, water, q = [None] * nd, [None] * nd, [2] * nd
        for r in lake_rows.get(lid, pd.DataFrame()).itertuples():
            if r.date not in di:
                continue
            i = di[r.date]
            if r.coverage < 0.5:
                continue
            fill[i], water[i] = _round(r.cover, 3), _round(r.water_ha, 2)
            q[i] = 1 if r.coverage < 0.9 else 0
        ln = lnames.get(lid, {})
        osm = p.get("name", "")
        nm = ln.get("lake") or ({"en": osm, "te": osm, "hi": osm}
                                if osm and not osm.startswith("unnamed") else None)
        entries.append({"id": lid, "type": "lake", "kind": "lake", "name": nm, "lake": None,
                        "tanks": linked.get(lid, []),
                        "near": ln.get("place"), "near_km": ln.get("place_km"),
                        "town": ln.get("town"), "town_km": ln.get("town_km"),
                        "lat": p["lat"], "lon": p["lon"], "area_ha": _round(p.get("outline_ha"), 2),
                        "basis": "outline", "fill": fill, "water": water, "q": q, "flag": p.get("flag"),
                        "peak": _round(p.get("peak_cover"), 3), "peak_date": p.get("peak_date")})
        geoms[lid] = _geom(f["geometry"])

    floods = []
    for f in d["floods"]["features"]:
        p = f["properties"]
        if p.get("date") not in di:
            continue
        c = shape(f["geometry"]).representative_point()
        floods.append({"d": di[p["date"]], "k": p.get("kind") or "flood", "ha": _round(p.get("area_ha"), 2),
                       "lat": round(c.y, 5), "lon": round(c.x, 5), "g": _geom(f["geometry"])})

    lats = [e["lat"] for e in entries] or [0]
    lons = [e["lon"] for e in entries] or [0]
    return {"meta": {"area": area, "sensor": _sensor(d["scenes"]), "dates": dates,
                     "generated": date.today().isoformat(), "version": __version__,
                     "bbox": [min(lons), min(lats), max(lons), max(lats)],
                     "names_source": names.get("source"), "has_names": bool(names),
                     "repo": repo, "author": author, "app_url": app_url,
                     "carto_key": carto_key},
            "entries": entries, "geoms": geoms, "floods": floods, "evidence": _evidence(out, event)}


def build_site(out_dir: str | Path, dest: str | Path = "docs/index.html", names_path=None,
               event=None, area: str = "Warangal – Hanamkonda", author: str = "",
               repo: str = "https://github.com/pm2m1/jal-netra", app_url: str = "",
               carto_key: str = "") -> dict:
    data = build_data(out_dir, names_path, event, area, author, repo, app_url, carto_key)
    blob = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    html = TEMPLATE.read_text(encoding="utf-8").replace("/*__JALNETRA_DATA__*/null", blob, 1)
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(html, encoding="utf-8")
    (dest.parent / ".nojekyll").touch()
    simple = [e for e in data["entries"] if not (e["type"] == "tank" and (e["lake"] or e["kind"] == "river"))]
    return {"dest": str(dest), "size_kb": round(dest.stat().st_size / 1024),
            "dates": len(data["meta"]["dates"]), "water_bodies_public": len(simple),
            "tanks": sum(e["type"] == "tank" for e in data["entries"]),
            "lakes": sum(e["type"] == "lake" for e in data["entries"]),
            "named": sum(1 for e in simple if e["name"] or e["near"]),
            "flood_polygons": len(data["floods"]), "sensor": data["meta"]["sensor"]}


__all__ = ["build_data", "build_site"]
