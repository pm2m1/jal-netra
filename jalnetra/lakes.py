"""Known lake outlines: per-lake contrast detection and a confidence flag.

Why this exists
---------------
The season-wide rule "water = co-pol below about -13 dB" misses lakes whose surface is
only partly smooth: urban lakes with floating weeds, algae or emergent grass, or
shallow water with ripples. On real EOS-04 data (Bhadrakali Lake, Hanamkonda, 2025
monsoon) the open part of such a lake was only -13 to -15 dB, right at the global cut,
and speckle broke it into scattered pixels that were then cleaned away.

Given an outline (OpenStreetMap or your own), this module:
1. Measures the land around each lake (a ring a little outside the outline).
2. Inside the outline, calls a pixel water if it is clearly darker than that land:
   co_db < min(land_ref - contrast_db, max_db).
3. Reports, per lake and date, how much of the outline the radar sees as water. If
   that stays low all season, it looks at the rest of the bed: if it reads like the
   land around it, the lake simply did not fill ("partly_full"); if it is clearly darker
   than land but not water-dark (weeds, algae, wet mud, rough water), radar cannot
   judge and the lake is flagged "check_optical" for a look at a clear optical image.

The outline only limits where the contrast rule may add water. Pixels outside every
outline are decided by the normal detector only.
"""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
from pyproj import Geod, Transformer
from rasterio import features
from scipy import ndimage as ndi
from shapely.geometry import LineString, Polygon, mapping, shape
from shapely.ops import linemerge, polygonize, unary_union

from .tanks import shp_transform

log = logging.getLogger("jalnetra")

OVERPASS_URL = "https://overpass-api.de/api/interpreter"
# OSM water= values that are flowing or artificial channels, not lakes/tanks.
NOT_LAKES = {"river", "canal", "stream", "drain", "ditch", "riverbank", "wastewater",
             "lock", "fish_pass", "stream_pool"}
_GEOD = Geod(ellps="WGS84")


# ---------------------------------------------------------------- OpenStreetMap ----

def overpass_query(bbox) -> str:
    w, s, e, n = bbox
    b = f"{s},{w},{n},{e}"
    return (f"[out:json][timeout:120];("
            f'way["natural"="water"]({b});relation["natural"="water"]({b});'
            f'way["landuse"="reservoir"]({b});relation["landuse"="reservoir"]({b});'
            f");out geom;")


def _ring(geometry) -> list[tuple[float, float]]:
    return [(p["lon"], p["lat"]) for p in geometry or []]


def osm_to_features(data: dict, min_area_ha: float = 2.0) -> list[dict]:
    """Turn an Overpass `out geom` response into WGS84 polygon features (lakes only)."""
    elements = data.get("elements", [])
    rel_ways = {m["ref"] for el in elements if el["type"] == "relation"
                for m in el.get("members", []) if m.get("type") == "way"}
    feats = []
    for el in elements:
        tags = el.get("tags", {})
        if tags.get("water") in NOT_LAKES or tags.get("waterway"):
            continue
        geom = None
        if el["type"] == "way":
            if el["id"] in rel_ways:          # drawn as part of a multipolygon relation
                continue
            pts = _ring(el.get("geometry"))
            if len(pts) >= 4 and pts[0] == pts[-1]:
                geom = Polygon(pts)
        elif el["type"] == "relation":
            outer, inner = [], []
            for m in el.get("members", []):
                pts = _ring(m.get("geometry"))
                if len(pts) >= 2:
                    (inner if m.get("role") == "inner" else outer).append(LineString(pts))
            if outer:
                o = unary_union(list(polygonize(linemerge(outer))))
                i = unary_union(list(polygonize(linemerge(inner)))) if inner else None
                geom = o.difference(i) if i is not None and not i.is_empty else o
        if geom is None or geom.is_empty:
            continue
        if not geom.is_valid:
            geom = geom.buffer(0)
        area_ha = abs(_GEOD.geometry_area_perimeter(geom)[0]) / 1e4
        if area_ha < min_area_ha:
            continue
        name = tags.get("name:en") or tags.get("name") or ""
        feats.append({"type": "Feature", "geometry": mapping(geom),
                      "properties": {"name": name, "osm_id": f"{el['type']}/{el['id']}",
                                     "water": tags.get("water", tags.get("landuse", "")),
                                     "area_ha": round(area_ha, 2)}})
    feats.sort(key=lambda f: -f["properties"]["area_ha"])
    for i, f in enumerate(feats, 1):
        f["properties"]["id"] = f"L{i:03d}"
        if not f["properties"]["name"]:
            f["properties"]["name"] = f"unnamed lake {f['properties']['id']}"
    return feats


def fetch_osm_lakes(bbox, min_area_ha: float = 2.0, url: str = OVERPASS_URL,
                    timeout: float = 180.0, client=None) -> dict:
    """Download lake/tank/reservoir outlines in the AOI from OpenStreetMap (Overpass API)."""
    import httpx
    cl = client or httpx.Client(timeout=timeout, headers={"User-Agent": "jalnetra/0.2 (academic)"})
    r = cl.post(url, data={"data": overpass_query(bbox)})
    r.raise_for_status()
    return {"type": "FeatureCollection", "features": osm_to_features(r.json(), min_area_ha)}


# ------------------------------------------------------------------- raster side ----

def rasterize(fc: dict, transform, crs, shape_hw) -> tuple[np.ndarray, list[dict]]:
    """Label image of lake outlines (1..n, in feature order; smaller lakes drawn last so
    a pond inside a bigger outline keeps its own label)."""
    to_grid = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform
    props, shapes = [], []
    for i, f in enumerate(fc["features"], 1):
        g = shp_transform(to_grid, shape(f["geometry"]))
        props.append(dict(f.get("properties") or {}, _grid_area_m2=g.area))
        shapes.append((mapping(g), i))
    order = sorted(range(len(shapes)), key=lambda k: -props[k]["_grid_area_m2"])
    lab = features.rasterize([shapes[k] for k in order], out_shape=shape_hw, transform=transform,
                             fill=0, dtype="int32") if shapes else np.zeros(shape_hw, np.int32)
    return lab, props


def rings(labels: np.ndarray, inner_px: int, outer_px: int) -> np.ndarray:
    """Label image of a land ring around each lake: pixels between inner_px and outer_px
    outside the outline, assigned to the nearest lake."""
    outside = labels == 0
    if not (~outside).any():
        return np.zeros_like(labels)
    dist, (iy, ix) = ndi.distance_transform_edt(outside, return_indices=True)
    return np.where(outside & (dist > inner_px) & (dist <= outer_px), labels[iy, ix], 0)


def grouped_median(values: np.ndarray, labels: np.ndarray, n: int, min_count: int = 1) -> np.ndarray:
    """Median of `values` per label 1..n (index 0 unused); NaN where fewer than min_count."""
    out = np.full(n + 1, np.nan)
    sel = (labels > 0) & np.isfinite(values)
    if not sel.any():
        return out
    lab, val = labels[sel], values[sel]
    order = np.lexsort((val, lab))
    lab, val = lab[order], val[order]
    starts = np.r_[0, np.flatnonzero(np.diff(lab)) + 1]
    ends = np.r_[starts[1:], lab.size]
    for s, e in zip(starts, ends):
        if e - s >= min_count:
            out[lab[s]] = float(np.median(val[s:e]))
    return out


def contrast_water(co_db: np.ndarray, labels: np.ndarray, ring: np.ndarray, contrast_db: float,
                   max_db: float, min_px: int = 5, exclude: np.ndarray | None = None,
                   min_ring_px: int = 30) -> tuple[np.ndarray, np.ndarray]:
    """Water inside lake outlines by contrast with the surrounding land.

    Returns (mask, land_ref_db per label). `exclude` (e.g. pixels already called water)
    is left out of the land reference so neighbouring ponds do not drag it down.
    """
    n = int(labels.max())
    if n == 0:
        return np.zeros(labels.shape, bool), np.full(1, np.nan)
    ring_use = ring if exclude is None else np.where(exclude, 0, ring)
    ref = grouped_median(co_db, ring_use, n, min_ring_px)
    thr = np.minimum(ref - contrast_db, max_db)
    thr[0] = -np.inf
    thr = np.where(np.isfinite(thr), thr, -np.inf)       # no land reference -> add nothing
    with np.errstate(invalid="ignore"):
        m = (labels > 0) & (co_db < thr[labels])
    if min_px > 1 and m.any():
        lab, k = ndi.label(m)
        sizes = np.bincount(lab.ravel(), minlength=k + 1)
        m &= sizes[lab] >= min_px
    return m, ref


def lake_stats(labels: np.ndarray, water: np.ndarray, valid: np.ndarray, co_db: np.ndarray,
               ref: np.ndarray, px_m2: float, edge_px: int = 2) -> dict[int, dict]:
    n = int(labels.max())
    if n == 0:
        return {}
    idx = labels.ravel()
    total = np.bincount(idx, minlength=n + 1)
    seen = np.bincount(idx, weights=valid.ravel(), minlength=n + 1)
    wet = np.bincount(idx, weights=(water & valid).ravel(), minlength=n + 1)
    wmed = grouped_median(co_db, np.where(water & valid, labels, 0), n)
    # "Rest of the bed": not water, and at least `edge_px` pixels away from both detected water
    # and the outline edge. Pixels next to a shoreline are part water, part land, so they
    # read in between and would make every full lake look "weedy".
    inner = ndi.binary_erosion(labels > 0, iterations=edge_px) if edge_px else labels > 0
    near_w = ndi.binary_dilation(water, iterations=edge_px) if edge_px else water
    rest = ~water & valid & inner & ~near_w
    rmed = grouped_median(co_db, np.where(rest, labels, 0), n, min_count=10)
    ha = px_m2 / 1e4
    out = {}
    for t in range(1, n + 1):
        if not total[t]:
            continue
        r = ref[t] if t < len(ref) else np.nan
        out[t] = {"outline_ha": float(total[t] * ha), "water_ha": float(wet[t] * ha),
                  "cover": float(wet[t] / max(seen[t], 1)), "coverage": float(seen[t] / total[t]),
                  "land_ref_db": None if not np.isfinite(r) else round(float(r), 2),
                  "water_median_db": None if not np.isfinite(wmed[t]) else round(float(wmed[t]), 2),
                  "contrast_db": None if not (np.isfinite(r) and np.isfinite(wmed[t]))
                  else round(float(r - wmed[t]), 2),
                  # How much darker than the surrounding land the NOT-water part of the lake is.
                  # ~0 = it looks like land (dry bed, fields); several dB = something in between
                  # (weeds, wet mud, rough water) that radar cannot call.
                  "rest_gap_db": None if not (np.isfinite(r) and np.isfinite(rmed[t]))
                  else round(float(r - rmed[t]), 2)}
    return out


def flag(peak_cover: float, max_coverage: float, check_cover: float,
         rest_gap_db: float | None = None, gap_db: float = 2.5) -> tuple[str, str]:
    """Confidence flag for one lake over the season.

    ok            radar water covers most of the outline at the season peak
    partly_full   less than that, but the rest of the bed looks like ordinary land: most
                  likely a tank that did not fill (the usual case for irrigation tanks)
    check_optical less than that, and the rest of the bed is clearly darker than the land
                  around it but not dark enough for water: weeds, algae, wet mud or rough
                  water. Radar cannot tell these apart.
    no_radar      no radar coverage over most of the lake
    """
    if max_coverage < 0.5:
        return "no_radar", "No radar coverage over most of this lake on any date."
    if peak_cover >= check_cover:
        return "ok", "Radar sees water over most of the outline at the season peak."
    if rest_gap_db is not None and rest_gap_db >= gap_db:
        return ("check_optical",
                f"Radar saw water on at most {peak_cover:.0%} of the outline, and the rest of the lake is "
                f"{rest_gap_db:.1f} dB darker than the land around it but not dark enough for open water: "
                "weeds, algae, wet mud or rough water. Check a clear Sentinel-2 / LISS image.")
    return ("partly_full",
            f"Radar saw water on at most {peak_cover:.0%} of the outline; the rest reads like the land "
            "around it. Usually a low or dry bed, but rough or weedy water can look the same: check a "
            "clear optical image before calling it empty.")


def load_outlines(path: str | Path) -> dict | None:
    p = Path(path)
    if not str(path) or not p.exists():
        if str(path):
            log.warning("Lake outlines %s not found; per-lake check is off. Run `jalnetra lakes`.", p)
        return None
    fc = json.loads(p.read_text())
    for i, f in enumerate(fc.get("features", []), 1):
        pr = f.setdefault("properties", {})
        pr.setdefault("id", f"L{i:03d}")
        pr.setdefault("name", pr["id"])
        if isinstance(f["geometry"], dict) and f["geometry"]["type"] not in ("Polygon", "MultiPolygon"):
            raise ValueError(f"Lake {pr['id']} is not a polygon ({f['geometry']['type']})")
    return fc


__all__ = ["fetch_osm_lakes", "osm_to_features", "rasterize", "rings", "contrast_water",
           "lake_stats", "flag", "load_outlines", "grouped_median"]
