"""Tank outlines and per-tank water statistics."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from pyproj import Transformer
from rasterio import features
from scipy import ndimage as ndi
from shapely.geometry import mapping, shape
import shapely
from shapely.ops import unary_union


def shp_transform(fn, geom):
    """Reproject a shapely geometry with a pyproj transform (x, y arrays in, tuple out)."""
    try:
        return shapely.transform(geom, lambda x, y: fn(x, y), interleaved=False)
    except TypeError:  # shapely < 2.1
        from shapely.ops import transform
        return transform(fn, geom)


def water_frequency(masks: np.ndarray, valid: np.ndarray | None = None) -> np.ndarray:
    """Fraction of valid dates on which each pixel was water. masks: (T, H, W) bool."""
    if valid is None:
        valid = np.ones_like(masks, dtype=bool)
    n = np.maximum(valid.sum(axis=0), 1)
    return (masks & valid).sum(axis=0) / n


def tanks_from_frequency(freq: np.ndarray, min_frequency: float, min_area_px: int,
                         exclude: np.ndarray | None = None) -> np.ndarray:
    """Label image of tank beds: pixels that were water on at least `min_frequency` of dates.

    One-off flood water (seen on 1-2 dates) falls below min_frequency and is left out.
    `exclude` (bool) removes areas such as permanent rivers.
    """
    bed = freq >= min_frequency
    if exclude is not None:
        bed &= ~exclude
    bed = ndi.binary_closing(bed, structure=np.ones((3, 3), bool))
    lab, n = ndi.label(bed)
    if n == 0:
        return lab
    sizes = np.bincount(lab.ravel())
    keep = np.flatnonzero(sizes >= min_area_px)
    keep = keep[keep > 0]
    # Relabel 1..K, biggest first so T001 is the largest tank.
    keep = keep[np.argsort(-sizes[keep])]
    out = np.zeros_like(lab)
    for new, old in enumerate(keep, start=1):
        out[lab == old] = new
    return out


def drop_dark_land(labels: np.ndarray, masks: np.ndarray, co_stack: np.ndarray,
                   max_median_db: float = -19.0, ambiguous_db: float = -20.5,
                   min_area_cv: float = 0.1, protect: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Remove "tanks" that are really always-dark land (sand, tarmac, radar shadow).

    Two physical priors, both to be checked on real scenes:
    1. Calm open water in C-band is usually well below -19 dB. For each candidate take
       the median co-pol of its water pixels on every date and keep the lowest (its
       calmest date). Brighter than `max_median_db` -> land.
    2. Between `max_median_db` and `ambiguous_db` the call is unclear (small water bodies
       look brighter because their edges blur). There, a monsoon tank changes size while
       a sand bar or tarmac patch does not: if the mapped area barely changes over the
       season (coefficient of variation < `min_area_cv`) -> land.

    Candidates with at least half their pixels inside `protect` (mapped lake outlines)
    are never dropped: a mapped lake is not dark land.

    Returns (new_labels, dark_land_mask). Use the mask to strip those pixels from the
    per-date water masks as well.
    """
    n = int(labels.max())
    best = np.full(n + 1, np.inf)
    areas = np.zeros((masks.shape[0], n + 1))
    for t_idx in range(masks.shape[0]):
        m = masks[t_idx] & (labels > 0) & np.isfinite(co_stack[t_idx])
        areas[t_idx] = np.bincount(labels[m], minlength=n + 1)
        if not m.any():
            continue
        lab = labels[m]
        vals = co_stack[t_idx][m]
        order = np.argsort(lab, kind="stable")
        lab, vals = lab[order], vals[order]
        starts = np.r_[0, np.flatnonzero(np.diff(lab)) + 1]
        for st, en in zip(starts, np.r_[starts[1:], lab.size]):
            if en - st >= 5:
                best[lab[st]] = min(best[lab[st]], float(np.median(vals[st:en])))
    mean_a = areas.mean(axis=0)
    cv = np.where(mean_a > 0, areas.std(axis=0) / np.maximum(mean_a, 1e-9), 0.0)
    safe = np.zeros(n + 1, bool)
    if protect is not None:
        tot = np.bincount(labels.ravel(), minlength=n + 1)
        ins = np.bincount(labels.ravel(), weights=protect.ravel(), minlength=n + 1)
        safe = ins >= 0.5 * np.maximum(tot, 1)
    dropped = [t for t in range(1, n + 1) if not safe[t] and
               (best[t] > max_median_db or (best[t] > ambiguous_db and cv[t] < min_area_cv))]
    keep = [t for t in range(1, n + 1) if t not in set(dropped)]
    remap = np.zeros(n + 1, dtype=labels.dtype)
    for new, old in enumerate(keep, start=1):
        remap[old] = new
    return remap[labels], np.isin(labels, dropped)


def tanks_from_geojson(path: str | Path, transform, crs, shape_hw) -> tuple[np.ndarray, list[str]]:
    """Rasterise user-supplied tank polygons (WGS84 GeoJSON) onto the analysis grid."""
    gj = json.loads(Path(path).read_text())
    to_grid = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform
    shapes, names = [], []
    for i, feat in enumerate(gj["features"], start=1):
        geom = shp_transform(to_grid, shape(feat["geometry"]))
        props = feat.get("properties") or {}
        names.append(str(props.get("name") or props.get("id") or f"T{i:03d}"))
        shapes.append((mapping(geom), i))
    lab = features.rasterize(shapes, out_shape=shape_hw, transform=transform, fill=0, dtype="int32")
    return lab, names


def tank_stats(labels: np.ndarray, water: np.ndarray, valid: np.ndarray,
               pixel_area_m2: float) -> dict[int, dict]:
    """Water area (ha) and fill fraction per tank for one date."""
    n = int(labels.max())
    if n == 0:
        return {}
    idx = labels.ravel()
    total = np.bincount(idx, minlength=n + 1)
    wet = np.bincount(idx, weights=(water & valid).ravel(), minlength=n + 1)
    seen = np.bincount(idx, weights=valid.ravel(), minlength=n + 1)
    ha = pixel_area_m2 / 1e4
    out = {}
    for t in range(1, n + 1):
        out[t] = {
            "water_ha": float(wet[t] * ha),
            "bed_ha": float(total[t] * ha),
            "fill": float(wet[t] / total[t]) if total[t] else 0.0,
            "coverage": float(seen[t] / total[t]) if total[t] else 0.0,
        }
    return out


def label_polygons(labels: np.ndarray, transform, crs, names: list[str] | None = None) -> list[dict]:
    """Vectorise a label image to WGS84 GeoJSON features with id, name, centroid."""
    to_wgs = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform
    geoms: dict[int, list] = {}
    for geom, val in features.shapes(labels.astype("int32"), mask=labels > 0, transform=transform):
        geoms.setdefault(int(val), []).append(shape(geom))
    feats = []
    for t in sorted(geoms):
        g = unary_union(geoms[t]).simplify(transform.a * 0.5)
        g_wgs = shp_transform(to_wgs, g)
        c = g_wgs.centroid
        tid = f"T{t:03d}"
        # Long thin bodies are rivers/canals, not tanks.
        rect = g.minimum_rotated_rectangle
        xs, ys = rect.exterior.coords.xy
        sides = sorted({round(((xs[i + 1] - xs[i]) ** 2 + (ys[i + 1] - ys[i]) ** 2) ** 0.5, 3) for i in range(4)})
        aspect = sides[-1] / max(sides[0], 1e-9) if len(sides) > 1 else 1.0
        kind = "river" if aspect > 6 or (g.area / max(rect.area, 1e-9) < 0.25 and aspect > 3) else "tank"
        feats.append({
            "type": "Feature",
            "geometry": mapping(g_wgs),
            "properties": {
                "id": tid,
                "label": t,
                "name": names[t - 1] if names and t - 1 < len(names) else tid,
                "kind": "tank" if names else kind,
                "lon": round(c.x, 6),
                "lat": round(c.y, 6),
            },
        })
    return feats
