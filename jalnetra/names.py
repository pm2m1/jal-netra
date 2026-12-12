"""Human names for detected tanks, from OpenStreetMap, in English, Telugu and Hindi.

A villager looks for "Rangampet cheruvu", not "T030". For every tank this module finds:
- the named OSM lake it overlaps (if any), e.g. "Bhadrakali Lake";
- the nearest village / town / suburb, e.g. "Rangampet";
- the nearest town or city, for context, e.g. "Hanamkonda".

Names come with OSM's `name:te` and `name:hi` where mappers added them; otherwise the
English (or local) name is used as is. Nothing is machine-translated, so no name is
invented. One Overpass request covers the whole area.
"""
from __future__ import annotations

import json
import logging
import math
from pathlib import Path

from shapely.geometry import shape

from .lakes import OVERPASS_URL

log = logging.getLogger("jalnetra")

PLACE_KINDS = ("city", "town", "suburb", "village", "hamlet", "neighbourhood", "locality")
TOWN_KINDS = ("city", "town")


def overpass_query(bbox, pad_deg: float = 0.03) -> str:
    """Places (points) and named water bodies (tags only) in the box, padded a little so
    tanks at the edge still find the village just outside it."""
    w, s, e, n = bbox
    b = f"{s - pad_deg:.5f},{w - pad_deg:.5f},{n + pad_deg:.5f},{e + pad_deg:.5f}"
    kinds = "|".join(PLACE_KINDS)
    return (f"[out:json][timeout:120];("
            f'node["place"~"^({kinds})$"]["name"]({b});'
            f'way["natural"="water"]["name"]({b});relation["natural"="water"]["name"]({b});'
            f'way["landuse"="reservoir"]["name"]({b});relation["landuse"="reservoir"]["name"]({b});'
            f");out tags center;")


def _names(tags: dict) -> dict:
    local = tags.get("name", "")
    en = tags.get("name:en") or local
    return {"en": en, "te": tags.get("name:te") or en, "hi": tags.get("name:hi") or en}


def parse_overpass(data: dict) -> tuple[list[dict], dict]:
    """-> (places [{kind, lat, lon, names}], water names {osm_id: names})."""
    places, water = [], {}
    for el in data.get("elements", []):
        tags = el.get("tags", {})
        if not tags.get("name"):
            continue
        if el["type"] == "node" and tags.get("place") in PLACE_KINDS:
            places.append({"kind": tags["place"], "lat": el["lat"], "lon": el["lon"], "names": _names(tags)})
        elif el["type"] in ("way", "relation"):
            water[f"{el['type']}/{el['id']}"] = _names(tags)
    return places, water


# Public Overpass servers (OSM wiki list). The main one often answers 502/504 when busy.
MIRRORS = (OVERPASS_URL, "https://overpass.kumi.systems/api/interpreter",
           "https://overpass.private.coffee/api/interpreter")


def fetch(bbox, url: str | None = None, timeout: float = 180.0, client=None, tries: int = 2,
          wait_s: float = 5.0) -> dict:
    """POST the query, trying each mirror `tries` times; raises the last error if all fail."""
    import time

    import httpx
    cl = client or httpx.Client(timeout=timeout, headers={"User-Agent": "jalnetra/0.6 (academic)"})
    q = overpass_query(bbox)
    last = None
    for u in ([url] if url else list(MIRRORS)):
        for k in range(tries):
            try:
                r = cl.post(u, data={"data": q})
                r.raise_for_status()
                return r.json()
            except Exception as e:                       # 429/502/504, timeouts, bad JSON
                last = e
                log.warning("Overpass %s failed (%s), attempt %d/%d", u, getattr(e, "args", [e])[0], k + 1, tries)
                if wait_s:
                    time.sleep(wait_s * (k + 1))
    raise RuntimeError(f"All Overpass servers failed; last error: {last}")


def _km(lat1, lon1, lat2, lon2) -> float:
    p = math.pi / 180
    a = (math.sin((lat2 - lat1) * p / 2) ** 2
         + math.cos(lat1 * p) * math.cos(lat2 * p) * math.sin((lon2 - lon1) * p / 2) ** 2)
    return 12742 * math.asin(math.sqrt(a))


def _nearest(places, lat, lon, kinds=None):
    best, bd = None, float("inf")
    for p in places:
        if kinds and p["kind"] not in kinds:
            continue
        d = _km(lat, lon, p["lat"], p["lon"])
        if d < bd:
            best, bd = p, d
    return best, bd


def _near(places, lat, lon) -> dict:
    place, pkm = _nearest(places, lat, lon)
    town, tkm = _nearest(places, lat, lon, TOWN_KINDS)
    return {"place": place["names"] if place else None,
            "place_km": round(pkm, 1) if place else None,
            "town": town["names"] if town else None,
            "town_km": round(tkm, 1) if town else None}


def assign(tanks_fc: dict, lakes_fc: dict | None, places: list[dict], water: dict,
           min_overlap: float = 0.3) -> dict:
    """{"tanks": {id: {lake, lake_id, place, town, place_km, town_km}},
        "lakes": {id: {lake, place, town, place_km, town_km}}}; names are {en, te, hi} or None.

    A tank takes a lake's name when at least `min_overlap` of the tank (or of the lake)
    lies inside the other, so a tank that only touches a lake shore keeps its village name.
    """
    lakes, lake_out = [], {}
    for f in (lakes_fc or {}).get("features", []):
        pr = f.get("properties", {})
        nm = water.get(pr.get("osm_id", ""))
        if nm is None and pr.get("name") and not str(pr["name"]).startswith("unnamed"):
            nm = {"en": pr["name"], "te": pr["name"], "hi": pr["name"]}
        g = shape(f["geometry"])
        g = g if g.is_valid else g.buffer(0)
        if nm:
            lakes.append((g, nm, pr.get("id")))
        rp = g.representative_point()
        lake_out[pr.get("id")] = {"lake": nm, **_near(places, rp.y, rp.x)}
    tank_out = {}
    for f in tanks_fc.get("features", []):
        pr = f["properties"]
        tg = shape(f["geometry"])
        tg = tg if tg.is_valid else tg.buffer(0)
        lake, lake_id, best = None, None, 0.0
        for lg, nm, lid in lakes:
            if not tg.intersects(lg):
                continue
            inter = tg.intersection(lg).area
            share = max(inter / max(tg.area, 1e-12), inter / max(lg.area, 1e-12))
            if share >= min_overlap and share > best:
                lake, lake_id, best = nm, lid, share
        tank_out[pr["id"]] = {"lake": lake, "lake_id": lake_id, **_near(places, pr["lat"], pr["lon"])}
    return {"tanks": tank_out, "lakes": lake_out}


def name_tanks(out_dir: str | Path, bbox=None, client=None, overpass_json: str | Path | None = None) -> Path:
    """Write <out>/tank_names.json ({tanks, lakes, source}). `overpass_json` lets you reuse a saved Overpass reply."""
    out = Path(out_dir)
    tanks = json.loads((out / "tanks.geojson").read_text())
    lakes_p = out / "lakes.geojson"
    lakes = json.loads(lakes_p.read_text()) if lakes_p.exists() else None
    if bbox is None:
        from shapely.geometry import shape as _s
        from shapely.ops import unary_union
        bbox = unary_union([_s(f["geometry"]) for f in tanks["features"]]).bounds
    cached = out / "osm_places.json"
    if overpass_json:
        data = json.loads(Path(overpass_json).read_text())
    else:
        try:
            data = fetch(bbox, client=client)
            cached.write_text(json.dumps(data))
        except RuntimeError:
            if not cached.exists():
                raise
            log.warning("OpenStreetMap is not answering; reusing the saved reply %s", cached)
            data = json.loads(cached.read_text())
    places, water = parse_overpass(data)
    names = assign(tanks, lakes, places, water)
    t = names["tanks"]
    named = sum(1 for v in t.values() if v["lake"] or v["place"])
    log.info("Places: %d, named water bodies: %d, tanks named: %d/%d",
             len(places), len(water), named, len(t))
    names["source"] = "OpenStreetMap contributors (ODbL)"
    dest = out / "tank_names.json"
    dest.write_text(json.dumps(names, ensure_ascii=False, indent=1))
    return dest


__all__ = ["overpass_query", "parse_overpass", "fetch", "assign", "name_tanks"]
