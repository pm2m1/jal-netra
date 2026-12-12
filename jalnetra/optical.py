"""Check radar water against Sentinel-2 (optical) water on clear days.

For every radar date in an output folder:
1. Find Sentinel-2 L2A scenes within +/- `days` (Earth Search STAC, public, no login).
2. Read the scene classification (SCL) for the AOI and keep only clear pixels
   (SCL 2 dark area, 4 vegetation, 5 bare, 6 water). Clouds, shadows, cirrus,
   saturated and unclassified pixels are excluded.
3. Pick the day with the most clear area (small penalty per day of gap).
4. Optical water = NDWI (green - NIR) / (green + NIR) > threshold (McFeeters 1996),
   resampled onto the radar grid. SCL's own water class is reported too, as a second
   optical estimate.
5. Compare radar and optical water on pixels that are clear in both: IoU, precision,
   recall, areas; per lake if lake outlines exist.

What this proves and what it does not:
- Optical "water" is open water. Water under floating weeds or dense rice looks like
  vegetation to Sentinel-2 too, so both sensors miss it the same way.
- Radar and optical dates differ by up to `days`. During a flood or a fast refill that
  gap alone causes disagreement; the report lists the gap per date.
- 10 m optical is averaged to the 18 m radar grid, so thin shorelines differ.

Reflectance offset: Sentinel-2 processing baseline 04.00+ shifts L2A values by +1000.
Earth Search marks whether it already removed this (`earthsearch:boa_offset_applied`),
but the flag and the published band offsets have disagreed in the past. So the offset is
decided from the data: with the shift, no clear pixel is darker than ~1000 DN; without it,
clear water is a few hundred DN in green and NIR (see detect_offset).
"""
from __future__ import annotations

import datetime as dt
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT

from .landcover import GDAL_HTTP, grid_bbox_wgs84, grid_from_outputs

log = logging.getLogger("jalnetra")

STAC_URL = "https://earth-search.aws.element84.com/v1"
COLLECTION = "sentinel-2-l2a"
CLEAR_SCL = (2, 4, 5, 6)
SCL_WATER = 6


# ------------------------------------------------------------------------ search ----

def stac_search(url: str, body: dict, client=None, max_pages: int = 50) -> list[dict]:
    """POST /search with paging (works for Earth Search and Planetary Computer)."""
    import httpx
    cl = client or httpx.Client(timeout=60.0, headers={"User-Agent": "jalnetra/0.4 (academic)"})
    items, req = [], ("POST", f"{url.rstrip('/')}/search", body)
    for _ in range(max_pages):
        method, href, payload = req
        r = cl.post(href, json=payload) if method == "POST" else cl.get(href)
        r.raise_for_status()
        js = r.json()
        items += js.get("features", [])
        nxt = next((l for l in js.get("links", []) if l.get("rel") == "next"), None)
        if not nxt or not js.get("features"):
            break
        if nxt.get("method", "GET").upper() == "POST":
            req = ("POST", nxt["href"], {**payload, **(nxt.get("body") or {})})
        else:
            req = ("GET", nxt["href"], None)
    return items


def search_s2(bbox, start: str, end: str, max_cloud: float = 80.0, url: str = STAC_URL,
              client=None, limit: int = 100) -> list[dict]:
    """STAC search for Sentinel-2 L2A items intersecting bbox in [start, end]."""
    body = {"collections": [COLLECTION], "bbox": list(bbox), "datetime": f"{start}/{end}",
            "limit": limit, "query": {"eo:cloud_cover": {"lt": max_cloud}}}
    return stac_search(url, body, client)


def by_day(items: list[dict]) -> dict[str, list[dict]]:
    """Group items by acquisition day (tiles of one overpass are mosaicked)."""
    out: dict[str, list[dict]] = {}
    for it in items:
        out.setdefault(it["properties"]["datetime"][:10], []).append(it)
    return dict(sorted(out.items()))


# ------------------------------------------------------------------------ reading ----

def read_to_grid(href: str, grid, resampling=Resampling.average) -> np.ndarray:
    """Read one band onto the radar grid; 0 (S2 no-data) becomes NaN."""
    crs, tr, w, h = grid
    with rasterio.Env(**GDAL_HTTP), rasterio.open(href) as src, \
            WarpedVRT(src, crs=crs, transform=tr, width=w, height=h, resampling=resampling,
                      src_nodata=0, nodata=0) as vrt:
        a = vrt.read(1).astype("float32")
    a[a == 0] = np.nan
    return a


def mosaic(items: list[dict], key: str, grid, resampling) -> np.ndarray:
    out = None
    for it in items:
        a = read_to_grid(it["assets"][key]["href"], grid, resampling)
        out = a if out is None else np.where(np.isnan(out), a, out)
    return out


def day_scl(items: list[dict], grid) -> np.ndarray:
    a = mosaic(items, "scl", grid, Resampling.nearest)
    return np.nan_to_num(a, nan=0).astype(np.uint8)


def detect_offset(green_dn: np.ndarray, nir_dn: np.ndarray, scl: np.ndarray, items: list[dict]) -> tuple[float, str]:
    """Is the +1000 DN shift (processing baseline 04.00+) still in the data?

    With the shift, no clear pixel reads below ~1000 DN; without it, clear water reads a few
    hundred DN in green and NIR. So the 0.5th percentile of the darker band over all clear
    pixels decides. (Turbid water raises NIR but not green, so it cannot fake a shift.)
    """
    clear = np.isin(scl, CLEAR_SCL) & np.isfinite(green_dn) & np.isfinite(nir_dn)
    if clear.sum() >= 1000:
        low = float(min(np.percentile(green_dn[clear], 0.5), np.percentile(nir_dn[clear], 0.5)))
        return (1000.0, f"data: darkest clear pixels {low:.0f} DN -> +1000 shift removed") if low > 950 \
            else (0.0, f"data: darkest clear pixels {low:.0f} DN -> no shift")
    p = items[0]["properties"]
    applied = p.get("earthsearch:boa_offset_applied")
    try:
        base = float(p.get("s2:processing_baseline", "0"))
    except ValueError:
        base = 0.0
    if applied is False and base >= 4:
        return 1000.0, "metadata: baseline >= 4.00 and offset not applied -> +1000 removed"
    return 0.0, "metadata: offset already applied (or pre-04.00) -> no shift"


def optical_water(items: list[dict], grid, scl: np.ndarray, ndwi_thr: float = 0.0):
    """uint8 mask (1 water, 0 dry, 255 cloud/no data), NDWI array, offset note."""
    g = mosaic(items, "green", grid, Resampling.average)
    n = mosaic(items, "nir", grid, Resampling.average)
    off, note = detect_offset(g, n, scl, items)
    g, n = (g - off) / 1e4, (n - off) / 1e4
    with np.errstate(invalid="ignore", divide="ignore"):
        ndwi = (g - n) / (g + n)
    clear = np.isin(scl, CLEAR_SCL) & np.isfinite(ndwi)
    m = np.full(scl.shape, 255, np.uint8)
    m[clear] = (ndwi[clear] > ndwi_thr).astype(np.uint8)
    return m, ndwi, note


# --------------------------------------------------------------------- comparison ----

def compare(radar: np.ndarray, optical: np.ndarray, px_ha: float) -> dict:
    both = (radar != 255) & (optical != 255)
    r, o = (radar == 1) & both, (optical == 1) & both
    tp, fp, fn = int((r & o).sum()), int((r & ~o).sum()), int((~r & o).sum())
    return {"common_clear_frac": round(float(both.mean()), 3),
            "radar_ha": round(r.sum() * px_ha, 1), "optical_ha": round(o.sum() * px_ha, 1),
            "iou": round(tp / max(tp + fp + fn, 1), 3),
            "precision": round(tp / max(tp + fp, 1), 3),    # share of radar water that optical also sees
            "recall": round(tp / max(tp + fn, 1), 3)}       # share of optical water that radar also sees


def _radar_dates(out: Path) -> list[str]:
    return sorted(m.stem.split("_")[1] for m in (out / "masks").glob("water_*.tif"))


def _read_mask(p: Path) -> np.ndarray:
    with rasterio.open(p) as src:
        return src.read(1)


def run_validation(out_dir: str | Path, days: int = 7, max_cloud: float = 80.0, min_clear: float = 0.3,
                   ndwi_thr: float = 0.0, lake_min_clear: float = 0.8, url: str = STAC_URL,
                   client=None, pictures: int = 8, landcover: str | Path | None = None,
                   disagree: float = 0.4) -> dict:
    out = Path(out_dir)
    vdir = out / "validation"
    vdir.mkdir(exist_ok=True)
    grid = grid_from_outputs(out)
    crs, tr, w, h = grid
    px_ha = abs(tr.a * tr.e) / 1e4
    rdates = _radar_dates(out)
    to_d = lambda s: dt.date(int(s[:4]), int(s[4:6]), int(s[6:8]))
    start = (to_d(rdates[0]) - dt.timedelta(days=days)).isoformat() + "T00:00:00Z"
    end = (to_d(rdates[-1]) + dt.timedelta(days=days)).isoformat() + "T23:59:59Z"
    items = search_s2(grid_bbox_wgs84(grid), start, end, max_cloud, url=url, client=client)
    days_items = by_day(items)
    log.info("Sentinel-2: %d items on %d days", len(items), len(days_items))

    # Clear fraction per S2 day (SCL only; small reads), only days near a radar date.
    near = {d for d in days_items
            if any(abs((dt.date.fromisoformat(d) - to_d(r)).days) <= days for r in rdates)}
    scl_cache, clear = {}, {}
    for d in sorted(near):
        scl_cache[d] = day_scl(days_items[d], grid)
        clear[d] = float(np.isin(scl_cache[d], CLEAR_SCL).mean())
        log.info("  %s clear %.0f%%", d, 100 * clear[d])

    rows, opt_cache, lake_rows, bad_days = [], {}, [], set()
    lc = None
    if landcover:
        from .landcover import load_landcover
        lc = load_landcover(landcover, grid)
    lakes_fc = None
    lp = out / "lakes.geojson"
    if lp.exists():
        lakes_fc = json.loads(lp.read_text())
        from .lakes import rasterize
        lake_lab, lake_props = rasterize(lakes_fc, tr, crs, (h, w))
    for r in rdates:
        cands = [(clear[d] - 0.02 * abs((dt.date.fromisoformat(d) - to_d(r)).days), d)
                 for d in near if abs((dt.date.fromisoformat(d) - to_d(r)).days) <= days and clear[d] >= min_clear]
        rd = f"{r[:4]}-{r[4:6]}-{r[6:]}"
        if not cands:
            rows.append({"radar_date": rd, "s2_date": None, "gap_days": None,
                         "note": f"no Sentinel-2 day within {days} days with >= {min_clear:.0%} clear"})
            continue
        _, d = max(cands)
        if d not in opt_cache:
            opt_cache[d] = optical_water(days_items[d], grid, scl_cache[d], ndwi_thr)
            m, _, note = opt_cache[d]
            with rasterio.open(vdir / f"optical_water_{d.replace('-', '')}.tif", "w", driver="GTiff",
                               height=h, width=w, count=1, dtype="uint8", crs=crs, transform=tr,
                               nodata=255, compress="deflate") as dst:
                dst.write(m, 1)
        m, ndwi, note = opt_cache[d]
        radar = _read_mask(out / "masks" / f"water_{r}.tif")
        st = compare(radar, m, px_ha)
        scl_w = (scl_cache[d] == SCL_WATER)
        # Second optical reference: Sentinel-2's own water class. If NDWI and SCL disagree a lot,
        # the optical reference itself is unreliable on that day (turbid water, haze).
        scl_mask = np.where(np.isin(scl_cache[d], CLEAR_SCL), scl_w.astype(np.uint8), 255).astype(np.uint8)
        st_scl = compare(radar, scl_mask, px_ha)
        both = (radar != 255) & (m != 255)
        ndwi_ha, scl_ha = float(((m == 1) & both).sum() * px_ha), float((scl_w & both).sum() * px_ha)
        ref_ok = abs(ndwi_ha - scl_ha) <= disagree * max(ndwi_ha, scl_ha, 1.0)
        if not ref_ok:
            bad_days.add(d)
        row = {"radar_date": rd, "s2_date": d, "gap_days": (dt.date.fromisoformat(d) - to_d(r)).days,
               "s2_clear_frac": round(clear[d], 3), **st,
               "optical_scl_water_ha": round(scl_ha, 1), "iou_scl": st_scl["iou"],
               "reference": "ok" if ref_ok else "ndwi_scl_disagree", "offset": note}
        if lc is not None:
            # Where the two maps disagree, by land cover (ha).
            from .landcover import CLASSES
            fp = (radar == 1) & (m == 0) & both
            fn = (radar == 0) & (m == 1) & both
            for code, name in CLASSES.items():
                if name in ("snow", "mangrove", "moss"):
                    continue
                row[f"radar_only_{name}_ha"] = round(float((fp & (lc == code)).sum() * px_ha), 1)
                row[f"optical_only_{name}_ha"] = round(float((fn & (lc == code)).sum() * px_ha), 1)
        rows.append(row)
        if lakes_fc is not None:
            both = (radar != 255) & (m != 255)
            n_lab = int(lake_lab.max())
            idx = lake_lab.ravel()
            tot = np.bincount(idx, minlength=n_lab + 1)
            clr = np.bincount(idx, weights=both.ravel(), minlength=n_lab + 1)
            rw = np.bincount(idx, weights=((radar == 1) & both).ravel(), minlength=n_lab + 1)
            ow = np.bincount(idx, weights=((m == 1) & both).ravel(), minlength=n_lab + 1)
            sw = np.bincount(idx, weights=(scl_w & both).ravel(), minlength=n_lab + 1)
            for t in range(1, n_lab + 1):
                if not tot[t]:
                    continue
                p = lake_props[t - 1]
                cf = clr[t] / tot[t]
                lake_rows.append({"lake_id": p.get("id"), "name": p.get("name"), "radar_date": rd, "s2_date": d,
                                  "reference": rows[-1]["reference"],
                                  "gap_days": rows[-1]["gap_days"], "outline_ha": round(tot[t] * px_ha, 2),
                                  "clear_frac": round(float(cf), 3), "usable": bool(cf >= lake_min_clear),
                                  "radar_ha": round(float(rw[t] * px_ha), 2),
                                  "optical_ha": round(float(ow[t] * px_ha), 2),
                                  "optical_scl_ha": round(float(sw[t] * px_ha), 2)})
    df = pd.DataFrame(rows)
    df.to_csv(vdir / "validation.csv", index=False)
    ldf = pd.DataFrame(lake_rows)
    if not ldf.empty:
        ldf["diff_ha"] = (ldf.radar_ha - ldf.optical_ha).round(2)
        ldf.to_csv(vdir / "lakes_validation.csv", index=False)
    summary = _summarize(df, ldf)
    (vdir / "VALIDATION.md").write_text(_report(df, ldf, summary, days, ndwi_thr, min_clear, lake_min_clear))
    if pictures and not ldf.empty:
        _pictures(out, vdir, ldf, opt_cache, lakes_fc, lake_lab, grid, pictures)
    (vdir / "summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def _summarize(df: pd.DataFrame, ldf: pd.DataFrame) -> dict:
    ok = df.dropna(subset=["s2_date"]) if "s2_date" in df else df
    s = {"radar_dates": int(len(df)), "matched_dates": int(len(ok))}
    if len(ok) and "reference" in ok:
        bad = ok[ok.reference != "ok"]
        s["unreliable_optical_dates"] = bad.radar_date.tolist()
        ok = ok[ok.reference == "ok"]
        if not ldf.empty and "reference" in ldf:
            ldf = ldf[ldf.reference == "ok"]
    if len(ok):
        s.update({"median_iou": round(float(ok.iou.median()), 3),
                  "median_precision": round(float(ok.precision.median()), 3),
                  "median_recall": round(float(ok.recall.median()), 3)})
    if not ldf.empty:
        u = ldf[ldf.usable & (ldf.optical_ha + ldf.radar_ha > 0)]
        if len(u):
            s.update({"lake_dates_used": int(len(u)),
                      "lake_mae_ha": round(float(u.diff_ha.abs().mean()), 2),
                      "lake_bias_ha": round(float(u.diff_ha.mean()), 2),
                      "lake_median_ratio": round(float((u.radar_ha / u.optical_ha.replace(0, np.nan)).median()), 3),
                      "lake_r2": round(float(np.corrcoef(u.radar_ha, u.optical_ha)[0, 1] ** 2), 3) if len(u) > 2 else None})
    return s


def _report(df, ldf, s, days, thr, min_clear, lake_min_clear) -> str:
    L = ["# Radar vs Sentinel-2 water", "",
         f"Optical water = NDWI > {thr} on clear pixels (SCL 2/4/5/6). Sentinel-2 day chosen within "
         f"±{days} days of each radar date (≥ {min_clear:.0%} of the area clear). Precision = share of radar water "
         "that optical also sees; recall = share of optical water that radar also sees.", "",
         "## Per radar date (whole area, pixels clear in both)", "",
         "| Radar date | S2 date | Gap (d) | Clear | Radar ha | Optical ha | IoU | Precision | Recall |",
         "|---|---|---|---|---|---|---|---|---|"]
    for _, r in df.iterrows():
        if pd.isna(r.get("s2_date")):
            L.append(f"| {r.radar_date} | – | – | – | – | – | – | – | – |")
            continue
        L.append(f"| {r.radar_date} | {r.s2_date} | {int(r.gap_days):+d} | {r.s2_clear_frac:.0%} | {r.radar_ha} | "
                 f"{r.optical_ha} | {r.iou} | {r.precision} | {r.recall} |")
    L += ["", "Dates where NDWI and Sentinel-2's own water class (SCL) disagree by more than 40% are marked "
          "unreliable and left out of the summary (turbid inflow water, haze):", ""]
    if "reference" in df:
        for _, r in df.dropna(subset=["s2_date"]).iterrows():
            L.append(f"- {r.radar_date}: NDWI water {r.optical_ha} ha, SCL water {r.optical_scl_water_ha} ha, "
                     f"IoU vs SCL {r.iou_scl} → {'reliable' if r.reference == 'ok' else '**unreliable**'}")
    L += ["", f"Summary (reliable dates only): {json.dumps(s)}", ""]
    lccols = [c for c in df.columns if c.startswith("radar_only_")]
    if lccols:
        names = [c[len("radar_only_"):-3] for c in lccols]
        L += ["## Where the maps disagree, by land cover (ha, ESA WorldCover)", "",
              "| Radar date | " + " | ".join(f"radar-only {n}" for n in names) + " |",
              "|---|" + "---|" * len(names)]
        for _, r in df.dropna(subset=["s2_date"]).iterrows():
            L.append(f"| {r.radar_date} | " + " | ".join(str(r[c]) for c in lccols) + " |")
        L += ["", "| Radar date | " + " | ".join(f"optical-only {n}" for n in names) + " |",
              "|---|" + "---|" * len(names)]
        for _, r in df.dropna(subset=["s2_date"]).iterrows():
            L.append(f"| {r.radar_date} | " + " | ".join(str(r[f'optical_only_{n}_ha']) for n in names) + " |")
        L.append("")
    if not ldf.empty:
        u = ldf[ldf.usable]
        L += [f"## Per lake (outline ≥ {lake_min_clear:.0%} clear in both)", "",
              "| Lake | Radar date | S2 date | Outline ha | Radar ha | Optical ha | SCL water ha | Diff ha |",
              "|---|---|---|---|---|---|---|---|"]
        named = u[~u.name.astype(str).str.startswith("unnamed")]
        for _, r in pd.concat([named, u.nlargest(10, "outline_ha")]).drop_duplicates().iterrows():
            L.append(f"| {r['name']} | {r.radar_date} | {r.s2_date} | {r.outline_ha} | {r.radar_ha} | "
                     f"{r.optical_ha} | {r.optical_scl_ha} | {r.diff_ha:+} |")
        L += ["", "Full table: lakes_validation.csv. Pictures: validation/pictures/.", ""]
    L += ["## Reading this honestly", "",
          "- Both sensors see open water only. Weed-covered or rice-covered water is missed by both.",
          "- A date gap during a flood or refill causes real disagreement that is not an error of either map.",
          "- Paddy fields flooded for transplanting are water to both sensors; they are not floods.",
          "- Optical NDWI misses very turbid or algae-green water (it can read below 0).", ""]
    return "\n".join(L)


def _pictures(out, vdir, ldf, opt_cache, lakes_fc, lake_lab, grid, n):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pdir = vdir / "pictures"
    pdir.mkdir(exist_ok=True)
    u = ldf[ldf.usable].copy()
    if u.empty:
        return
    named = u[~u.name.astype(str).str.startswith("unnamed")]
    pick = pd.concat([named, u.assign(a=u.diff_ha.abs()).nlargest(n, "a")]).drop_duplicates("lake_id").head(n)
    for _, r in pick.iterrows():
        g = u[u.lake_id == r.lake_id]
        best = g.loc[g.clear_frac.idxmax()]
        t = next(i for i, f in enumerate(lakes_fc["features"], 1) if f["properties"].get("id") == r.lake_id)
        ys, xs = np.nonzero(lake_lab == t)
        if ys.size == 0:
            continue
        pad = 15
        y0, y1 = max(ys.min() - pad, 0), ys.max() + pad
        x0, x1 = max(xs.min() - pad, 0), xs.max() + pad
        _, ndwi, _ = opt_cache[best.s2_date]
        radar = _read_mask(out / "masks" / f"water_{best.radar_date.replace('-', '')}.tif")
        fig, ax = plt.subplots(1, 2, figsize=(9, 4.4), dpi=110)
        ax[0].imshow(np.clip(ndwi[y0:y1, x0:x1], -0.5, 0.5), cmap="RdBu", vmin=-0.5, vmax=0.5)
        ax[0].set_title(f"Sentinel-2 NDWI {best.s2_date} (blue = water)", fontsize=9)
        ax[1].imshow((radar[y0:y1, x0:x1] == 1), cmap="Blues", vmin=0, vmax=1.4)
        ax[1].set_title(f"Radar water {best.radar_date}", fontsize=9)
        for a in ax:
            a.contour(lake_lab[y0:y1, x0:x1] == t, levels=[0.5], colors="orange", linewidths=0.8)
            a.set_xticks([]); a.set_yticks([])
        fig.suptitle(f"{best['name']}: radar {best.radar_ha} ha vs optical {best.optical_ha} ha "
                     f"(outline {best.outline_ha} ha, orange)", fontsize=10)
        fig.tight_layout()
        safe = "".join(c if c.isalnum() else "_" for c in str(best["name"]))[:40]
        fig.savefig(pdir / f"{r.lake_id}_{safe}.png")
        plt.close(fig)
