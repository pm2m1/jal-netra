"""Independent accuracy check by a human interpreter (stands in for a field visit).

1. `jalnetra sample` draws random points from one radar date's water map, stratified by what the
   radar said: water / dry within `near_m` of water / dry far away. Dry ground next to water is
   where most errors are, so it gets many points; far dry ground gets a few.
2. It writes a blind labelling page (HTML): points in random order, each with a Sentinel-2
   true-colour chip from the nearest clear day (crosshair = the 18 m radar pixel), a Google Maps
   pin link and a Copernicus Browser link for that date. The radar answer is NOT shown.
   You mark each point water / weeds / dry / unsure and press "Save CSV".
3. `jalnetra accuracy` turns your labels into overall accuracy, user's and producer's accuracy for
   water, and an area estimate of water with a 95 % confidence interval, using the stratified
   estimators recommended for land-cover maps (Olofsson et al. 2014, Remote Sensing of
   Environment 148:42-57). Confidence intervals for producer's accuracy and area come from a
   stratified bootstrap.

What this is and is not: it is an independent check of the algorithm by a person looking at dated
imagery. It is not ground truth from a field survey: 10 m Sentinel-2 cannot show water under
dense weeds, and the image can be a few days off the radar date.
"""
from __future__ import annotations

import base64
import html
import io
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy import ndimage as ndi

log = logging.getLogger("jalnetra")

STRATA = ("water", "dry_near", "dry_far")
LABELS = ("water", "weeds", "dry", "unsure")


# ------------------------------------------------------------------------- sample ----

def strata_map(mask: np.ndarray, px_m: float, near_m: float = 300.0) -> np.ndarray:
    """0 = no data, 1 water, 2 dry within near_m of water, 3 other dry."""
    valid = mask != 255
    water = mask == 1
    dist = ndi.distance_transform_edt(~water) * px_m if water.any() else np.full(mask.shape, np.inf)
    s = np.zeros(mask.shape, np.uint8)
    s[valid & water] = 1
    s[valid & ~water & (dist <= near_m)] = 2
    s[valid & ~water & (dist > near_m)] = 3
    return s


def draw(strata: np.ndarray, n: dict, seed: int = 1) -> list[tuple[int, int, str]]:
    rng = np.random.default_rng(seed)
    pts = []
    for k, name in enumerate(STRATA, 1):
        idx = np.flatnonzero(strata == k)
        take = min(n.get(name, 0), idx.size)
        for i in rng.choice(idx, size=take, replace=False):
            r, c = np.unravel_index(i, strata.shape)
            pts.append((int(r), int(c), name))
    return pts


def _s2_date_for(out: Path, radar_date: str) -> str | None:
    v = out / "validation" / "validation.csv"
    if not v.exists():
        return None
    df = pd.read_csv(v)
    d = f"{radar_date[:4]}-{radar_date[4:6]}-{radar_date[6:]}"
    row = df[(df.radar_date.astype(str) == d) | (df.radar_date.astype(str) == radar_date)]
    if row.empty or pd.isna(row.s2_date.iloc[0]):
        return None
    return str(row.s2_date.iloc[0])[:10]


def _links(lat, lon, s2_date):
    g = f"https://www.google.com/maps/search/?api=1&query={lat:.6f},{lon:.6f}"
    c = None
    if s2_date:
        c = ("https://browser.dataspace.copernicus.eu/?zoom=17&lat={:.6f}&lng={:.6f}&themeId=DEFAULT-THEME"
             "&datasetId=S2_L2A_CDAS&fromTime={}T00:00:00.000Z&toTime={}T23:59:59.999Z&layerId=1_TRUE_COLOR"
             ).format(lat, lon, s2_date, s2_date)
    return g, c


def read_truecolour(grid, s2_date: str, url: str | None = None, client=None, res: float = 10.0):
    """Sentinel-2 L2A true colour ('visual' TCI asset, 8-bit) for one day, on a 10 m grid over the
    radar grid. Returns (rgb uint8 HxWx3, transform)."""
    from rasterio.enums import Resampling
    from rasterio.transform import Affine
    from rasterio.vrt import WarpedVRT

    from .landcover import GDAL_HTTP, grid_bbox_wgs84
    from .optical import STAC_URL, search_s2
    crs, tr, w, h = grid
    tr10 = Affine(res, 0, tr.c, 0, -res, tr.f)
    w10, h10 = int(np.ceil(w * abs(tr.a) / res)), int(np.ceil(h * abs(tr.e) / res))
    items = search_s2(grid_bbox_wgs84(grid), f"{s2_date}T00:00:00Z", f"{s2_date}T23:59:59Z", 100.0,
                      url=url or STAC_URL, client=client)
    out = np.zeros((h10, w10, 3), np.uint8)
    for it in items:
        href = it["assets"]["visual"]["href"]
        env = GDAL_HTTP if href.startswith("http") else {}
        with rasterio.Env(**env), rasterio.open(href) as src, \
                WarpedVRT(src, crs=crs, transform=tr10, width=w10, height=h10, resampling=Resampling.bilinear,
                          src_nodata=0, nodata=0) as vrt:
            a = np.moveaxis(vrt.read([1, 2, 3]), 0, -1)
        empty = out.sum(axis=2) == 0
        out[empty] = a[empty]
    return out, tr10


def chip_png(rgb: np.ndarray, tr10, x: float, y: float, half: int = 32, scale: int = 3,
             box_m: float = 18.0) -> str:
    """Base64 PNG chip centred on (x, y) with a gapped crosshair and the radar-pixel box."""
    from PIL import Image, ImageDraw
    c, r = ~tr10 @ (x, y)
    c, r = int(round(c)), int(round(r))
    H, W = rgb.shape[:2]
    pad = np.zeros((2 * half, 2 * half, 3), np.uint8)
    r0, c0 = r - half, c - half
    rs, cs = max(r0, 0), max(c0, 0)
    re_, ce = min(r0 + 2 * half, H), min(c0 + 2 * half, W)
    if re_ > rs and ce > cs:
        pad[rs - r0:re_ - r0, cs - c0:ce - c0] = rgb[rs:re_, cs:ce]
    if pad.max() > 0:                                  # simple stretch for dull scenes
        lo, hi = np.percentile(pad[pad.sum(axis=2) > 0], [2, 98])
        pad = np.clip((pad.astype(float) - lo) * 255 / max(hi - lo, 1), 0, 255).astype(np.uint8)
    im = Image.fromarray(pad).resize((2 * half * scale, 2 * half * scale), Image.NEAREST)
    d = ImageDraw.Draw(im)
    m = half * scale
    bx = box_m / abs(tr10.a) * scale / 2
    d.rectangle([m - bx, m - bx, m + bx, m + bx], outline=(255, 0, 255), width=1)
    for a, b in ((m - 30, m - bx - 4), (m + bx + 4, m + 30)):
        d.line([(a, m), (b, m)], fill=(255, 255, 0), width=1)
        d.line([(m, a), (m, b)], fill=(255, 255, 0), width=1)
    buf = io.BytesIO()
    im.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode()


def make_sample(out_dir: str | Path, date: str, n_water: int = 40, n_near: int = 40, n_far: int = 20,
                near_m: float = 300.0, seed: int = 1, s2_date: str | None = None, chips: bool = True,
                rgb_reader=None) -> dict:
    out = Path(out_dir)
    date = date.replace("-", "")
    mpath = out / "masks" / f"water_{date}.tif"
    with rasterio.open(mpath) as src:
        mask, tr, crs = src.read(1), src.transform, src.crs
    h, w = mask.shape
    px_m = abs(tr.a)
    st = strata_map(mask, px_m, near_m)
    counts = {name: int((st == k).sum()) for k, name in enumerate(STRATA, 1)}
    pts = draw(st, {"water": n_water, "dry_near": n_near, "dry_far": n_far}, seed)
    s2_date = s2_date or _s2_date_for(out, date)
    to_wgs = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform
    rgb = tr10 = None
    if chips and s2_date:
        try:
            rgb, tr10 = (rgb_reader or read_truecolour)((crs, tr, w, h), s2_date)
        except Exception as e:                       # network etc.: fall back to links only
            log.warning("No Sentinel-2 chips (%s); the sheet will have links only.", e)
    rng = np.random.default_rng(seed + 1)
    order = rng.permutation(len(pts))
    rows, chip_b64 = [], {}
    for k, i in enumerate(order, 1):
        r, c, stratum = pts[i]
        x, y = tr @ (c + 0.5, r + 0.5)
        lon, lat = to_wgs(x, y)
        pid = f"P{k:03d}"
        g, cb = _links(lat, lon, s2_date)
        rows.append({"id": pid, "stratum": stratum, "radar": int(mask[r, c]), "row": r, "col": c,
                     "lat": round(lat, 6), "lon": round(lon, 6), "s2_date": s2_date or "",
                     "google_maps": g, "copernicus": cb or ""})
        if rgb is not None:
            chip_b64[pid] = chip_png(rgb, tr10, x, y)
    vdir = out / "validation"
    vdir.mkdir(exist_ok=True)
    df = pd.DataFrame(rows)
    key = vdir / f"reference_{date}_key.csv"       # holds the radar answers: do not look while labelling
    df.to_csv(key, index=False)
    meta = {"date": date, "s2_date": s2_date, "near_m": near_m, "px_ha": abs(tr.a * tr.e) / 1e4,
            "stratum_pixels": counts, "n": df.stratum.value_counts().to_dict(), "seed": seed}
    (vdir / f"reference_{date}_strata.json").write_text(json.dumps(meta, indent=2))
    page = vdir / f"reference_{date}.html"
    page.write_text(_html(date, s2_date, df, chip_b64))
    return {"points": len(df), "key": str(key), "page": str(page), "s2_date": s2_date,
            "chips": bool(chip_b64), **meta}


def _html(date, s2_date, df, chips) -> str:
    rows = []
    for r in df.itertuples():
        img = (f'<img src="data:image/png;base64,{chips[r.id]}" width="192" height="192" alt="">'
               if r.id in chips else '<div class="noimg">no chip: use the links</div>')
        links = f'<a href="{html.escape(r.google_maps)}" target="_blank">Google Maps pin (undated)</a>'
        if r.copernicus:
            links += f'<br><a href="{html.escape(r.copernicus)}" target="_blank">Copernicus Browser {s2_date}</a>' \
                     f'<br><small>point = centre of the screen</small>'
        radios = " ".join(f'<label><input type="radio" name="{r.id}" value="{v}"> {v}</label>' for v in LABELS)
        rows.append(f'<tr><td><b>{r.id}</b><br><small>{r.lat:.5f}, {r.lon:.5f}</small></td><td>{img}</td>'
                    f'<td>{links}</td><td class="rad">{radios}<br><input class="note" data-id="{r.id}" '
                    f'placeholder="note (optional)"></td></tr>')
    ids = json.dumps(df.id.tolist())
    return f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>Jalnetra reference labels {date}</title>
<style>body{{font-family:system-ui,sans-serif;margin:16px;max-width:1100px}}td{{border-bottom:1px solid #ddd;
padding:8px;vertical-align:top}}.rad label{{display:inline-block;margin:4px 10px 4px 0}}.noimg{{width:192px;
height:60px;color:#888}}.note{{width:260px;margin-top:6px}}#bar{{position:sticky;top:0;background:#fff;
padding:8px 0;border-bottom:2px solid #333}}button{{font-size:15px;padding:6px 14px}}</style></head><body>
<div id="bar"><b>Radar date {date[:4]}-{date[4:6]}-{date[6:]}</b>, Sentinel-2 image {s2_date or 'n/a'} &nbsp;
<span id="done">0</span>/{len(df)} labelled &nbsp; <button onclick="save()">Save CSV</button></div>
<p>Label the <b>magenta box</b> (one 18 m radar pixel) at the crosshair, in the Sentinel-2 chip:
<b>water</b> = open water fills most of the box; <b>weeds</b> = water with plants on it, marsh, a lake bed
that is green but wet; <b>dry</b> = land, crops, buildings, roads; <b>unsure</b> = cloud, shadow, mixed, or
cannot tell. Judge by the dated chip; Google imagery is undated and only for context. The radar answer is
hidden on purpose. Progress is kept in this browser; press Save CSV at the end and keep the file.</p>
<table>{''.join(rows)}</table>
<script>
const IDS={ids}, KEY="jalnetra_ref_{date}";
function state(){{const s={{}};IDS.forEach(i=>{{const c=document.querySelector('input[name="'+i+'"]:checked');
const n=document.querySelector('.note[data-id="'+i+'"]').value;s[i]={{label:c?c.value:"",note:n}};}});return s;}}
function upd(){{const s=state();document.getElementById("done").textContent=Object.values(s).filter(v=>v.label).length;
try{{localStorage.setItem(KEY,JSON.stringify(s));}}catch(e){{}}}}
function load(){{let s=null;try{{s=JSON.parse(localStorage.getItem(KEY)||"null");}}catch(e){{}}if(!s)return;
for(const i in s){{if(s[i].label){{const r=document.querySelector('input[name="'+i+'"][value="'+s[i].label+'"]');if(r)r.checked=true;}}
const n=document.querySelector('.note[data-id="'+i+'"]');if(n)n.value=s[i].note||"";}}upd();}}
function save(){{const s=state();const n=Object.values(s).filter(v=>v.label).length;
if(n<IDS.length&&!confirm(n+" of "+IDS.length+" points labelled. Save anyway?"))return;let csv="id,label,note\\n";IDS.forEach(i=>{{csv+=i+","+s[i].label+","+
'"'+(s[i].note||"").replace(/"/g,'""')+'"\\n';}});const a=document.createElement("a");
a.href=URL.createObjectURL(new Blob([csv],{{type:"text/csv"}}));a.download="labels_{date}.csv";a.click();}}
document.addEventListener("change",upd);document.addEventListener("input",upd);load();
</script></body></html>"""


# ----------------------------------------------------------------------- accuracy ----

def _estimates(df: pd.DataFrame, W: dict, ref_col: str) -> dict:
    """Stratified estimates; strata coincide with map classes (water stratum = map water)."""
    oa = p_ref = 0.0
    var_oa = var_p = 0.0
    for s in STRATA:
        g = df[df.stratum == s]
        n = len(g)
        if n == 0:
            continue
        correct = (g.radar == g[ref_col]).mean()
        pr = g[ref_col].mean()
        oa += W[s] * correct
        p_ref += W[s] * pr
        if n > 1:
            var_oa += W[s] ** 2 * correct * (1 - correct) / (n - 1)
            var_p += W[s] ** 2 * pr * (1 - pr) / (n - 1)
    gw = df[df.stratum == "water"]
    ua = float(gw[ref_col].mean()) if len(gw) else float("nan")
    var_ua = ua * (1 - ua) / (len(gw) - 1) if len(gw) > 1 else float("nan")
    pa = W["water"] * ua / p_ref if p_ref > 0 else float("nan")
    return {"overall_accuracy": oa, "oa_se": var_oa ** 0.5, "users_accuracy_water": ua, "ua_se": var_ua ** 0.5,
            "producers_accuracy_water": pa, "ref_water_share": p_ref, "ref_share_se": var_p ** 0.5}


def cloud_flags(out: Path, key: pd.DataFrame, s2_date: str | None) -> pd.Series | None:
    """True where the Sentinel-2 day's scene classification says cloud, shadow or no data (255 in
    validation/optical_water_<day>.tif, written by `jalnetra optical`). An objective, pre-existing
    mask, independent of both the labels and the radar."""
    if not s2_date:
        return None
    p = out / "validation" / f"optical_water_{s2_date.replace('-', '')}.tif"
    if not p.exists():
        return None
    with rasterio.open(p) as src:
        a = src.read(1)
    r = key["row"].clip(0, a.shape[0] - 1).to_numpy()
    c = key["col"].clip(0, a.shape[1] - 1).to_numpy()
    return pd.Series(a[r, c] == 255, index=key.index)


def accuracy(out_dir: str | Path, date: str, labels: str | Path, boot: int = 2000, seed: int = 0,
             exclude_cloud: bool = True) -> dict:
    out = Path(out_dir)
    date = date.replace("-", "")
    vdir = out / "validation"
    key = pd.read_csv(vdir / f"reference_{date}_key.csv")
    meta = json.loads((vdir / f"reference_{date}_strata.json").read_text())
    lab = pd.read_csv(labels, dtype={"label": str, "note": str}).fillna({"label": ""})
    df = key.merge(lab[["id", "label"]], on="id", how="left")
    df["label"] = df["label"].fillna("").str.strip().str.lower()
    bad = sorted(set(df.label) - set(LABELS) - {""})
    if bad:
        raise ValueError(f"Unknown labels {bad}; use {LABELS}")
    n_all = len(df)
    unl = int((df.label == "").sum())
    uns = int((df.label == "unsure").sum())
    cf = cloud_flags(out, df, meta.get("s2_date")) if exclude_cloud else None
    df["s2_cloud"] = cf if cf is not None else False
    df.drop(columns=[c for c in ("google_maps", "copernicus") if c in df]).to_csv(
        vdir / f"reference_{date}_points.csv", index=False)
    n_cloud = int((df.s2_cloud & df.label.isin(["water", "weeds", "dry"])).sum())
    df = df[df.label.isin(["water", "weeds", "dry"]) & ~df.s2_cloud].copy()
    if df.empty:
        raise ValueError(f"{labels}: none of the {n_all} points has a water/weeds/dry label "
                         f"({unl} empty, {uns} unsure). Label the points in the page first, then Save CSV.")
    short = [s for s in STRATA if (df.stratum == s).sum() < 2]
    if short:
        raise ValueError(f"Too few labelled points in stratum {short} (need >= 2 each); label more points.")
    df["ref_open"] = (df.label == "water").astype(int)
    df["ref_wet"] = df.label.isin(["water", "weeds"]).astype(int)
    N = meta["stratum_pixels"]
    tot = sum(N.values())
    W = {s: N[s] / tot for s in STRATA}
    px_ha = meta["px_ha"]
    total_ha = tot * px_ha
    res = {"date": date, "s2_date": meta.get("s2_date"), "points": n_all, "labelled": len(df),
           "unsure": uns, "unlabelled": unl,
           "cloud_excluded": n_cloud if cf is not None else None, "mapped_water_ha": round(N["water"] * px_ha, 1),
           "by_stratum": {s: df[df.stratum == s].label.value_counts().to_dict() for s in STRATA}}
    rng = np.random.default_rng(seed)
    for col, name in (("ref_open", "open_water"), ("ref_wet", "water_or_weeds")):
        e = _estimates(df, W, col)
        bs_pa, bs_area = [], []
        groups = {s: df[df.stratum == s] for s in STRATA}
        for _ in range(boot):
            sample = pd.concat([g.sample(len(g), replace=True, random_state=int(rng.integers(1 << 31)))
                                for g in groups.values() if len(g)])
            b = _estimates(sample, W, col)
            bs_pa.append(b["producers_accuracy_water"])
            bs_area.append(b["ref_water_share"] * total_ha)
        ci = lambda v: [round(float(np.nanpercentile(v, 2.5)), 3), round(float(np.nanpercentile(v, 97.5)), 3)]
        res[name] = {
            "overall_accuracy": round(float(e["overall_accuracy"]), 3),
            "overall_accuracy_ci95": [round(float(max(e["overall_accuracy"] - 1.96 * e["oa_se"], 0)), 3),
                                      round(float(min(e["overall_accuracy"] + 1.96 * e["oa_se"], 1)), 3)],
            "users_accuracy_water": round(float(e["users_accuracy_water"]), 3),
            "users_accuracy_ci95": [round(float(max(e["users_accuracy_water"] - 1.96 * e["ua_se"], 0)), 3),
                                    round(float(min(e["users_accuracy_water"] + 1.96 * e["ua_se"], 1)), 3)],
            "producers_accuracy_water": round(float(e["producers_accuracy_water"]), 3),
            "producers_accuracy_ci95": ci(bs_pa),
            "estimated_water_ha": round(float(e["ref_water_share"] * total_ha), 1),
            "estimated_water_ha_ci95": [round(x, 1) for x in ci(bs_area)]}
    (vdir / f"reference_{date}_accuracy.json").write_text(json.dumps(res, indent=2))
    _acc_report(vdir / f"REFERENCE_{date}.md", res)
    return res


def _acc_report(path: Path, r: dict) -> None:
    L = [f"# Independent reference check, radar date {r['date']}", "",
         f"Sentinel-2 image used for labelling: {r['s2_date']}. Points: {r['points']}, used {r['labelled']}, "
         f"unsure {r['unsure']}, not labelled {r['unlabelled']}, dropped as cloud/shadow by the Sentinel-2 scene "
         f"classification {r.get('cloud_excluded')}. Radar water on this date: {r['mapped_water_ha']} ha.", "",
         "| reference counts as water | overall accuracy | user's accuracy (radar water is water) | "
         "producer's accuracy (water found by radar) | estimated water area (ha) |", "|---|---|---|---|---|"]
    for k, lab in (("open_water", "open water only"), ("water_or_weeds", "open water + weeds")):
        e = r[k]
        L.append(f"| {lab} | {e['overall_accuracy']} {e['overall_accuracy_ci95']} | {e['users_accuracy_water']} "
                 f"{e['users_accuracy_ci95']} | {e['producers_accuracy_water']} {e['producers_accuracy_ci95']} | "
                 f"{e['estimated_water_ha']} {e['estimated_water_ha_ci95']} |")
    L += ["", "Brackets = 95 % confidence intervals. Estimators: stratified (Olofsson et al. 2014); producer's "
          "accuracy and area intervals by stratified bootstrap.", "",
          "Labels per stratum (what the radar said -> what you saw):", ""]
    for s, v in r["by_stratum"].items():
        L.append(f"- radar {s}: {v}")
    L += ["", "This is a human reading of dated 10 m imagery, independent of the algorithm. It is not a field "
          "survey: water under dense weeds can look like land in the image too."]
    path.write_text("\n".join(L) + "\n")
