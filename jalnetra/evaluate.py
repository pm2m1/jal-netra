"""Accuracy metrics and the synthetic benchmark (method ablation)."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

from . import speckle
from .pipeline import load_stack, run
from .water import detect_water


def confusion(pred: np.ndarray, truth: np.ndarray, valid: np.ndarray | None = None) -> dict:
    if valid is None:
        valid = np.ones_like(pred, bool)
    p, t = pred & valid, truth & valid
    tp = int((p & t).sum())
    fp = int((p & ~t).sum())
    fn = int((~p & t).sum())
    iou = tp / max(tp + fp + fn, 1)
    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2 * prec * rec / max(prec + rec, 1e-9)
    return {"iou": iou, "precision": prec, "recall": rec, "f1": f1, "tp": tp, "fp": fp, "fn": fn}


def compare_masks(pred_path: str | Path, ref_path: str | Path) -> dict:
    """Compare a predicted water mask with any reference mask on the same grid
    (e.g. NDWI from a clear-sky Sentinel-2 / LISS-3 scene, or a hand-digitised mask)."""
    with rasterio.open(pred_path) as a, rasterio.open(ref_path) as b:
        if (a.shape, a.transform) != (b.shape, b.transform):
            raise ValueError("Masks must share the grid. Warp the reference first.")
        p, r = a.read(1), b.read(1)
    valid = (p != 255) & (r != 255)
    return confusion(p == 1, r == 1, valid)


def _read(path):
    with rasterio.open(path) as src:
        return src.read(1)


def benchmark(syn_dir: str | Path, out_dir: str | Path, cfg: dict) -> dict:
    syn, out = Path(syn_dir), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads((syn / "truth" / "meta.json").read_text())
    dates = [d.replace("-", "") for d in meta["dates"]]
    truth_w = np.stack([_read(syn / "truth" / f"water_{d}.tif") == 1 for d in dates])
    truth_f = np.stack([_read(syn / "truth" / f"flood_{d}.tif") == 1 for d in dates])
    truth_wind = np.stack([_read(syn / "truth" / f"wind_{d}.tif") == 1 for d in dates])
    beds_t = _read(syn / "truth" / "tank_beds.tif")
    rp = syn / "truth" / "rough_lakes.tif"
    rough_t = _read(rp) if rp.exists() else np.zeros_like(beds_t, dtype=np.uint8)

    def extra(m, i):
        """Recall on rough-lake open water, and share of weed pixels wrongly called water."""
        rw, wd = (rough_t == 1) & valid[i], (rough_t == 2) & valid[i]
        return {"rough_recall": float((m & rw).sum() / rw.sum()) if rw.any() else np.nan,
                "weed_false": float((m & wd).sum() / wd.sum()) if wd.any() else np.nan}

    # 1) Full pipeline.
    pipe_dir = out / "pipeline"
    summary = run(syn / "scenes", pipe_dir, cfg, quicklooks=True)
    pred_w = np.stack([_read(pipe_dir / "masks" / f"water_{d}.tif") == 1 for d in dates])
    pred_f = np.zeros_like(pred_w)
    for i, d in enumerate(dates):
        fp = pipe_dir / "masks" / f"flood_{d}.tif"
        if fp.exists():
            pred_f[i] = _read(fp) == 1

    # 2) Ablation on water detection.
    raw = load_stack(syn / "scenes", cfg)
    co_raw = np.stack([s.co_db for s in raw])
    cr_raw = np.stack([s.cross_db for s in raw])
    valid = np.isfinite(co_raw)
    sp = cfg["speckle"]
    co_lee = np.stack([speckle.lee(x, sp["window"], sp["looks"]) for x in co_raw])
    co_q = np.stack([speckle.lee(x, sp["window"], sp["looks"] * len(raw))
                     for x in speckle.quegan(co_raw, sp["window"])])
    w = cfg["water"]
    kw = dict(min_area_px=w["min_area_px"], co_range=tuple(w["co_range_db"]),
              cross_range=tuple(w["cross_range_db"]), dual_pol=False)
    variants = {
        "A raw + global Otsu": (co_raw, dict(method="otsu", hysteresis_db=0, **kw)),
        "B Lee + global Otsu": (co_lee, dict(method="otsu", hysteresis_db=0, **kw)),
        "C Lee + split-based": (co_lee, dict(method="split", hysteresis_db=0, **kw)),
        "D Quegan+Lee + split": (co_q, dict(method="split", hysteresis_db=0, **kw)),
        "E D + hysteresis": (co_q, dict(method="split", hysteresis_db=w["hysteresis_db"], **kw)),
    }
    rows = []
    for name, (stack, args) in variants.items():
        for i in range(len(dates)):
            m = detect_water(stack[i], **args).mask
            c = confusion(m, truth_w[i], valid[i])
            rows.append({"method": name, "date": meta["dates"][i], **c, **extra(m, i),
                         "wind_recall": confusion(m, truth_wind[i], valid[i])["recall"] if truth_wind[i].any() else np.nan})
    # F: pipeline with single-pol only (adds dark-land rejection to E).
    cfg_sp = copy.deepcopy(cfg)
    cfg_sp["water"]["dual_pol"] = False
    run(syn / "scenes", out / "pipeline_singlepol", cfg_sp, quicklooks=False)
    pred_sp = np.stack([_read(out / "pipeline_singlepol" / "masks" / f"water_{d}.tif") == 1 for d in dates])
    variants_pipe = [("F E + dark-land rejection (single-pol pipeline)", pred_sp),
                     ("G full pipeline (F + dual-pol + tank prior)", pred_w)]
    lake_flags = None
    lake_path = syn / "truth" / "lakes.geojson"
    if lake_path.exists():
        # H: G plus known outlines (rough lakes + every tank bed, as from an OSM download).
        cfg_h = copy.deepcopy(cfg)
        cfg_h.setdefault("lakes", {})["outlines"] = str(lake_path)
        run(syn / "scenes", out / "pipeline_lakes", cfg_h, quicklooks=False)
        pred_h = np.stack([_read(out / "pipeline_lakes" / "masks" / f"water_{d}.tif") == 1 for d in dates])
        variants_pipe.append(("H G + lake outlines (contrast rule)", pred_h))
        lk = json.loads((out / "pipeline_lakes" / "lakes.geojson").read_text())["features"]
        lake_flags = [{k: f["properties"].get(k) for k in ("name", "flag", "peak_cover", "contrast_db", "rest_gap_db")}
                      for f in lk if f["properties"].get("kind") == "rough"]
        tank_flags = [f["properties"].get("flag") for f in lk if f["properties"].get("kind") == "tank"]
    for name, pw in variants_pipe:
        for i in range(len(dates)):
            c = confusion(pw[i], truth_w[i], valid[i])
            rows.append({"method": name, "date": meta["dates"][i], **c, **extra(pw[i], i),
                         "wind_recall": confusion(pw[i], truth_wind[i], valid[i])["recall"] if truth_wind[i].any() else np.nan})
    abl = pd.DataFrame(rows)
    abl.to_csv(out / "ablation_per_date.csv", index=False)
    abl_sum = abl.groupby("method", sort=False)[["iou", "precision", "recall", "f1", "wind_recall",
                                                 "rough_recall", "weed_false"]].mean()

    # 3) Flood.
    fi = meta["dates"].index(meta["flood_date"])
    flood_c = confusion(pred_f[fi], truth_f[fi], valid[fi])
    px_ha = abs(raw[0].transform.a * raw[0].transform.e) / 1e4
    false_flood_ha = float(sum(pred_f[i][valid[i]].sum() for i in range(len(dates)) if i != fi) * px_ha)

    # 4) Tanks: match predicted tanks to truth tanks by majority overlap.
    lab_p = _read(pipe_dir / "tank_labels.tif")
    ts = pd.read_csv(pipe_dir / "timeseries.csv")
    tl = pd.read_csv(syn / "truth" / "tank_levels.csv")
    n_true = int(beds_t.max())
    matches = {}
    max_extent = truth_w.any(axis=0)
    for t in range(1, n_true + 1):
        ever_wet = (beds_t == t) & max_extent
        ov = lab_p[ever_wet]
        ov = ov[ov > 0]
        # Matched if predicted beds cover >= 30 % of the area this tank ever held water.
        if ov.size and ov.size >= 0.3 * ever_wet.sum():
            matches[t] = int(np.bincount(ov).argmax())
    pred_ids = set(np.unique(lab_p[lab_p > 0]).tolist())
    truth_any = beds_t > 0
    spurious = [p for p in pred_ids if (truth_any[lab_p == p]).mean() < 0.2]
    # Area error per tank-date (truth water area in truth bed vs predicted corrected area).
    err_rows = []
    wind_set = {(d, t) for d, t in meta["wind_events"]}
    for t, p in matches.items():
        tt = tl[tl.label == t].set_index("date")
        pp = ts[ts.label == p].set_index("date")
        for d in tt.index:
            if d not in pp.index:
                continue
            true_ha = tt.loc[d, "water_px"] * px_ha
            err_rows.append({"truth_label": t, "pred_label": p, "date": d, "true_ha": true_ha,
                             "raw_ha": pp.loc[d, "water_ha"], "corr_ha": pp.loc[d, "water_ha_corr"],
                             "bed_ha": tt.loc[d, "bed_px"] * px_ha,
                             "wind": (d, t) in wind_set, "flagged": bool(pp.loc[d, "wind_flag"])})
    err = pd.DataFrame(err_rows)
    err["raw_err_fill"] = (err.raw_ha - err.true_ha).abs() / err.bed_ha
    err["corr_err_fill"] = (err.corr_ha - err.true_ha).abs() / err.bed_ha
    err.to_csv(out / "tank_errors.csv", index=False)

    res = {
        "water": {k: {m: round(float(v), 3) for m, v in row.items()} for k, row in abl_sum.iterrows()},
        "flood": {"date": meta["flood_date"], **{k: round(v, 3) if isinstance(v, float) else v for k, v in flood_c.items()},
                  "false_flood_ha_other_dates": round(false_flood_ha, 1)},
        "tanks": {
            "truth_tanks": n_true, "detected": len(matches), "predicted_total": len(pred_ids),
            "predicted_not_in_truth_beds": len(spurious),
            "fill_mae_all_raw": round(float(err.raw_err_fill.mean()), 4),
            "fill_mae_all_corrected": round(float(err.corr_err_fill.mean()), 4),
            "fill_mae_wind_dates_raw": round(float(err[err.wind].raw_err_fill.mean()), 4) if err.wind.any() else None,
            "fill_mae_wind_dates_corrected": round(float(err[err.wind].corr_err_fill.mean()), 4) if err.wind.any() else None,
            "wind_events": int(err.wind.sum()), "wind_events_flagged": int((err.wind & err.flagged).sum()),
            "false_wind_flags": int((~err.wind & err.flagged).sum()),
        },
        "pipeline_summary": summary,
        "rough_lakes": lake_flags,
        "tank_outline_flags": None if lake_flags is None else
        {f: tank_flags.count(f) for f in sorted(set(tank_flags))},
    }
    (out / "benchmark.json").write_text(json.dumps(res, indent=2))
    _plots(out, abl_sum, err, meta)
    _report(out, res, abl_sum)
    return res


def _plots(out: Path, abl_sum: pd.DataFrame, err: pd.DataFrame, meta: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 4), dpi=110)
    names = [n.split(" ", 1)[0] for n in abl_sum.index]
    x = np.arange(len(names))
    ax.bar(x - 0.2, abl_sum["iou"], 0.4, label="water IoU", color="#2b6cb0")
    ax.bar(x + 0.2, abl_sum["wind_recall"], 0.4, label="recall on wind-roughened water", color="#dd6b20")
    ax.set_xticks(x, names)
    ax.set_ylim(0, 1)
    ax.set_ylabel("score (mean over dates)")
    ax.set_title("Synthetic benchmark: method ablation (A..G, see report)")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "ablation.png")
    plt.close(fig)

    wind_tanks = err[err.wind].truth_label.unique().tolist()[:3]
    others = [t for t in err.truth_label.unique() if t not in wind_tanks][:3]
    sel = wind_tanks + others
    if not sel:
        return
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), dpi=100, sharex=True)
    for ax, t in zip(axes.ravel(), sel):
        g = err[err.truth_label == t].sort_values("date")
        d = pd.to_datetime(g.date)
        ax.plot(d, g.true_ha, "k-", lw=2, label="truth")
        ax.plot(d, g.raw_ha, "o--", color="#dd6b20", label="raw")
        ax.plot(d, g.corr_ha, "s-", color="#2b6cb0", ms=4, label="wind-corrected")
        for _, r in g[g.wind].iterrows():
            ax.axvline(pd.to_datetime(r.date), color="red", alpha=0.25, lw=6)
        ax.set_title(f"truth tank {t}" + (" (wind event)" if t in wind_tanks else ""), fontsize=9)
        ax.set_ylabel("water area (ha)", fontsize=8)
        ax.tick_params(labelsize=7)
    axes[0, 0].legend(fontsize=7)
    fig.autofmt_xdate()
    fig.tight_layout()
    fig.savefig(out / "tank_series.png")
    plt.close(fig)


def _report(out: Path, res: dict, abl_sum: pd.DataFrame) -> None:
    lines = ["# Synthetic benchmark", "",
             "Scenes are simulated (see `jalnetra/synthetic.py`). These numbers check the code and",
             "compare methods under the simulator's assumptions. They are **not** real-world accuracy.", "",
             "## Water detection (mean over all dates)", "",
             "| Method | IoU | Precision | Recall | F1 | Recall, wind-roughened water | Recall, rough-lake water | Weed pixels called water |",
             "|---|---|---|---|---|---|---|---|"]
    for name, r in abl_sum.iterrows():
        lines.append(f"| {name} | {r.iou:.3f} | {r.precision:.3f} | {r.recall:.3f} | {r.f1:.3f} | {r.wind_recall:.3f} "
                     f"| {r.rough_recall:.3f} | {r.weed_false:.3f} |")
    f, t = res["flood"], res["tanks"]
    lines += ["", "## Flood (flood date only)", "",
              f"IoU {f['iou']}, precision {f['precision']}, recall {f['recall']}; "
              f"false flood area on all other dates: {f['false_flood_ha_other_dates']} ha", "",
              "## Tanks", "",
              f"- Truth tanks: {t['truth_tanks']}, matched: {t['detected']}, predicted water bodies: {t['predicted_total']} "
              f"(of which {t['predicted_not_in_truth_beds']} are not tank beds: river or false alarms)",
              f"- Fill error (mean |pred - truth| / bed area), all tank-dates: raw {t['fill_mae_all_raw']}, corrected {t['fill_mae_all_corrected']}",
              f"- Same on wind-event dates only: raw {t['fill_mae_wind_dates_raw']}, corrected {t['fill_mae_wind_dates_corrected']}",
              f"- Wind events: {t['wind_events']}, flagged: {t['wind_events_flagged']}, false wind flags: {t['false_wind_flags']}", ""]
    if res.get("rough_lakes") is not None:
        lines += ["## Rough urban lakes (variant H)", "",
                  "| Lake | Flag | Peak radar cover of outline | Water vs land (dB) | Rest of bed vs land (dB) |",
                  "|---|---|---|---|---|"]
        for r in res["rough_lakes"]:
            lines.append(f"| {r['name']} | {r['flag']} | {r['peak_cover']} | {r['contrast_db']} | {r['rest_gap_db']} |")
        lines += ["", f"Tank-bed outlines by flag: {res['tank_outline_flags']}", ""]
    (out / "BENCHMARK.md").write_text("\n".join(lines))
