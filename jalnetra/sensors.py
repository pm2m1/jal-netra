"""Compare two radar runs on the same grid (EOS-04 HH vs Sentinel-1 VV), and merge their lake series.

Both are C-band, but the sensors, polarisations (HH vs VV), look angles and processing
chains differ. So:
- Where they agree within a few days, the water map is unlikely to be a processing artefact.
- Per lake, the pattern of disagreement says something about the cause:
    agree         mean |cover difference| < 0.15
    a_higher      run A (EOS-04) sees clearly more water on most date pairs
    b_higher      run B (Sentinel-1) sees clearly more water on most date pairs
    unstable      large differences with changing sign: date-specific effects such as wind
                  roughening on one pass, a fast level change between the two dates, or speckle
                  on a small lake
  A consistent difference is a sensor/polarisation effect (VV is roughened by wind more easily
  than HH; floating weeds and emergent plants affect the two differently). A lake that is low in
  BOTH radars while Sentinel-2 sees open water is the weeds/vegetation case, not wind: wind does
  not blow for weeks on every pass.
- Merging both runs gives a denser lake time series (EOS-04 + Sentinel-1 dates together).
"""
from __future__ import annotations

import datetime as dt
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

from .optical import compare

log = logging.getLogger("jalnetra")


def _dates(out: Path) -> list[str]:
    return sorted(m.stem.split("_")[1] for m in (out / "masks").glob("water_*.tif"))


def _d(s: str) -> dt.date:
    s = s.replace("-", "")
    return dt.date(int(s[:4]), int(s[4:6]), int(s[6:8]))


def pair_dates(a: list[str], b: list[str], max_days: int = 3) -> list[tuple[str, str, int]]:
    """For every date of A, the nearest date of B within max_days (each B used once, closest first)."""
    cands = sorted((abs((_d(x) - _d(y)).days), x, y) for x in a for y in b if abs((_d(x) - _d(y)).days) <= max_days)
    used_a, used_b, out = set(), set(), []
    for gap, x, y in cands:
        if x in used_a or y in used_b:
            continue
        used_a.add(x)
        used_b.add(y)
        out.append((x, y, (_d(y) - _d(x)).days))
    return sorted(out)


def _read(p: Path):
    with rasterio.open(p) as src:
        return src.read(1), src.transform, (src.width, src.height), src.crs


def classify_lake(diffs: list[float], tol: float = 0.15) -> str:
    d = np.asarray(diffs, float)
    if d.size == 0:
        return "no_pairs"
    if np.mean(np.abs(d)) < tol:
        return "agree"
    med = float(np.median(d))
    if med > tol and (d > 0).mean() >= 2 / 3:
        return "a_higher"
    if med < -tol and (d < 0).mean() >= 2 / 3:
        return "b_higher"
    return "unstable"


def compare_runs(out_a: str | Path, outs_b: list[str | Path], max_days: int = 3,
                 label_a: str = "EOS-04", labels_b: list[str] | None = None, tol: float = 0.15) -> dict:
    out_a = Path(out_a)
    outs_b = [Path(p) for p in outs_b]
    labels_b = labels_b or [p.name for p in outs_b]
    sdir = out_a / "sensors"
    sdir.mkdir(exist_ok=True)
    da = _dates(out_a)
    pair_rows, lake_rows = [], []
    la = pd.read_csv(out_a / "lakes_timeseries.csv") if (out_a / "lakes_timeseries.csv").exists() else None
    pairs_all = []
    for ob, lb in zip(outs_b, labels_b):
        for x, y, gap in pair_dates(da, _dates(ob), max_days):
            pairs_all.append((abs(gap), x, y, gap, ob, lb))
    # Each EOS-04 date keeps its closest Sentinel-1 date over all runs.
    best: dict[str, tuple] = {}
    for p in sorted(pairs_all, key=lambda t: t[0]):
        best.setdefault(p[1], p)
    for x in sorted(best):
        _, _, y, gap, ob, lb = best[x]
        ma, tra, sza, crs_a = _read(out_a / "masks" / f"water_{x}.tif")
        mb, trb, szb, crs_b = _read(ob / "masks" / f"water_{y}.tif")
        if tra != trb or sza != szb:
            raise ValueError(f"{ob} is on a different grid from {out_a}; use the same [aoi].bbox and [grid].res.")
        px_ha = abs(tra.a * tra.e) / 1e4
        c = compare(ma, mb, px_ha)
        pair_rows.append({"date_a": x, "date_b": y, "run_b": lb, "gap_days": gap,
                          "common_valid_frac": c["common_clear_frac"], "a_ha": c["radar_ha"], "b_ha": c["optical_ha"],
                          "iou": c["iou"], "b_sees_of_a": c["precision"], "a_sees_of_b": c["recall"]})
        lb_ts = ob / "lakes_timeseries.csv"
        if la is not None and lb_ts.exists():
            l2 = pd.read_csv(lb_ts)
            xa, yb = f"{x[:4]}-{x[4:6]}-{x[6:]}", f"{y[:4]}-{y[4:6]}-{y[6:]}"
            ga = la[la.date == xa].set_index("lake_id")
            gb = l2[l2.date == yb].set_index("lake_id")
            for lid in ga.index.intersection(gb.index):
                ra, rb = ga.loc[lid], gb.loc[lid]
                if min(ra.coverage, rb.coverage) < 0.8:
                    continue
                lake_rows.append({"lake_id": lid, "name": ra.get("name", ""), "date_a": xa, "date_b": yb,
                                  "run_b": lb, "outline_ha": ra.outline_ha, "a_ha": ra.water_ha, "b_ha": rb.water_ha,
                                  "a_cover": round(float(ra.cover), 3), "b_cover": round(float(rb.cover), 3),
                                  "diff_cover": round(float(ra.cover - rb.cover), 3)})
    pairs = pd.DataFrame(pair_rows)
    pairs.to_csv(sdir / "sensor_pairs.csv", index=False)
    lakes = pd.DataFrame(lake_rows)
    lakes.to_csv(sdir / "sensor_lakes.csv", index=False)

    per_lake = []
    if not lakes.empty:
        for (lid, name), g in lakes.groupby(["lake_id", "name"], dropna=False):
            per_lake.append({"lake_id": lid, "name": name if isinstance(name, str) else "",
                             "outline_ha": float(g.outline_ha.iloc[0]), "pairs": len(g),
                             "mean_abs_diff": round(float(g.diff_cover.abs().mean()), 3),
                             "median_diff": round(float(g.diff_cover.median()), 3),
                             "pattern": classify_lake(g.diff_cover.tolist(), tol)})
    per = pd.DataFrame(per_lake)
    if not per.empty:
        per = per.sort_values("outline_ha", ascending=False)
    per.to_csv(sdir / "sensor_lake_patterns.csv", index=False)
    combined = merge_series(out_a, outs_b, label_a, labels_b)
    combined.to_csv(sdir / "lakes_combined.csv", index=False)

    summ = {"pairs": len(pairs),
            "median_iou": None if pairs.empty else round(float(pairs.iou.median()), 3),
            "lake_pairs": len(lakes),
            "lake_cover_mae": None if lakes.empty else round(float(lakes.diff_cover.abs().mean()), 3),
            "lake_cover_bias_a_minus_b": None if lakes.empty else round(float(lakes.diff_cover.mean()), 3),
            "lake_r2_ha": None if len(lakes) < 3 else round(float(np.corrcoef(lakes.a_ha, lakes.b_ha)[0, 1] ** 2), 3),
            "patterns": {} if per.empty else per.pattern.value_counts().to_dict(),
            "dates_a": len(da), "dates_combined": int(combined.date.nunique()) if not combined.empty else 0}
    (sdir / "summary.json").write_text(json.dumps(summ, indent=2))
    _report(sdir, summ, pairs, per, label_a)
    _plot(sdir, combined, out_a)
    return summ


def merge_series(out_a: Path, outs_b: list[Path], label_a: str, labels_b: list[str]) -> pd.DataFrame:
    parts = []
    for o, lab in [(out_a, label_a), *zip(outs_b, labels_b)]:
        p = Path(o) / "lakes_timeseries.csv"
        if p.exists():
            df = pd.read_csv(p)
            df["sensor"] = lab
            parts.append(df[["lake_id", "name", "date", "sensor", "outline_ha", "water_ha", "cover", "coverage"]])
    if not parts:
        return pd.DataFrame(columns=["lake_id", "name", "date", "sensor", "outline_ha", "water_ha", "cover", "coverage"])
    return pd.concat(parts).sort_values(["lake_id", "date", "sensor"]).reset_index(drop=True)


def _report(sdir: Path, s: dict, pairs: pd.DataFrame, per: pd.DataFrame, label_a: str) -> None:
    L = ["# Radar vs radar: EOS-04 and Sentinel-1", "",
         f"Date pairs within the allowed gap: **{s['pairs']}**; median IoU **{s['median_iou']}**.",
         f"Lake-date pairs (>= 80 % of outline seen by both): **{s['lake_pairs']}**; mean |cover difference| "
         f"**{s['lake_cover_mae']}**; bias ({label_a} minus Sentinel-1) **{s['lake_cover_bias_a_minus_b']}**; "
         f"R² of lake water area **{s['lake_r2_ha']}**.",
         f"Combined lake series: **{s['dates_combined']}** dates (EOS-04 alone: {s['dates_a']}).", "",
         "## Date pairs", ""]
    if not pairs.empty:
        L += ["| EOS-04 | Sentinel-1 | run | gap (d) | EOS-04 ha | S1 ha | IoU |", "|---|---|---|---|---|---|---|"]
        L += [f"| {r.date_a} | {r.date_b} | {r.run_b} | {r.gap_days:+d} | {r.a_ha} | {r.b_ha} | {r.iou} |"
              for r in pairs.itertuples()]
    L += ["", "## Lake patterns", "",
          "agree = mean |cover difference| < 0.15; a_higher / b_higher = one radar consistently sees more; "
          "unstable = large, changing differences (wind on one pass, fast level change, small lake).", ""]
    if not per.empty:
        L += ["| lake | name | outline ha | pairs | mean abs diff | median diff (A-B) | pattern |",
              "|---|---|---|---|---|---|---|"]
        L += [f"| {r.lake_id} | {r.name} | {r.outline_ha:.1f} | {r.pairs} | {r.mean_abs_diff} | {r.median_diff} | {r.pattern} |"
              for r in per.itertuples()]
    L += ["", "Gaps of a few days matter during refills and floods: a real level change between the two "
          "dates shows up here as disagreement."]
    (sdir / "SENSORS.md").write_text("\n".join(L) + "\n")


def _plot(sdir: Path, combined: pd.DataFrame, out_a: Path, n: int = 6) -> None:
    if combined.empty:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    big = (combined.dropna(subset=["name"]).query("name != '' and not name.str.startswith('unnamed')", engine="python")
           .groupby("lake_id").outline_ha.first().sort_values(ascending=False).head(n).index.tolist())
    if not big:
        return
    opt = None
    lv = out_a / "validation" / "lakes_validation.csv"
    if lv.exists():
        opt = pd.read_csv(lv)
        if "usable" in opt:
            opt = opt[opt.usable.astype(bool)]
    fig, axes = plt.subplots(int(np.ceil(len(big) / 2)), 2, figsize=(11, 2.8 * np.ceil(len(big) / 2)), dpi=100,
                             squeeze=False)
    marks = {0: "o", 1: "s", 2: "^", 3: "D"}
    for ax, lid in zip(axes.ravel(), big):
        g = combined[combined.lake_id == lid]
        for k, (sen, gs) in enumerate(g.groupby("sensor")):
            gs = gs[gs.coverage >= 0.8]
            ax.plot(pd.to_datetime(gs.date), gs.water_ha, marker=marks.get(k, "o"), lw=1, ms=4, label=sen)
        if opt is not None:
            go = opt[opt.lake_id == lid]
            if not go.empty:
                ax.scatter(pd.to_datetime(go.s2_date), go.optical_ha, marker="*", s=70, c="k", zorder=5,
                           label="Sentinel-2 (open water)")
        ax.axhline(float(g.outline_ha.iloc[0]), color="0.6", ls=":", lw=1)
        ax.set_title(f"{g.name.iloc[0]} ({lid})", fontsize=9)
        ax.set_ylabel("water ha", fontsize=8)
        ax.tick_params(labelsize=7)
    for ax in axes.ravel()[len(big):]:
        ax.axis("off")
    axes[0, 0].legend(fontsize=7)
    fig.suptitle("Lake water area: EOS-04 + Sentinel-1 (+ Sentinel-2 where clear). Dotted = mapped outline.",
                 fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(sdir / "lakes_combined.png")
    plt.close(fig)
