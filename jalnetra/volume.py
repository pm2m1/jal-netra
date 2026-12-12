"""From water area to "how full": fill % and, if a tank's capacity is known, an estimated volume.

What the radar measures is water SPREAD AREA. "Fill %" here is area / area at full tank level,
using the mapped outline (OpenStreetMap) as the full-tank area. That is the `cover` column.

Volume needs the tank's shape. Without a survey, the usual shortcut is a power law
V = V_full * (A / A_full) ** b. For a cone-shaped bed A grows with depth squared and V with depth
cubed, so b = 1.5; flatter, pan-shaped beds give b nearer 1, steeper ones above 1.5. b is not
measured here, so volumes are given for a range (default 1.2-1.8) around 1.5.

V_full (capacity at full tank level) must come from records: e.g. the Telangana Irrigation &
CAD Department / Mission Kakatiya tank data. Put it in a CSV with columns
    lake_id or name, and capacity_mcm (million m3) or capacity_mcft (million cubic feet)
and set [volume].capacities. No capacity -> no volume (fill % only). Nothing is guessed.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

MCFT_TO_MCM = 0.0283168466


def load_capacities(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    if "capacity_mcm" not in df and "capacity_mcft" in df:
        df["capacity_mcm"] = df["capacity_mcft"] * MCFT_TO_MCM
    if "capacity_mcm" not in df:
        raise ValueError(f"{path}: needs a capacity_mcm or capacity_mcft column")
    if "lake_id" not in df and "name" not in df:
        raise ValueError(f"{path}: needs a lake_id or name column")
    return df


def _match(ts: pd.DataFrame, cap: pd.DataFrame) -> pd.Series:
    """capacity_mcm per row of ts, matched by lake_id first, then by name (case-insensitive)."""
    out = pd.Series(np.nan, index=ts.index)
    if "lake_id" in cap:
        m = cap.dropna(subset=["lake_id"]).set_index("lake_id")["capacity_mcm"]
        out = ts["lake_id"].map(m)
    if "name" in cap:
        m = cap.dropna(subset=["name"]).assign(k=lambda d: d["name"].str.strip().str.lower()) \
            .drop_duplicates("k").set_index("k")["capacity_mcm"]
        by_name = ts["name"].fillna("").str.strip().str.lower().map(m)
        out = out.fillna(by_name)
    return out


def add_volume(ts: pd.DataFrame, cap: pd.DataFrame | None, b: float = 1.5,
               b_range: tuple[float, float] = (1.2, 1.8)) -> pd.DataFrame:
    ts = ts.copy()
    ts["fill_pct"] = (100 * ts["cover"].clip(0, 1)).round(1)
    if cap is None or cap.empty:
        return ts
    vfull = _match(ts, cap)
    f = ts["cover"].clip(0, 1)
    ts["capacity_mcm"] = vfull.round(4)
    ts["volume_mcm"] = (vfull * f ** b).round(4)
    lo_b, hi_b = sorted(b_range)
    ts["volume_mcm_low"] = (vfull * f ** hi_b).round(4)     # larger b -> smaller volume (f <= 1)
    ts["volume_mcm_high"] = (vfull * f ** lo_b).round(4)
    return ts


def apply_to_outputs(out_dir: str | Path, capacities: str | Path | None, b: float = 1.5,
                     b_range=(1.2, 1.8)) -> dict:
    """Add fill_pct (+ volume if capacities) to lakes_timeseries.csv and lakes.geojson in place."""
    out = Path(out_dir)
    ts = pd.read_csv(out / "lakes_timeseries.csv")
    cap = load_capacities(capacities) if capacities and Path(capacities).exists() else None
    ts = add_volume(ts.drop(columns=[c for c in ("fill_pct", "capacity_mcm", "volume_mcm", "volume_mcm_low",
                                                  "volume_mcm_high") if c in ts]), cap, b, b_range)
    ts.to_csv(out / "lakes_timeseries.csv", index=False)
    gj = out / "lakes.geojson"
    n_vol = 0
    if gj.exists():
        fc = json.loads(gj.read_text())
        last = ts.sort_values("date").groupby("lake_id").tail(1).set_index("lake_id")
        for f in fc["features"]:
            p = f["properties"]
            if p.get("id") in last.index:
                r = last.loc[p["id"]]
                p["latest_fill_pct"] = float(r.fill_pct)
                if "volume_mcm" in r and pd.notna(r.volume_mcm):
                    p.update({"capacity_mcm": float(r.capacity_mcm), "latest_volume_mcm": float(r.volume_mcm),
                              "latest_volume_range_mcm": [float(r.volume_mcm_low), float(r.volume_mcm_high)]})
                    n_vol += 1
        gj.write_text(json.dumps(fc))
    return {"lakes": int(ts.lake_id.nunique()), "with_volume": n_vol, "exponent": b, "exponent_range": list(b_range)}
