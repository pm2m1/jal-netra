"""Per-tank time series cleanup: catch wind-roughening dips.

Wind roughens the water surface, so part of a tank looks like land and the mapped
area drops for that date only. Real tanks do not lose 30 % of their water in 12 days
and refill 12 days later. A single-date dip below `spike_ratio` x both neighbours is
flagged and replaced with linear interpolation (the raw value is kept alongside).
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def flag_wind_dips(series: np.ndarray, spike_ratio: float = 0.7,
                   min_drop: float = 0.0) -> np.ndarray:
    """Flag single-date dips: value < spike_ratio x both neighbours AND the drop is at
    least min_drop (same units as series). min_drop stops tiny tanks, whose area is
    noisy, from being flagged all the time."""
    s = np.asarray(series, dtype=float)
    flags = np.zeros(s.size, dtype=bool)
    for i in range(1, s.size - 1):
        lo = min(s[i - 1], s[i + 1])
        if lo > 0 and s[i] < spike_ratio * lo and lo - s[i] >= min_drop:
            flags[i] = True
    return flags


def correct(df: pd.DataFrame, spike_ratio: float = 0.7, min_drop_fill: float = 0.1,
            min_coverage: float = 0.9) -> pd.DataFrame:
    """Add partial, wind_flag, water_ha_corr and fill_corr columns per tank.

    Dates where the satellite swath covered less than `min_coverage` of a tank are
    marked partial and interpolated, never compared as dips (a half-imaged tank is
    not a half-empty tank).
    """
    out = []
    for _, g in df.sort_values("date").groupby("tank_id", sort=False):
        g = g.copy()
        partial = g["coverage"].to_numpy() < min_coverage
        raw = g["water_ha"].to_numpy(dtype=float)
        full_idx = np.flatnonzero(~partial)
        flags = np.zeros(len(g), dtype=bool)
        min_drop = min_drop_fill * float(g["bed_ha"].iloc[0])
        if full_idx.size >= 3:
            flags[full_idx] = flag_wind_dips(raw[full_idx], spike_ratio, min_drop)
        bad = flags | partial
        corr = raw.copy()
        good = ~bad
        if bad.any() and good.any():
            x = np.arange(len(corr))
            corr[bad] = np.interp(x[bad], x[good], raw[good])
        g["partial"] = partial
        g["wind_flag"] = flags
        g["water_ha_corr"] = corr
        g["fill_corr"] = np.where(g["bed_ha"] > 0, corr / g["bed_ha"], 0.0)
        out.append(g)
    return pd.concat(out, ignore_index=True) if out else df
