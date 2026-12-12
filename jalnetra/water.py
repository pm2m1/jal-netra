"""Open-water detection from SAR backscatter (dB).

Calm water is a specular reflector: almost no energy returns to the radar, so it
shows up as the darkest class (co-pol typically below about -15 dB). The job is to
find the right threshold for *this* scene and clean up the result.

Methods
-------
otsu   : one global Otsu threshold. Fails when water is a small part of the scene,
         because the histogram is then not bimodal.
split  : split-based thresholding (Martinis et al. 2009, Chini et al. 2017 style).
         Tile the scene, keep only tiles that are clearly bimodal (Ashman's D > 2,
         both classes well represented), and run Otsu on those pooled pixels.
Both are followed by hysteresis region growing and a minimum mapping unit.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi
from skimage.filters import apply_hysteresis_threshold, threshold_otsu


@dataclass
class WaterResult:
    mask: np.ndarray          # bool, True = water
    threshold_db: float       # co-pol threshold used
    method: str
    n_tiles: int = 0          # bimodal tiles found (split method)
    cross_threshold_db: float | None = None


def _otsu(values: np.ndarray) -> float:
    v = values[np.isfinite(values)]
    v = np.clip(v, -35, 10)
    return float(threshold_otsu(v, nbins=256))


def ashman_d(values: np.ndarray, t: float) -> tuple[float, float]:
    """Ashman's D between the two classes split at t, and the smaller class fraction."""
    lo, hi = values[values < t], values[values >= t]
    if lo.size < 2 or hi.size < 2:
        return 0.0, 0.0
    d = np.sqrt(2) * abs(hi.mean() - lo.mean()) / np.sqrt(lo.var() + hi.var() + 1e-9)
    return float(d), float(min(lo.size, hi.size) / values.size)


def split_threshold(db: np.ndarray, tile: int = 64, min_d: float = 2.0,
                    min_frac: float = 0.1, max_tiles: int = 50,
                    max_water_mean_db: float = -15.0) -> tuple[float | None, int]:
    """Threshold from bimodal tiles only. Returns (threshold, n_tiles) or (None, 0).

    A tile only counts if its dark class actually looks like water
    (mean < max_water_mean_db). Without this check, tiles split between two land
    covers (wet crops vs dry soil) are also bimodal and drag the threshold up into
    land values. This failure showed up on the synthetic benchmark.
    """
    h, w = db.shape
    cands = []
    for r in range(0, h - tile + 1, tile):
        for c in range(0, w - tile + 1, tile):
            t_vals = db[r:r + tile, c:c + tile]
            t_vals = t_vals[np.isfinite(t_vals)]
            if t_vals.size < tile * tile * 0.8:
                continue
            t = _otsu(t_vals)
            d, frac = ashman_d(t_vals, t)
            low = t_vals[t_vals < t]
            if d >= min_d and frac >= min_frac and low.size and low.mean() < max_water_mean_db:
                cands.append((d, r, c))
    if not cands:
        return None, 0
    cands.sort(reverse=True)
    pool = np.concatenate([db[r:r + tile, c:c + tile].ravel() for _, r, c in cands[:max_tiles]])
    return _otsu(pool), len(cands)


def _drop_small(mask: np.ndarray, min_area_px: int) -> np.ndarray:
    """Remove connected components smaller than min_area_px (works on any scikit-image)."""
    lab, n = ndi.label(mask)
    if n == 0:
        return mask
    sizes = np.bincount(lab.ravel())
    keep = sizes >= min_area_px
    keep[0] = False
    return keep[lab]


def _clean(mask: np.ndarray, min_area_px: int) -> np.ndarray:
    mask = ndi.binary_closing(mask, structure=ndi.generate_binary_structure(2, 1))
    mask = _drop_small(mask, min_area_px)
    mask = ~_drop_small(~mask, min_area_px)   # fill small holes
    return mask


def detect_water(co_db: np.ndarray, cross_db: np.ndarray | None = None, method: str = "split",
                 tile: int = 64, hysteresis_db: float = 1.5, min_area_px: int = 10,
                 dual_pol: bool = True, dual_pol_margin_db: float = 4.0,
                 rescue_cross_offset_db: float = 1.0,
                 prior: np.ndarray | None = None,
                 co_range: tuple[float, float] = (-24.0, -13.0),
                 cross_range: tuple[float, float] = (-30.0, -19.0)) -> WaterResult:
    """Detect water. `prior` (bool) marks where water is known to occur (e.g. tank beds);
    dual-pol rescue is allowed there even when no co-pol water pixel survives (a fully
    wind-roughened tank).

    co_range / cross_range clamp the threshold to physically plausible values for
    calm water. They are priors for C-band; check them against your own sensor and pol
    (HH from EOS-04 vs VV from Sentinel-1) using `jalnetra inspect` histograms.
    """
    valid = np.isfinite(co_db)
    n_tiles = 0
    used = method
    if method == "split":
        t, n_tiles = split_threshold(co_db, tile=tile, max_water_mean_db=co_range[1] - 2)
        if t is None:
            t, used = _otsu(co_db[valid]), "otsu-fallback"
        t = float(np.clip(t, *co_range))
    elif method == "otsu":
        t = _otsu(co_db[valid])
    else:
        raise ValueError(method)

    neg = np.where(valid, -co_db, -np.inf)
    if hysteresis_db > 0:
        # Seeds must be clearly water (t - h); growth allowed up to t + h if connected to a seed.
        mask = apply_hysteresis_threshold(neg, -(t + hysteresis_db), -(t - hysteresis_db))
    else:
        mask = co_db < t

    t_cross = None
    if dual_pol and cross_db is not None:
        # Wind roughens the surface and lifts co-pol water returns towards land values.
        # Cross-pol from water stays low, so accept pixels that are dark in cross-pol AND
        # only moderately bright in co-pol (rules out bright land that is dark in cross-pol).
        cvalid = np.isfinite(cross_db)
        tc, _ = (split_threshold(cross_db, tile=tile, max_water_mean_db=cross_range[1] - 2)
                 if method == "split" else (None, 0))
        t_cross = tc if tc is not None else _otsu(cross_db[cvalid])
        t_cross = float(np.clip(t_cross, *cross_range))
        rescue = (cvalid & (cross_db < t_cross - rescue_cross_offset_db)
                  & (co_db < t + dual_pol_margin_db))
        # Only rescue pixels connected to confirmed water (a roughened part of a tank),
        # never isolated dark land patches.
        lab, _ = ndi.label(mask | rescue)
        touching = np.unique(lab[mask])
        connected = np.isin(lab, touching[touching > 0])
        mask = mask | (rescue & connected)
        if prior is not None:
            # Inside known tank beds, also accept isolated pixels, but only if they are
            # clearly dark in cross-pol (2 dB stricter): a dry, bare tank bed must not pass.
            strict = (cvalid & (cross_db < t_cross - rescue_cross_offset_db - 1.5)
                      & (co_db < t + dual_pol_margin_db))
            mask = mask | (strict & prior)

    mask &= valid
    return WaterResult(_clean(mask, min_area_px), float(t), used, n_tiles, t_cross)
