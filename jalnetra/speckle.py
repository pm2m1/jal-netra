"""Speckle filtering. All maths happens on linear intensity; inputs/outputs are dB.

SAR speckle is multiplicative: I = R * n, with n ~ Gamma(L, 1/L) for an L-look image.
Mean-preserving filters must therefore work in linear power, never on dB.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import uniform_filter

EPS = 1e-10


def db_to_lin(db: np.ndarray) -> np.ndarray:
    return np.power(10.0, db / 10.0, dtype=np.float32)


def lin_to_db(lin: np.ndarray) -> np.ndarray:
    return (10.0 * np.log10(np.maximum(lin, EPS))).astype(np.float32)


def _masked_local_mean(x: np.ndarray, valid: np.ndarray, size: int) -> np.ndarray:
    num = uniform_filter(np.where(valid, x, 0.0), size=size, mode="reflect")
    den = uniform_filter(valid.astype(np.float32), size=size, mode="reflect")
    return num / np.maximum(den, EPS)


def lee(db: np.ndarray, window: int = 7, looks: float = 4.0) -> np.ndarray:
    """Classic Lee (1980) adaptive filter.

    out = m + k (I - m),  k = (var - m^2 Cu^2) / (var (1 + Cu^2)), clipped to [0, 1],
    with Cu^2 = 1/L the speckle variation coefficient squared. Homogeneous areas
    (k ~ 0) get the local mean; edges and point targets (k ~ 1) are kept.
    """
    valid = np.isfinite(db)
    x = np.where(valid, db_to_lin(np.nan_to_num(db)), 0.0).astype(np.float64)
    m = _masked_local_mean(x, valid, window)
    m2 = _masked_local_mean(x * x, valid, window)
    var = np.maximum(m2 - m * m, 0.0)
    cu2 = 1.0 / looks
    k = (var - m * m * cu2) / np.maximum(var * (1.0 + cu2), EPS)
    k = np.clip(k, 0.0, 1.0)
    out = lin_to_db(m + k * (x - m))
    out[~valid] = np.nan
    return out


def quegan(stack_db: np.ndarray, window: int = 7) -> np.ndarray:
    """Quegan & Yu (2001) multi-temporal filter for a co-registered stack (T, H, W).

    J_k = (E[I_k] / N) * sum_i I_i / E[I_i]

    Each date keeps its own local mean (so real change survives) while speckle is
    averaged across N dates, reducing it roughly by a factor N in variance.
    """
    valid = np.isfinite(stack_db)
    x = np.where(valid, db_to_lin(np.nan_to_num(stack_db)), 0.0).astype(np.float64)
    means = np.stack([_masked_local_mean(x[t], valid[t], window) for t in range(x.shape[0])])
    ratio = np.where(valid, x / np.maximum(means, EPS), 0.0)
    n_valid = np.maximum(valid.sum(axis=0), 1)
    avg_ratio = ratio.sum(axis=0) / n_valid
    out = lin_to_db(means * avg_ratio[None])
    out[~valid] = np.nan
    return out


def enl(db: np.ndarray, region: tuple[slice, slice]) -> float:
    """Equivalent number of looks of a homogeneous region: mean^2 / var (linear)."""
    x = db_to_lin(db[region])
    x = x[np.isfinite(x)]
    return float(x.mean() ** 2 / max(x.var(), EPS))
