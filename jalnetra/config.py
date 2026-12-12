"""Load the TOML config into a plain nested dict with defaults filled in."""
from __future__ import annotations

import copy
import tomllib
from pathlib import Path

DEFAULTS: dict = {
    "aoi": {"name": "aoi", "bbox": None},
    "grid": {"res": 20.0, "crs": ""},
    "search": {
        "collections": ["EOS-04_SAR-MRS_L2B"],
        "start": None,
        "end": None,
        "limit": 100,
    },
    "calibration": {"mode": "auto", "dn_offset_db": 0.0, "co_band": 1, "cross_band": 2},
    "speckle": {"method": "lee", "window": 7, "looks": 4.0, "multitemporal": True},
    "water": {
        "method": "split",
        "tile": 64,
        "hysteresis_db": 1.5,
        "min_area_px": 10,
        "dual_pol": True,
        "dual_pol_margin_db": 4.0,
        "rescue_cross_offset_db": 1.0,
        "co_range_db": [-24.0, -13.0],
        "cross_range_db": [-30.0, -19.0],
    },
    "tanks": {"polygons": "", "min_frequency": 0.25, "min_area_ha": 2.0,
              "water_median_max_db": -19.0, "ambiguous_median_db": -20.5,
              "static_area_cv": 0.1},
    "flood": {"logratio_db": -3.0, "min_area_ha": 1.0, "expansion_ratio": 0.5,
              "landcover": "", "paddy_crop_frac": 0.5,
              "reference_date": ""},
    "wind": {"spike_ratio": 0.0, "min_drop_fill": 0.1},
    "optical": {"stac_url": "https://earth-search.aws.element84.com/v1", "days": 7, "max_cloud": 80.0,
                "min_clear": 0.3, "ndwi_threshold": 0.0, "lake_min_clear": 0.8},
    "sentinel1": {"stac_url": "https://planetarycomputer.microsoft.com/api/stac/v1",
                  "collection": "sentinel-1-rtc", "orbit": 0, "min_cover": 0.95, "dest": "data/s1"},
    "volume": {"capacities": "", "exponent": 1.5, "exponent_range": [1.2, 1.8]},
    "event": {"reports": "config/montha_reports.csv", "buffer_m": 150.0, "urban_rise_db": 3.0,
              "controls": 300},
    "lakes": {"outlines": "", "min_area_ha": 2.0, "contrast_db": 6.0, "max_db": -12.0,
              "ring_inner_px": 3, "ring_outer_px": 15, "min_px": 5, "check_cover": 0.5, "gap_db": 2.5},
}


def _merge(base: dict, override: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(path: str | Path | None) -> dict:
    if path is None:
        return copy.deepcopy(DEFAULTS)
    with open(path, "rb") as f:
        user = tomllib.load(f)
    return _merge(DEFAULTS, user)
