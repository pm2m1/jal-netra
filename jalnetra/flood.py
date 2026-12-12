"""Flood mapping by change detection against a dry reference scene."""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


def flood_mask(water: np.ndarray, co_db: np.ndarray, ref_db: np.ndarray,
               normal_water: np.ndarray, logratio_db: float = -3.0,
               min_area_px: int = 25, bed_labels: np.ndarray | None = None,
               expansion_ratio: float = 0.5) -> np.ndarray:
    """New water that is not a tank bed or river and got clearly darker than the reference.

    Requiring a backscatter drop (log-ratio, here simply a dB difference) on top of the
    water mask cuts false alarms from land that is always dark (smooth sand, tarmac,
    radar shadow): those are dark in the reference too, so they do not show a drop.

    Tank expansion: a tank filling past its usual shoreline adds a ring of new water
    touching its bed. A component that touches a bed and is smaller than
    `expansion_ratio` x that bed's area is treated as the tank rising, not a flood.
    Larger components touching a bed (e.g. a river spilling over its floodplain) stay
    floods. Supplying Full Tank Level outlines as [tanks].polygons avoids this guess.
    """
    drop = (co_db - ref_db) < logratio_db
    m = water & drop & ~normal_water & np.isfinite(ref_db)
    lab, n = ndi.label(m)
    if n == 0:
        return m
    sizes = np.bincount(lab.ravel())
    keep = sizes >= min_area_px
    keep[0] = False
    if bed_labels is not None and bed_labels.any():
        bed_area = np.bincount(bed_labels.ravel())
        grown = ndi.grey_dilation(bed_labels, size=3)       # beds grown by 1 px to test contact
        touch = m & (grown > 0)
        for comp, bed in set(zip(lab[touch].tolist(), grown[touch].tolist())):
            if keep[comp] and sizes[comp] < expansion_ratio * bed_area[bed]:
                keep[comp] = False
    return keep[lab]


def pick_reference(dates, scene_water_fraction) -> int:
    """Driest scene (least water) is the reference. Ideally a pre-monsoon date."""
    return int(np.argmin(scene_water_fraction))
