# Synthetic benchmark

Scenes are simulated (see `jalnetra/synthetic.py`). These numbers check the code and
compare methods under the simulator's assumptions. They are **not** real-world accuracy.

## Water detection (mean over all dates)

| Method | IoU | Precision | Recall | F1 | Recall, wind-roughened water | Recall, rough-lake water | Weed pixels called water |
|---|---|---|---|---|---|---|---|
| A raw + global Otsu | 0.040 | 0.040 | 0.999 | 0.074 | 0.964 | 0.998 | 0.796 |
| B Lee + global Otsu | 0.093 | 0.096 | 0.996 | 0.123 | 0.859 | 0.929 | 0.774 |
| C Lee + split-based | 0.561 | 0.624 | 0.831 | 0.703 | 0.010 | 0.194 | 0.000 |
| D Quegan+Lee + split | 0.500 | 0.556 | 0.828 | 0.655 | 0.109 | 0.252 | 0.000 |
| E D + hysteresis | 0.510 | 0.543 | 0.895 | 0.659 | 0.360 | 0.602 | 0.000 |
| F E + dark-land rejection (single-pol pipeline) | 0.691 | 0.795 | 0.836 | 0.801 | 0.258 | 0.002 | 0.000 |
| G full pipeline (F + dual-pol + tank prior) | 0.696 | 0.796 | 0.844 | 0.805 | 0.673 | 0.002 | 0.000 |
| H G + lake outlines (contrast rule) | 0.743 | 0.803 | 0.912 | 0.838 | 0.791 | 0.747 | 0.000 |

## Flood (flood date only)

IoU 0.899, precision 0.999, recall 0.9; false flood area on all other dates: 98.2 ha

## Tanks

- Truth tanks: 40, matched: 31, predicted water bodies: 43 (of which 12 are not tank beds: river or false alarms)
- Fill error (mean |pred - truth| / bed area), all tank-dates: raw 0.0844, corrected 0.075
- Same on wind-event dates only: raw 0.0868, corrected 0.0868
- Wind events: 8, flagged: 0, false wind flags: 0

## Rough urban lakes (variant H)

| Lake | Flag | Peak radar cover of outline | Water vs land (dB) | Rest of bed vs land (dB) |
|---|---|---|---|---|
| rough lake 1 | ok | 0.533 | 5.89 | 1.52 |
| rough lake 2 | ok | 0.621 | 7.43 | 3.36 |
| rough lake 3 | ok | 0.566 | 6.81 | 2.95 |

Tank-bed outlines by flag: {'ok': 29, 'partly_full': 11}
