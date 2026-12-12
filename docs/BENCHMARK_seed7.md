# Synthetic benchmark

Scenes are simulated (see `jalnetra/synthetic.py`). These numbers check the code and
compare methods under the simulator's assumptions. They are **not** real-world accuracy.

## Water detection (mean over all dates)

| Method | IoU | Precision | Recall | F1 | Recall, wind-roughened water | Recall, rough-lake water | Weed pixels called water |
|---|---|---|---|---|---|---|---|
| A raw + global Otsu | 0.049 | 0.049 | 0.999 | 0.090 | 0.953 | 0.997 | 0.775 |
| B Lee + global Otsu | 0.098 | 0.101 | 0.995 | 0.131 | 0.797 | 0.920 | 0.786 |
| C Lee + split-based | 0.623 | 0.685 | 0.858 | 0.759 | 0.011 | 0.116 | 0.000 |
| D Quegan+Lee + split | 0.530 | 0.593 | 0.827 | 0.683 | 0.041 | 0.085 | 0.000 |
| E D + hysteresis | 0.547 | 0.591 | 0.873 | 0.696 | 0.118 | 0.200 | 0.000 |
| F E + dark-land rejection (single-pol pipeline) | 0.785 | 0.896 | 0.860 | 0.877 | 0.118 | 0.103 | 0.000 |
| G full pipeline (F + dual-pol + tank prior) | 0.789 | 0.896 | 0.864 | 0.879 | 0.653 | 0.103 | 0.000 |
| H G + lake outlines (contrast rule) | 0.800 | 0.885 | 0.888 | 0.886 | 0.666 | 0.311 | 0.000 |

## Flood (flood date only)

IoU 0.927, precision 0.998, recall 0.929; false flood area on all other dates: 1.8 ha

## Tanks

- Truth tanks: 40, matched: 35, predicted water bodies: 41 (of which 6 are not tank beds: river or false alarms)
- Fill error (mean |pred - truth| / bed area), all tank-dates: raw 0.0795, corrected 0.0739
- Same on wind-event dates only: raw 0.1755, corrected 0.1755
- Wind events: 10, flagged: 0, false wind flags: 0

## Rough urban lakes (variant H)

| Lake | Flag | Peak radar cover of outline | Water vs land (dB) | Rest of bed vs land (dB) |
|---|---|---|---|---|
| rough lake 1 | check_optical | 0.484 | 7.54 | 3.31 |
| rough lake 2 | check_optical | 0.428 | 5.01 | 2.61 |
| rough lake 3 | ok | 0.51 | 5.23 | 2.33 |

Tank-bed outlines by flag: {'ok': 28, 'partly_full': 12}
