# Jalnetra: cloud-proof monsoon tank & flood monitor

Telangana runs on thousands of village irrigation tanks. During the monsoon, when you most want to know
how full they are, optical satellites are blind because of cloud. Radar (SAR) is not: it sees through cloud,
day or night. Calm water is a mirror to radar, so it shows up as the darkest thing in the image.

Jalnetra takes a season of **EOS-04 (RISAT-1A)** or **Sentinel-1** SAR scenes and produces:

- **Water mask** for every satellite pass
- **Per-tank fill series**: water spread area (ha) and fill % (area ÷ full-tank area), over the monsoon.
  Volume only where a tank's capacity is supplied (v0.4); radar measures area, not depth.
  **How to read fill %:** without Full Tank Level (FTL) outlines, a tank's "bed" is the area the radar saw as
  water on ≥25% of passes. Fill is then relative to the radar's own seasonal maximum, so late-monsoon values
  near 100% mean "as full as this season's radar has seen it", not "at FTL". Supply FTL polygons
  (`[tanks].polygons`) to get a true % of FTL
- **Flood map**: new water outside tanks and rivers that appeared after rain
- **Per-lake check against known outlines** (v0.2): lakes from OpenStreetMap get a contrast-based water test and
  a confidence flag, so a weedy or drained lake is reported as "check optical", not silently as "no water"
- **Second radar (v0.4)**: Sentinel-1 on the same grid, compared with EOS-04 date by date, and merged into
  a denser lake series (EOS-04 9 dates + Sentinel-1 up to ~28 dates for Jun–Nov 2025)
- **Real flood event check (v0.4)**: Cyclone Montha (29–30 Oct 2025), radar before/after vs ~50 places named
  in news reports, against random control points
- **Independent accuracy check (v0.4)**: blind labelling sheet with dated Sentinel-2 chips → accuracy and
  water area with 95 % confidence intervals (replaces the field visit we could not do)
- **API and map dashboard** to browse it all: search a lake by name, or click anywhere to see what the radar saw there
- **Public website (v0.5)**: one page for farmers, officials and reviewers, in **English, Telugu and Hindi**.
  Search your village, get a plain answer ("about ¾ full, filling up, confidence good"); switch to the map and
  tables, or read how it works and how accurate it is. Free to host on GitHub Pages, works on a phone.
- **Any area, in the cloud (v0.6)**: a Google Earth Engine app. Draw up to 30 × 30 km anywhere, pick a monsoon
  (2017+), and Google's cloud reads Sentinel-1 radar and returns tank fill, flood signs and a CSV in 1–3 minutes.
  Nothing is downloaded to the user's device. Your EOS-04 results can be added for the areas you processed.

![dashboard](docs/dashboard.png)

---

## How it works

```
GeoTIFFs ─► warp to one UTM grid ─► Quegan multi-temporal + Lee speckle filter (linear power)
        ─► split-based threshold (only tiles that are bimodal AND whose dark class looks like water)
        ─► hysteresis growth ─► dual-pol rescue of wind-roughened water (HV/VH)
        ─► tank beds from water frequency (or your tank polygons) ─► drop "dark land" look-alikes
        ─► per-tank area + fill ─► flood = new water with a ≥3 dB drop vs the driest scene
        ─► (optional) known lake outlines: contrast rule inside each outline + confidence flag
```

| Step | Why |
|---|---|
| Speckle filtering in **linear power**, never dB | Speckle is multiplicative. Averaging dB values biases the mean. |
| **Split-based** threshold, not global Otsu | Water is often 1–5% of the scene, so the histogram isn't bimodal and global Otsu fails (IoU 0.04 in the benchmark). |
| Tile must have a *water-like* dark class | Wet crops vs dry soil is also bimodal. Without this check the threshold drifted to −9 dB (found on the benchmark). |
| Dual-pol rescue | Wind roughens water, so co-pol goes bright. Cross-pol stays darker. Rescue only pixels connected to confirmed water, or clearly dark inside known tank beds. |
| Dark-land rejection | Sand, tarmac and radar shadow are always dark. Calm water sits lower (< −19 dB), and tanks change size over the season while sand doesn't. |
| Partial-swath handling | Half-imaged tank ≠ half-empty tank. Dates where < 90% of a tank was covered are interpolated. |
| Tank expansion ≠ flood | A tank rising past its usual shoreline is not a flood. A small ring of new water touching a bed is treated as tank rise. |
| Contrast rule inside known outlines | Weedy urban lakes read only −13 to −15 dB, right at the global cut. Inside a mapped outline, a pixel is water if it is ≥ 6 dB darker than the land ring around the lake (and below −12 dB). See the Bhadrakali case study. |
| Confidence flag per lake | If radar water stays under half the outline all season, the rest of the bed (minus a 2-pixel band along every shoreline, where pixels are half water) decides: reads like the surrounding land → `partly_full` (usually low or dry, but not proof); darker than land but not water-dark → `check_optical` (weeds, algae, wet mud or rough water; radar cannot tell which). |

---

## Quick start: synthetic demo (no satellite data needed, ~1 min)

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[api,dev]"

jalnetra synth --out demo
jalnetra run -c config/synthetic.toml --scenes demo/scenes --out outputs --lakes demo/truth/lakes.geojson
jalnetra serve --out outputs
jalnetra benchmark --syn demo --out bench
pytest -q
```

- `jalnetra synth --out demo`: 13 simulated EOS-04-like passes with ground truth
- `jalnetra serve --out outputs`: open http://127.0.0.1:8000
- `pytest -q`: 36 tests

The synthetic demo writes calibrated dB with textbook values, so it has its own config
(`config/synthetic.toml`). `config/warangal.toml` is set up for real EOS-04 DN data; do not mix them.

`docs/demo_dashboard.html` is a standalone copy of the dashboard with demo data embedded. It needs internet only
for the Leaflet/Chart.js CDN and map tiles.

---

## Real data: Warangal

### 1. Get the data (free)

- Make an account at **bhoonidhi.nrsc.gov.in**. EOS-04 ScanSAR (MRS/CRS), Resourcesat, Landsat and Sentinel are *open for all*.
- **Option A, the API:** any registered Bhoonidhi login works (no separate approval). Then:
  ```bash
  export BHOONIDHI_USER=pm2m1
  read -s "BHOONIDHI_PASSWORD?Bhoonidhi password: "
  export BHOONIDHI_PASSWORD
  jalnetra search -c config/warangal.toml
  jalnetra download --items items.json --match _DH_D_R_ --out data/raw_2025
  ```
  The client caches the token (limit: 20 token requests/hour) and respects 3 searches/s and 5 downloads/minute.
  Downloads skip what is already on disk and retry timeouts, so re-running the same command resumes.
- **Option B, manual:** Bhoonidhi *Browse & Order* → EOS-04 MRS **L2B** (terrain-normalised analysis-ready data) → download, unzip into `data/raw/<product>/`.
- **Sentinel-1** (more dates): GRD must be calibrated and terrain-corrected first (ESA SNAP, free). The pipeline expects backscatter GeoTIFFs, not raw GRD.

### 2. Prepare and check

```bash
jalnetra prepare data/raw data/scenes
jalnetra inspect data/scenes/*.tif
```

- `jalnetra prepare data/raw data/scenes`: stacks HH + HV files into one dated 2-band GeoTIFF per pass
- `jalnetra inspect data/scenes/*.tif`: shows value range: dB, linear, or DN?

EOS-04 MRS L2B (checked on the 2025 Warangal scenes) stores **uint16 DN**:
`dB = 20·log10(DN) − K`, with K = `Calibration_Constant_Gamma0` in each product's `BAND_META.txt`
(68.233–68.244 dB across the season). `config/warangal.toml` already sets `mode = "dn"`, `dn_offset_db = 68.24`,
`res = 18`.

**Use one viewing geometry per run.** Ascending/descending (`_A_`/`_D_`) and left/right look (`_L`/`_R`) see
slopes and shorelines differently. Put one geometry (e.g. all `_D_R` files) in its own folder and run on that.

### 3. Lake outlines (optional, recommended)

```bash
jalnetra lakes -c config/warangal.toml
```

- `jalnetra lakes -c config/warangal.toml`: OpenStreetMap lakes/tanks/reservoirs in the bbox -> data/lakes.geojson

Look the file over at geojson.io (delete wrong ones, draw missing tanks). `[lakes].outlines` points at it; a
missing file just switches the feature off. Official Full Tank Level polygons are better than OSM if you can get them.

### 4. Run and view

```bash
jalnetra run -c config/warangal.toml --scenes data/scenes_DR --out outputs_DR -v
jalnetra serve --out outputs_DR --port 8010
```

`-v` now works before or after the command. If port 8000 is taken, use another (`--port 8010`). The server
re-reads the output folder on every request, so after a new run just refresh the browser; restart only to point
it at a different folder.

Outputs: `timeseries.csv` (tank × date), `tanks.geojson`, `floods.geojson`, `scenes.csv` (threshold used per pass),
`masks/*.tif` (1 water, 0 dry, **255 no radar data**), `water_frequency.tif`, `quicklooks/*.png`, and with
outlines: `lakes.geojson` (flag, peak cover, contrast) and `lakes_timeseries.csv`.

### 5. Checking a spot you don't trust

```bash
python scripts/diag_point.py 17.990 79.580 --scenes data/scenes_DR --out outputs_DR --radius-m 60
python scripts/chip.py 17.990 79.580 --km 3 --scenes data/scenes_DR --out outputs_DR
```

`diag_point.py` prints HH/HV per frame and date at a point, the threshold used, and what the pipeline decided.
`chip.py` draws a radar picture of the area per date with detected water outlined. Compare it with a clear
Sentinel-2 image of the nearest date (Copernicus Browser, *False color*: dark navy = open water, red = plants).

**Strongly recommended:** supply real tank outlines (Full Tank Level polygons) via `[tanks].polygons`. Sources to
check: Telangana irrigation dept / Mission Kakatiya tank inventory, Bhuvan water-body layers, or digitise from
OSM. With outlines, fill % means "% of FTL", and expansion beyond FTL is a real overflow/flood.

---

## Benchmark (synthetic, honest reading)

Settings were tuned on season seed 7 and checked on **held-out season seed 11**. Water metrics are means over
13 dates. v0.2 added three weedy "rough" urban lakes to the simulator (open water ≈ −14 dB, half the bed under
weeds), so the simulated world, and every number below, differs from the v0.1 README.

| Method | IoU s7 | IoU s11 | Wind-roughened water recall s11 | Rough-lake water recall s7 / s11 | Weed pixels called water |
|---|---|---|---|---|---|
| A raw + global Otsu | 0.049 | 0.040 | 0.96 | 1.00 / 1.00 | 0.78 / 0.80 |
| C Lee + split-based | 0.623 | 0.561 | 0.01 | 0.12 / 0.19 | 0 |
| F + Quegan, hysteresis, dark-land rejection | 0.785 | 0.691 | 0.26 | 0.10 / 0.00 | 0 |
| G full pipeline (+ dual-pol) | 0.789 | 0.696 | 0.67 | 0.10 / 0.00 | 0 |
| **H G + lake outlines (v0.2)** | **0.800** | **0.743** | **0.79** | **0.31 / 0.75** | **0** |

Held-out season (s11), full pipeline:
- Flood IoU 0.90 (precision 0.999)
- 31/40 tanks found; tank fill error ≈ 7.5% of bed area
- Outline flags: rough lakes caught as `ok`; 11 of 40 tank outlines `partly_full`, 0 tanks wrongly `check_optical`

![ablation](docs/ablation.png)

**How to read it:**
- Global Otsu "finds" everything (recall ≈ 1) because it calls most of the map water. It is useless.
- The contrast rule only adds water where the lake is clearly darker than its surroundings. In seed 11 all three
  rough lakes sit beside the bright city and are caught. In seed 7 two of them sit in dark wet soil
  (land ≈ −11 dB vs water −14 dB): only 3 dB apart, so the rule correctly adds nothing and the lake gets a flag.
  It never called weeds water in either season.
- H costs about 1 point of precision in seed 7 (edge pixels inside tank outlines).

**What this does not prove:** real-world accuracy. The simulator uses textbook C-band values. Known negatives:
- Quegan filtering alone *lowered* IoU. It cleans dark land too, so false alarms only drop once dark-land rejection is added.
- The wind "dip" rule caught ~1 of 9 events and added false flags, so it is **off by default**.
- In seed 11 the flood detector raises ~98 ha of small false floods on early-season dates (same result with the
  v0.1 code on the same scenes): patches that were darker early in the season than on the driest reference date.

Full reports: `docs/BENCHMARK_seed7.md`, `docs/BENCHMARK_seed11_heldout.md`.

---

## Checking the results (v0.3)

```bash
jalnetra worldcover -c config/warangal.toml
jalnetra tag-floods --out outputs_DR9
jalnetra optical -c config/warangal.toml --out outputs_DR9
open outputs_DR9/validation/VALIDATION.md
```

- `jalnetra worldcover -c config/warangal.toml`: once: ESA WorldCover onto the grid
- `jalnetra tag-floods --out outputs_DR9`: floods vs water on cropland (paddy)
- `jalnetra optical -c config/warangal.toml --out outputs_DR9`: radar vs Sentinel-2 on clear days

**Optical check (`jalnetra optical`).** For every radar date it finds Sentinel-2 L2A scenes within ±7 days
(Earth Search STAC, public, no login) and keeps only clear pixels from Sentinel-2's own scene classification.
It picks the clearest day and calls a pixel water if NDWI > 0. Then it compares that with the radar mask on pixels
clear in both, over the whole area and per lake. Outputs in `validation/`:
- `validation.csv` (IoU, precision, recall, areas per date)
- `lakes_validation.csv` (radar ha vs optical ha per lake and date)
- `VALIDATION.md`
- `pictures/` (NDWI next to radar water, per lake)

The dashboard shows the matching optical number in each lake's card.

What it can and cannot show:
- Both sensors see only open water, so a weed-covered lake is missed by both.
- A gap of several days during a refill or flood causes real disagreement that is neither map's fault.
- Monsoon dates often have no clear Sentinel-2 day at all. That is why radar is used in the first place, and the report says so per date.

**Paddy vs flood (`jalnetra tag-floods`).** With a pre-monsoon reference date, fields flooded on purpose for
transplanting look like new water. Each flood polygon gets its share of WorldCover classes and a `kind`:
- `flood`: built-up, grass, scrub, bare ground or trees
- `cropland_water`: ≥ 50 % cropland, most likely paddy
- `permanent_water`: mapped water or wetland

The dashboard colours them differently and counts only `flood` in "flood ha". WorldCover is a 2021 map. Cropland
water can still be a real crop flood, so treat the label as "probably paddy", not proof.

---

## Results on real data (Warangal, 2025 monsoon, 9 EOS-04 passes)

From `jalnetra optical` and `tag-floods` on `outputs_DR9` (v0.3.1). Sentinel-2 had a clear-enough day within
±7 days for 5 of the 9 radar dates. The other 4 were clouded out, which is the reason to use radar at all. On all
5 matched dates, NDWI and Sentinel-2's own water class agreed within 40%, so none was dropped as unreliable.

| Radar date | Sentinel-2 date | Clear | Radar ha | Optical ha | IoU | Precision | Recall |
|---|---|---|---|---|---|---|---|
| 13 Jun | 6 Jun | 99% | 1967 | 966 | 0.42 | 0.44 | 0.90 |
| 17 Jul | 13 Jul | 47% | 1333 | 759 | 0.49 | 0.52 | 0.91 |
| 20 Aug | 25 Aug | 71% | 1584 | 1307 | 0.58 | 0.67 | 0.81 |
| 23 Sep | 29 Sep | 80% | 972 | 881 | **0.70** | 0.79 | 0.87 |
| 27 Oct | 3 Nov | 43% | 910 | 1155 | 0.51 | 0.76 | 0.60 |

Precision is the share of radar water that optical also sees. Recall is the share of optical water that radar also sees.

**Per lake** (102 lake-dates with the outline ≥ 80% clear in both): radar vs optical area R² = **0.95**, mean
absolute error **6.0 ha**, and radar reads about **12% higher** on the median lake.

**Where radar and optical disagree** (from the land-cover breakdown in `VALIDATION.md`):
- **Radar finds most of the optical water** (recall 0.81–0.91 on four of five dates). Its error is calling too
  much, not too little.
- **Dry season (13 Jun): about 1000 ha extra.** 445 ha of it sits inside lakes mapped as water in 2021, i.e. drying
  tank beds whose wet mud and silt look radar-dark. Another 379 ha is cropland and 222 ha grass (smooth bare
  fields before the rains).
- **20 Aug: 340 ha extra on cropland.** This is paddy just after transplanting: radar sees water between the young
  plants, optical sees green leaves. Neither is wrong.
- **27 Oct:** optical shows 106 ha of "water" on built-up land, with only 43% of the area clear. These are
  optical errors (cloud shadows), not radar misses.
- **Bhadrakali** (20 Aug radar vs 25 Aug optical): radar 17.9 ha, optical open water 32.7 ha. Radar catches about
  half of the open water in this weedy lake. In June both agree it was nearly empty: 2.0 vs 4.7 ha.

**Floods:** of 203 "new water" polygons, 176 are on cropland (most likely paddy), 6 on mapped water or wetland,
and **21** on other land. Those 21 are the real flood candidates.

**Bug found by this check:** v0.3 decided the Sentinel-2 brightness offset from the median NIR of water pixels.
Turbid July inflow fooled it, and 17 Jul read IoU 0.24. v0.3.1 decides from the darkest clear pixels, and the
same date reads 0.49 (lake R² 0.87 → 0.95).

What these numbers do not cover: weed-covered water (both sensors miss it), and the up-to-7-day date gaps.

---

## Case study: Bhadrakali Lake, Hanamkonda (2025 monsoon, real EOS-04)

The first real run (5 descending passes, 17 Jul – 23 Sep 2025) found no water in Bhadrakali Lake, a large lake
in the middle of the study area. The checks, in order:

1. **Coverage:** 100% on every pass. Not a frame gap.
2. **Backscatter** in the lake: HH −9 to −11 dB, HV −15 to −19 dB on every date. Open lakes nearby read
   −16 to −19 / −22 to −24; land −6 / −14. The lake did not look like calm water.
3. **Sentinel-2:**
   - 6 Jun 2025: the bed was mostly mud and weeds with a few pools. The lake had been drained in Nov 2024
     for desilting (Telangana Today, 8 Nov 2024).
   - 29 Sep and 4 Oct 2025: the north half was open water, the south half under weeds.
   - Dec 2026: mostly open water.
4. **Radar picture** (`scripts/chip.py`): a faint dark patch over the north half that darkens through the
   season. It reads about −13 to −15 dB, so it was visible but sat right on the global −13 dB cut, and speckle broke
   it into scattered pixels that were cleaned away.

Conclusion: the radar did see the refilling, but only weakly. A single threshold for the whole map cannot catch
a partly weedy, partly open urban lake. v0.2 adds the per-lake contrast rule and the `check_optical` flag for
exactly this case.

**With 9 dates (13 Jun – 27 Oct 2025, through the API), v0.2 tracks the refill.** In the north half
(17.9945 N, 79.58 E):

| Date | HH dB | HV dB | Pipeline water fraction |
|---|---|---|---|
| 13 Jun | −8.9 | −18.7 | 0.00 |
| 6 Sep | −15.0 | −23.3 | 0.85 |
| 10 Oct | −15.9 | −24.5 | 0.93 |

- Over the whole lake, radar water rose from about 2 ha (June) to 23 ha (October), at most 19% of the 125 ha outline.
- The rest of the bed stayed between land and water on every date (weeds).
- The July–early August detections (42–58% of the north half) rely on the cross-pol rescue rule inside the lake
  bed. They are the least certain part.
- `jalnetra optical` gives the matching Sentinel-2 open-water area on the clear dates. That number, not a visual
  impression, is the check.

---

## Results v0.4 on real data: Sentinel-1 and Cyclone Montha

**Sentinel-1 coverage.** Orbit 92: 15 dates (4 Jun – 7 Nov 2025), full coverage of the box. Orbit 165: 14 dates
(9 Jun – 12 Nov), 83 % of the box (the east edge is outside its swath; 10 lakes there read `no_radar`).

**EOS-04 vs Sentinel-1** (`compare-sensors`, both orbits, dates within 3 days):

| | value |
|---|---|
| date pairs | 9, median IoU 0.65 |
| lake-date pairs (≥ 80 % of outline seen by both) | 537 |
| mean \|lake cover difference\| | 0.09 (9 % of the outline) |
| bias | Sentinel-1 sees 6 % more of the outline |
| lake patterns (65 lakes) | 53 agree, 6 Sentinel-1 higher, 5 unstable, 1 EOS-04 higher |
| lake series | 36 dates combined (EOS-04 alone: 9) |

Two different C-band radars (HH vs VV, different sensors and processing) give the same lake areas within about
9 % of the outline. The lake-area R² is 0.99, but it mixes 2 ha and 295 ha lakes, so quote the 9 %.

**Cyclone Montha** (Sentinel-1 orbit 92, 26 Oct → 1 Nov, ~06:00 IST, about two days after the peak), against a
no-event pair 14 Oct → 26 Oct:

| | event | no event |
|---|---|---|
| new open water outside lakes (ha) | **174.8** | 14.6 |
| built-up brightening (ha) | 132.5 | 61.9 |
| news-reported colonies with a flood sign within 150 m (27 geocoded) | 0.52 | 0.15 |
| random built-up points with a flood sign within 150 m (300) | 0.38 | 0.17 |

What this shows:
- **Rural flooding: clearly seen.** 12× more new open water than on a quiet pair, most of it on cropland
  (55 cropland polygons, 16 on non-crop land). Matches the reports of flooded paddy and cotton.
- **Urban flooding: weak evidence only.** Reported colonies hit more often than random built-up points (0.52 vs
  0.38), and they rose more from the quiet pair (+0.37 vs +0.21), but the difference is not significant
  (one-sided Fisher p = 0.12, n = 27). All 14 hits were built-up brightening; no reported colony had new open
  water within 150 m (nearest 0.5–3.6 km). Expected: by 1 Nov streets were draining, and flooded streets brighten
  rather than darken. Honest claim: *the radar captured Montha's agricultural flooding; urban street flooding two
  days after the peak is not reliably detected.*
- **Breached tanks: barely visible.** Bhadrakali cover 0.285 → 0.304; only 2 lakes rose by > 0.10. The tanks were
  already near full on 26 Oct, and breach water ran out through the colonies instead of staying in the beds.
- Geocoding found 27 of 51 places (one point per colony name). Two names that got the same point are now dropped
  automatically.

**Flood reference.** On Sentinel-1 the total water area barely changes over the season (2730–3540 ha on orbit 92),
so the "driest" scene is close to arbitrary (3 Aug on orbit 92, 3 Jul on orbit 165). This matters little for the
season flood maps (non-crop flood area ≤ 6 ha on any date), but set `[flood].reference_date` if you need a fixed
baseline.

---

## Independent desk check (human labels, 2025-09-23 radar vs 2025-09-29 Sentinel-2)

100 random points from the 23 Sep EOS-04 water map, stratified (radar water 40 / dry within 300 m of water 40 / dry
farther away 20), labelled blind by the author from Sentinel-2 true-colour chips (94 labelled, 6 unsure).

| | all labelled points (n = 94) | after dropping Sentinel-2 cloud/shadow pixels (n = 67) |
|---|---|---|
| radar water that is water or weeds (user's accuracy) | **0.69** [0.54–0.85] | 0.50 [0.21–0.80], only 12 water points left |
| radar water that is open water | 0.31 | 0.25 |
| near-shore "dry" that is water or weeds | 8 of 38 | 7 of 36 |
| far "dry" labelled water | 2 of 20 | 1 of 19 |
| water area / producer's accuracy | not determinable | not determinable |

How to read it:
- **About half to two-thirds of radar "water" is water or weeds; about a third is dry land.** The automatic
  Sentinel-2 check gave the same picture (precision 0.67). Many radar-water pixels are weedy water, not open water,
  which fits the Bhadrakali case.
- **Some water near shorelines is missed** (roughly 1 in 5 near-shore "dry" points were water or weeds).
- **Total water area and producer's accuracy cannot be estimated from this sample.** The far-dry stratum covers
  82 % of the map, so each of its 20 points stands for about 3,200 ha. One or two "water" labels there (possibly
  dark fields or cloud shadows) swing the estimate between ~1,000 and ~19,000 ha. A real estimate needs a few
  hundred far-dry points.
- **The 29 Sep Sentinel-2 image is a weak reference.** Its cloud/shadow mask removed 27 points, 24 of them in the
  radar-water stratum, mostly ones labelled water or weeds. Either clouds sat over the lakes, or Sentinel-2's scene
  classification confused dark water with cloud shadow (a known weakness). So the masked column is not neutral
  either; both columns are shown.
- These are desk labels from 10 m imagery, not a field survey.

Files: `outputs_DR9/validation/reference_20250923_points.csv` (every point, its label, stratum, radar answer,
cloud flag) and `REFERENCE_20250923.md`.

---

## v0.4: second radar, a real flood, fill/volume, independent check

Everything below runs on your Mac (the data hosts need internet). The command blocks contain no comments, so
they paste safely into zsh (zsh treats `#` as an argument unless `setopt interactivecomments` is on).

**0. Install and test** (expect `36 passed`):
```bash
cd ~/projects/jalnetra && source .venv/bin/activate
pip install -e ".[api,dev]"
pytest -q
```

**1. Sentinel-1** onto the same 18 m grid (Microsoft Planetary Computer, public, no login). `--dry-run` lists
orbits, dates and coverage and downloads nothing. Orbit 92 covers the whole box on 15 days. Orbit 165 only covers
part of it, so it needs `--min-cover` (the uncovered part becomes no data):
```bash
jalnetra s1 --dry-run
jalnetra s1 -v
jalnetra run -c config/warangal_s1.toml --scenes data/s1_o092 --out outputs_S1_o092 -v
jalnetra optical -c config/warangal_s1.toml --out outputs_S1_o092
jalnetra s1 -v --orbit 165 --min-cover 0.6
jalnetra run -c config/warangal_s1.toml --scenes data/s1_o165 --out outputs_S1_o165 -v
```

**2. EOS-04 vs Sentinel-1** and the merged lake series (`outputs_DR9/sensors/`: SENSORS.md,
sensor_lake_patterns.csv, lakes_combined.csv/.png):
```bash
jalnetra compare-sensors --a outputs_DR9 --b outputs_S1_o092 outputs_S1_o165
```

**3. Cyclone Montha** (rain 29–30 Oct 2025; Gopalapuram, Waddepally, Ooracheruvu, Bhadrakali breached or
overflowed). `geocode` fills lat/lon in `config/montha_reports.csv`: check them on a map. `--baseline` runs the
same test on a pair with no event (14 Oct → 26 Oct) to show the false-alarm level. Output:
`outputs_events/event_*/EVENT.md`, event.png, event.geojson, reports_check.csv, lakes_event.csv.
```bash
jalnetra geocode
jalnetra event --scenes data/s1_o092 --pre 2025-10-26 --post 2025-11-01 --baseline 2025-10-14,2025-10-26
```

**4. Independent accuracy check** (30–40 min of labelling at your desk). Label every point in the page, press
Save CSV, then:
```bash
jalnetra sample --out outputs_DR9 --date 2025-09-23
open outputs_DR9/validation/reference_20250923.html
jalnetra accuracy --out outputs_DR9 --date 2025-09-23 --labels ~/Downloads/labels_20250923.csv
```

**5. Volume**, only if you have tank capacities (fill % is always added):
```bash
jalnetra volume --out outputs_DR9 --capacities data/tank_capacity.csv
```

**Sentinel-1.** Planetary Computer `sentinel-1-rtc` (terrain-corrected gamma0, 10 m) is read straight onto the
EOS-04 grid, averaged in linear power. Over the Warangal box, Jun–Nov 2025 has 15 full-cover days on relative orbit
92; orbit 165 (14 days) misses part of the box (both descending), against 9 EOS-04 D_R dates. Use one orbit per run. The thresholds are
the EOS-04 ones: both radars are C-band, but VV is not HH, so run `jalnetra optical` on the Sentinel-1 output
before trusting it.

**Radar vs radar.** EOS-04 dates are paired with the nearest Sentinel-1 date within 3 days. Per pair: IoU on
pixels both saw. Per lake: cover difference, and a pattern over all pairs: `agree`, `a_higher`/`b_higher`
(a consistent sensor or polarisation effect) or `unstable` (date-specific: wind on one pass, a fast level
change, a small lake). A lake that is low in **both** radars while Sentinel-2 sees open water is the
weeds/vegetation case, not wind: wind does not blow on every pass for weeks.

**Flood event.** Same-orbit pair around the event. Signs: *new water* (water after, not before, ≥ 3 dB darker,
outside lake outlines, tagged with WorldCover), *built-up brightening* (≥ 3 dB brighter on WorldCover built-up
pixels: water in streets makes a wall–water corner reflector), and *lake rise* per tank. Each news-reported place
(one geocoded point) is a hit if a sign lies within 150 m. The same test on 300 random built-up points gives the
chance rate; the report gives both rates and a one-sided Fisher test. Limits: one point per colony name; reports
are incomplete; Sentinel-1 flew on 31 Oct and 1 Nov (~06:00 IST), 1–2 days after the peak, while water was
receding; brightening is a weak sign. Sources are in `config/montha_sources.md`.

**Fill % and volume.** `fill_pct` = water area ÷ outline (full-tank) area. Volume needs capacity from records
(Irrigation & CAD Dept / Mission Kakatiya tank data): CSV with `lake_id` or `name` and `capacity_mcm` or
`capacity_mcft`. Then V = V_full·(A/A_full)^b, b = 1.5 (cone-shaped bed), reported with a range for b = 1.2–1.8.
No capacity → no volume. Nothing is guessed.

**Independent check (replaces the field visit).** Points are drawn at random from one date's water map,
stratified: radar water / dry within 300 m of water / dry far away. The labelling page shows them in random
order with a Sentinel-2 true-colour chip from the matched clear day (crosshair = the 18 m radar pixel), plus a
Google Maps pin and a Copernicus Browser link. The radar answer is hidden. You mark water / weeds / dry / unsure.
`accuracy` gives overall, user's and producer's accuracy and the water area with 95 % intervals (stratified
estimators, Olofsson et al. 2014; bootstrap for producer's accuracy and area), once counting weeds as dry and once
as water. It is an independent human check on dated imagery, not a field survey: water under dense weeds can look
like land in a 10 m image too. If someone can visit a tank later, GPS-tracked shorelines on a pass date are still
the strongest evidence.

---

## Public website (v0.5): for farmers, officials and reviewers

`jalnetra serve` is a tool for you. The public page is for everyone else: no install, no jargon, three languages.

```bash
jalnetra -v name-tanks --out outputs_DR9
jalnetra site --out outputs_DR9 --event outputs_events/event_20251026_20251101/summary.json --author "Parth Mishra, NIT Warangal"
open docs/index.html
```

`name-tanks` makes one OpenStreetMap request and names every tank after the lake it sits in or the nearest
village, plus the nearest town, using OSM's Telugu (`name:te`) and Hindi (`name:hi`) names where mappers added
them (otherwise the English name; nothing is machine-translated). `site` writes one self-contained
`docs/index.html` with the data embedded.

Three views:

| View | For | What it shows |
|---|---|---|
| **My tank** (default) | farmers, villagers | search a village or lake, or use your location → one card: how full (in plain words and acres), filling or falling, how sure, flooding within 2 km, the season as bars |
| **Map & data** | officials, NGOs | map with date slider, flood layers, sortable table, CSV download for one date or the whole season |
| **How it works** | judges, reviewers | method in 4 steps, accuracy numbers read from the run's own reports (optical, second radar, cyclone, hand labels), limits, credits |

What counts as a water body on the public page: every mapped lake (fill = water ÷ mapped outline, the closest
thing to a Full Tank Level available) plus every radar tank that is not inside a mapped lake (fill = water ÷ the
most water seen this season, and the card says so). This avoids the trap where a radar tank inside a weedy lake
reads "84 % full" while the lake itself is 15 % open water.

**Map tiles.** By default the map uses OpenStreetMap's tiles: they work on GitHub Pages and on
`http://localhost`, but are refused when the file is opened straight from disk. Preview with
`python3 -m http.server -d docs 8000` and open `http://localhost:8000`. For CARTO's cleaner basemap, get a free
key at carto.com/basemaps/apikey (no account; free up to 5M tiles a month for non-commercial use) and add
`--carto-key YOUR_KEY` to `jalnetra site`.

**Put it online (free, GitHub Pages):** commit `docs/index.html` and `docs/.nojekyll`, push, then on GitHub:
Settings → Pages → Source: *Deploy from a branch* → Branch `main`, folder `/docs` → Save. After a minute the page
is at `https://<user>.github.io/<repo>/`. Rebuild and push again after a new run.

Telugu and Hindi texts were written for plain readers but not yet checked by a native Telugu reviewer; fixes
are welcome as GitHub issues.

## Any area, in the cloud (v0.6): Google Earth Engine app

`gee/jalnetra_app.js` is a complete Earth Engine app (English, Telugu, Hindi). Paste it into the Earth Engine
Code Editor, run it, publish it as an app, and link it from the website with `jalnetra site --app-url ...`.
Free for non-commercial use (Community tier). Step-by-step setup, publishing and the optional EOS-04 upload
(`jalnetra gee-pack`) are in [gee/README.md](gee/README.md).

Why Earth Engine: the alternatives checked in Dec 2026 do not work for free. Hugging Face Spaces now
runs only static pages on the free plan, GitHub's terms rule out Actions as part of a serverless app, and
Oracle's free VM was halved and needs a card. Earth Engine also already holds Sentinel-1, so no data moves.

**Hosting.** The website is static, so GitHub Pages is the right home: free, always on, served from a CDN.
Render's free web service was considered and rejected for this project: 512 MB RAM and 0.1 CPU are too small
for the raster pipeline, it sleeps after 15 minutes idle (about a minute to wake), and its disk is wiped on
every restart. The heavy work runs in Earth Engine instead.

**Run it yourself.** The website's *How it works* page tells visitors how: register free on Bhoonidhi (the same
login works for the API), clone this repo, copy `config/warangal.toml` with their own `bbox` and dates, then
`search → download → prepare → run → name-tanks → site`. Bhoonidhi allows 20 logins per hour per network and the
API downloads only scenes marked online; without an account, `jalnetra s1` uses Sentinel-1 with no login.

Why only Sentinel-1 for everyone: EOS-04 is not in Earth Engine and needs a personal Bhoonidhi login. The
owner can upload derived EOS-04 water masks for processed areas (ask NRSC before sharing them publicly).

## Known limitations

- **Weedy, algae-covered or shallow rough lakes** read only a few dB darker than land. Without an outline they are
  missed; with one they are caught only where the surrounding land is clearly brighter. Otherwise the lake gets
  `check_optical` and needs an optical image. The water count (e.g. 121 bodies on the 2025 Warangal run) is a
  lower bound for this reason.

- **Dry-season over-detection.** Smooth dry silt in drying tank beds and bare pre-monsoon fields look as dark as
  water. On real data this added about 1000 ha on 13 Jun (precision 0.44). Within the monsoon, precision is 0.5–0.8.
  A fix would need a second cue (e.g. a coherence or texture measure); thresholds alone cannot separate them.
- Flooded **vegetation and urban** areas get *brighter*, not darker (double bounce). `jalnetra event` flags built-up
  brightening as a hint only; it is not a validated urban flood map.
- Small tanks (< ~2 ha ≈ 60 pixels at 18 m) are noisy. EOS-04 MRS is ~18 m resolution.
- Revisit: one EOS-04 pass every few weeks over a site. Sentinel-1 (v0.4) adds dates, but its run uses
  thresholds tuned on EOS-04 HH; check it with `jalnetra optical` before relying on it.
- The flood event check depends on geocoded colony names (one point each) and on news reports, which are
  incomplete. Treat its hit rate as evidence, not as an accuracy figure.
- Reference for floods is the driest scene. With a pre-monsoon scene in the stack, paddy fields flooded for
  transplanting become "new water". `tag-floods` separates most of them with land cover, not all.
- No terrain (HAND) mask yet. CartoDEM 30 m is on Bhoonidhi (`CartoSat-1_PAN_CartoDEM_30m`) and is the next step.

## Roadmap

HAND/slope mask from CartoDEM · InSAR coherence for urban floods and dry-silt rejection · alerts when a tank crosses a
fill level · NISAR L-band (collections already on Bhoonidhi) · ML only if field checks demand it.

## Layout

```
jalnetra/
  io.py          read/warp/calibrate GeoTIFFs, common grid
  speckle.py     Lee, Quegan multi-temporal, ENL
  water.py       Otsu, split-based + water-likeness test, hysteresis, dual-pol rescue
  tanks.py       tank beds, dark-land rejection, per-tank stats, vectorising
  flood.py       change-detection flood map, tank-expansion handling
  timeseries.py  partial-swath interpolation, optional wind-dip rule
  lakes.py       OSM outlines (Overpass), land-ring contrast rule, per-lake stats + confidence flag
  optical.py     Sentinel-2 L2A (Earth Search) NDWI water on clear days vs radar water
  landcover.py   ESA WorldCover onto the grid; flood polygons tagged flood / cropland_water / permanent_water
  sentinel1.py   Sentinel-1 RTC (Planetary Computer): search, orbit plan, token signing, read onto the grid
  sensors.py     EOS-04 vs Sentinel-1: date pairs, lake patterns, merged lake series
  event.py       flood event before/after, news-report check with random controls, geocoding
  volume.py      fill % and capacity-based volume with an exponent range
  reference.py   blind labelling sheet (Sentinel-2 chips) and stratified accuracy with 95 % CI
  pipeline.py    season run → outputs
  bhoonidhi.py   API client (token cache, STAC search, rate-limited download)
  prepare.py     HH/HV files → dated 2-band GeoTIFFs
  synthetic.py   simulated season with ground truth
  evaluate.py    metrics, benchmark, mask comparison
  api.py, web/   FastAPI + Leaflet dashboard, static HTML export
  names.py       tank and lake names from OpenStreetMap places (en / te / hi)
  public.py      public website builder (web/public.html): simple / map & data / how it works
  gee.py         pack EOS-04 water masks + named water bodies for the Earth Engine app
gee/jalnetra_app.js    Earth Engine app: any area, Sentinel-1, en/te/hi (setup: gee/README.md)
config/warangal.toml   real EOS-04 data: AOI and all tunable parameters, with explanations
config/warangal_s1.toml  Sentinel-1 on the same grid (linear gamma0)
config/montha_reports.csv, montha_sources.md   places reported flooded in Cyclone Montha, with sources
config/synthetic.toml  synthetic demo and benchmark only
scripts/               diag_point.py, chip.py: check one spot against the radar
tests/                 unit + end-to-end tests
```

## Data credits

- EOS-04 SAR: NRSC/ISRO, Bhoonidhi (Indian Space Policy 2023).
- Sentinel-2 L2A: contains modified Copernicus Sentinel data (2025), via Earth Search (Element 84) on AWS.
- Land cover: © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by
  ESA WorldCover consortium (CC-BY 4.0).
- Sentinel-1 RTC: contains modified Copernicus Sentinel data (2025), processed by Microsoft (Planetary Computer).
- Lake outlines, place names, basemap and geocoding (Nominatim): © OpenStreetMap contributors (ODbL).
- Earth Engine app: Copernicus Sentinel-1 GRD (ESA), JRC Global Surface Water (EC JRC/Google), MERIT Hydro,
  SRTM (NASA/USGS), ESA WorldCover; computed on Google Earth Engine.
- Cyclone Montha flood reports: Telangana Today, Deccan Chronicle, Hindusthan Samachar, Hyderabad Mail,
  Hyderabad News Hunt, Lokmat/IANS (see config/montha_sources.md).
