# Jalnetra on Google Earth Engine: analyse any area, nothing to download

The website (`docs/index.html`) shows the curated Warangal run. This app lets **anyone** draw an area
(up to 30 × 30 km) anywhere, pick a monsoon (2017 onwards), and get tank fill and flood signs in
1–3 minutes. Google's cloud reads the Sentinel-1 radar and does the computing; the user's phone or
laptop downloads nothing but the result.

Cost: free for non-commercial use (Earth Engine *Community tier*: 150 compute-hours per month per
project; when used up, the app gets slower but keeps working).

## 1. One-time setup (10 minutes)

1. Go to https://code.earthengine.google.com and sign in with your Google account.
2. When asked, **register a Cloud project for non-commercial use** (choose *Unpaid usage* → *Academia &
   research*, and the **Community** tier; no billing account is needed for it). Name it e.g. `jalnetra-app`.
3. In the Code Editor: **Scripts → NEW → File**, name it `jalnetra_app`, paste the whole of
   `gee/jalnetra_app.js`, press **Save**, then **Run**.
4. In the left panel: press **Warangal demo** (or **Draw a rectangle**), then **Analyse this area**.
   If the Console (right) shows a red error, send a screenshot of it: this app was written and
   syntax-checked but could not be run outside your Earth Engine account.

## 2. Publish it as a public app

1. In the Code Editor: **Apps** (top bar) → **NEW APP**.
2. App name `jalnetra`, project `jalnetra-app`, source: *Current contents of editor*.
3. Press **Publish**. Earth Engine shows the public link (it looks like
   `https://<project>.projects.earthengine.app/view/jalnetra`). Anyone can open it, no sign-in.
4. Link it from the website and push:

```bash
jalnetra site --out outputs_DR9 --event outputs_events/event_20251026_20251101/summary.json --author "Parth Mishra, NIT Warangal" --app-url "PASTE-APP-LINK-HERE"
git add docs/index.html
git commit -m "Link the any-area Earth Engine app"
git push
```

After any change to the script: **Apps → (pencil) → Update** to republish.

## 3. Optional: add your EOS-04 (ISRO) results for Warangal

EOS-04 is not in Earth Engine's catalogue and needs your own Bhoonidhi login, so the public cannot
trigger EOS-04 downloads. What you *can* do is upload **your derived water masks** (not the raw radar
images) so the app shows EOS-04 next to Sentinel-1 for the area you processed, plus real lake names.

```bash
jalnetra gee-pack --out outputs_DR9 --dest gee_upload
```

Then in the Code Editor, **Assets → NEW**:

1. **Image upload (GeoTIFF)** → `gee_upload/eos04_water.tif`, asset ID `jalnetra/eos04_water`,
   *Masking mode*: no-data value `255`. Upload.
2. **Table upload (CSV)** → `gee_upload/water_bodies.csv`, asset ID `jalnetra/water_bodies`.
   Under *Advanced*: geometry column `geometry`, CRS `EPSG:4326`. Upload.
3. Wait until both tasks finish (**Tasks** tab), then for each asset: **Share** → tick
   *Anyone can read* (published apps can only read shared assets).
4. At the top of the script, fill in:

```js
var EOS04_ASSET = 'projects/jalnetra-app/assets/jalnetra/eos04_water';
var EOS04_DATES = [...];   // paste the line from gee_upload/eos04_dates.js
var NAMES_ASSET = 'projects/jalnetra-app/assets/jalnetra/water_bodies';
```

Save, Run, then **Apps → Update**.

**Before making EOS-04-derived masks public**, ask NRSC. Bhoonidhi EOS-04 MRS data is open to all
users, but redistribution terms are restrictive and derived products are a grey area. A short email to
`data@nrsc.gov.in` settles it; until they reply, keep the EOS-04 asset unshared (the app then simply
uses Sentinel-1 only for everyone else, and both for you).

## How the app works

| Step | What happens |
|---|---|
| Passes | Sentinel-1 GRD (IW, VV+VH) over the area and dates; the orbit track with the most full-cover passes is used (≥ 90 % cover, else ≥ 60 %) |
| Water | 30 m speckle smoothing, Otsu threshold on VV dB for each pass, clamped to −24…−14 dB |
| Terrain | water allowed only where height above nearest drainage < 15 m and slope < 8° (MERIT Hydro, SRTM), or where JRC saw water > 50 % of the time |
| Water bodies | wet on ≥ 25 % of passes, or inside JRC's maximum water extent; ≥ 2 ha; up to 250 per area |
| Fill | water seen ÷ full extent of the water body, for each pass (needs ≥ 50 % of it seen) |
| Floods | new water vs the driest pass, outside known water; on cropland (ESA WorldCover) shown separately as likely paddy |
| Output | map layers per date, total water chart, top 15 water bodies, card with season chart (Sentinel-1 and, where uploaded, EOS-04), CSV of every number |

Differences from the Python pipeline: a single Otsu threshold per pass (not split-based), no per-lake
contrast rule and no OSM outlines (JRC extent instead), names only where `water_bodies` was uploaded.
Expect the same broad pattern, not identical numbers.
