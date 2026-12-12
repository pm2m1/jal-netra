"""v0.4: Sentinel-1 download, radar-vs-radar comparison, flood event check, volume, reference labels."""
import json

import httpx
import numpy as np
import pandas as pd
import pytest
import rasterio
from pyproj import Transformer
from rasterio.transform import from_origin
from shapely.geometry import Point, box, mapping

from jalnetra import event, reference, sensors, sentinel1, volume
from jalnetra.config import load_config
from jalnetra.tanks import shp_transform

CRS = "EPSG:32644"
X0, Y0 = 780000, 1990000
TR = from_origin(X0, Y0, 18, 18)
H = W = 120
TO_WGS = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True).transform
RNG = np.random.default_rng(4)
YY, XX = np.mgrid[0:H, 0:W]
LAKE = np.hypot(YY - 40, XX - 40) < 18
FIELD = (YY > 80) & (YY < 100) & (XX > 20) & (XX < 50)          # cropland that floods
TOWN = (YY > 75) & (YY < 110) & (XX > 70) & (XX < 110)          # built-up
STREET = (YY > 85) & (YY < 95) & (XX > 80) & (XX < 95)          # flooded streets (brighter)


def _grid_bbox():
    x0, y1 = TR @ (0, 0)
    x1, y0 = TR @ (W, H)
    from rasterio.warp import transform_bounds
    return list(transform_bounds(CRS, "EPSG:4326", x0, y0, x1, y1))


def _lin(db):
    return (10 ** (db / 10)).astype("float32")


def _scene(lake_r=18, flood=False, street=False, seed=0):
    rng = np.random.default_rng(seed)
    co = np.full((H, W), -8.0)
    cr = np.full((H, W), -15.0)
    co[TOWN], cr[TOWN] = -4.0, -11.0
    lake = np.hypot(YY - 40, XX - 40) < lake_r
    co[lake], cr[lake] = -21.0, -27.0
    if flood:
        co[FIELD], cr[FIELD] = -20.0, -26.0
    if street:
        co[STREET] += 5.0
    g = rng.gamma(10, 0.1, (2, H, W))
    return np.stack([_lin(co), _lin(cr)]) * g


def _write_scene(path, data):
    with rasterio.open(path, "w", driver="GTiff", height=H, width=W, count=2, dtype="float32", crs=CRS,
                       transform=TR, nodata=0) as dst:
        dst.write(data.astype("float32"))


def _lakes_geojson(path):
    x, y = TR @ (40, 40)
    g = shp_transform(TO_WGS, Point(x, y).buffer(18 * 18))
    path.write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": mapping(g), "properties": {"name": "Bhadrakali Lake"}}]}))


def _cfg(tmp_path, linear=True):
    c = load_config("config/warangal_s1.toml")
    c["aoi"]["bbox"] = None
    c["calibration"]["mode"] = "linear" if linear else "db"
    c["tanks"]["min_area_ha"] = 1.0
    c["lakes"]["outlines"] = str(tmp_path / "lakes.geojson")
    c["flood"]["landcover"] = ""
    return c


# ----------------------------------------------------------------- Sentinel-1 ----

def _item(day, orbit, href_vv, href_vh, geom):
    return {"id": f"S1_{day}_{orbit}", "geometry": mapping(geom), "bbox": list(geom.bounds),
            "properties": {"datetime": f"{day}T00:30:00Z", "sat:relative_orbit": orbit, "platform": "sentinel-1a",
                           "sat:orbit_state": "descending", "s1:product_identifier": f"S1A_{day}"},
            "assets": {"vv": {"href": str(href_vv)}, "vh": {"href": str(href_vh)}}}


def test_s1_plan_sign_and_download(tmp_path):
    # Source COG-like files at 10 m, linear gamma0, nodata -32768 (as on Planetary Computer).
    src_tr = from_origin(X0, Y0, 10, 10)
    n = 220
    vv = np.full((n, n), 0.1, "float32")
    vv[:40, :] = -32768                                    # source no-data strip
    for name, arr in (("vv.tif", vv), ("vh.tif", vv * 0.1)):
        with rasterio.open(tmp_path / name, "w", driver="GTiff", height=n, width=n, count=1, dtype="float32",
                           crs=CRS, transform=src_tr, nodata=-32768) as dst:
            dst.write(np.where(arr == -32768, -32768, arr).astype("float32"), 1)
    bb = _grid_bbox()
    full, half = box(*bb).buffer(0.01), box(bb[0], bb[1], (bb[0] + bb[2]) / 2, bb[3])
    items = [_item("2025-10-26", 92, tmp_path / "vv.tif", tmp_path / "vh.tif", full),
             _item("2025-11-01", 92, tmp_path / "vv.tif", tmp_path / "vh.tif", full),
             _item("2025-10-31", 165, tmp_path / "vv.tif", tmp_path / "vh.tif", half)]

    def handler(req):
        if req.url.path.endswith("/search"):
            body = json.loads(req.content)
            assert body["collections"] == ["sentinel-1-rtc"]
            return httpx.Response(200, json={"features": items, "links": []})
        if "/token/" in req.url.path:
            return httpx.Response(200, json={"token": "sig=abc", "msft:expiry": "2099-01-01T00:00:00Z"})
        return httpx.Response(404)
    cl = httpx.Client(transport=httpx.MockTransport(handler))

    pl = sentinel1.plan(items, bb)
    assert pl["orbit"] == 92 and sorted(pl["days"]) == ["2025-10-26", "2025-11-01"]
    assert pl["orbits"][165]["full_cover_days"] == 0 and 0.4 < pl["orbits"][165]["max_cover"] < 0.6
    assert sorted(sentinel1.plan(items, bb, orbit=165, min_cover=0.4)["days"]) == ["2025-10-31"]

    s = sentinel1.Signer(client=cl)
    assert s("https://x.blob.core.windows.net/a/b.tif") == "https://x.blob.core.windows.net/a/b.tif?sig=abc"
    assert s(str(tmp_path / "vv.tif")) == str(tmp_path / "vv.tif")       # local files untouched

    grid = (rasterio.crs.CRS.from_user_input(CRS), TR, W, H)
    info = sentinel1.fetch(grid, "2025-10-20", "2025-11-05", tmp_path / "s1", client=cl, sign=s,
                           url="https://stac.test/api/stac/v1")
    assert info["orbit"] == 92 and len(info["files"]) == 2
    with rasterio.open(tmp_path / "s1" / "S1_20251101_o092.tif") as src:
        a = src.read()
        assert src.transform == TR and src.count == 2 and src.nodata == 0
        assert src.tags()["relative_orbit"] == "92"
    good = a[0][a[0] > 0]
    assert np.allclose(good, 0.1, atol=1e-4) and np.allclose(a[1][a[1] > 0], 0.01, atol=1e-5)
    assert (a[0][:20] == 0).all()                          # 40 x 10 m no-data -> ~22 rows at 18 m
    warn = sentinel1.fetch(grid, "2025-10-20", "2025-11-05", tmp_path / "s1b", orbit=165, client=cl, sign=s,
                           url="https://stac.test")
    assert warn["dates"] == [] and "--min-cover" in warn["warning"]
    mtime = (tmp_path / "s1" / "S1_20251101_o092.tif").stat().st_mtime
    sentinel1.fetch(grid, "2025-10-20", "2025-11-05", tmp_path / "s1", client=cl, sign=s, url="https://stac.test")
    assert (tmp_path / "s1" / "S1_20251101_o092.tif").stat().st_mtime == mtime     # skipped, not re-read


# ------------------------------------------------- S1 through the pipeline + sensors ----

def _season(d, days, radii, linear=True):
    d.mkdir()
    for i, (day, r) in enumerate(zip(days, radii)):
        data = _scene(lake_r=r, seed=i)
        if not linear:
            data = 10 * np.log10(data)
            data[~np.isfinite(data)] = np.nan
        _write_scene(d / f"S1_{day}_o092.tif" if linear else d / f"E_{day}.tif", data)


def test_s1_files_run_through_pipeline_and_compare_with_eos04(tmp_path):
    from jalnetra.pipeline import run
    _lakes_geojson(tmp_path / "lakes.geojson")
    radii = [8, 12, 16, 18]
    _season(tmp_path / "eos", ["20250801", "20250825", "20250918", "20251012"], radii, linear=False)
    _season(tmp_path / "s1", ["20250802", "20250826", "20250920", "20251014"], radii, linear=True)
    _season(tmp_path / "s1b", ["20250807", "20250831"], [10, 14], linear=True)
    run(tmp_path / "eos", tmp_path / "out_eos", _cfg(tmp_path, linear=False), quicklooks=False)
    s = run(tmp_path / "s1", tmp_path / "out_s1", _cfg(tmp_path), quicklooks=False)
    run(tmp_path / "s1b", tmp_path / "out_s1b", _cfg(tmp_path), quicklooks=False)
    assert s["scenes"] == 4 and s["volume"]["lakes"] == 1

    ts = pd.read_csv(tmp_path / "out_s1" / "lakes_timeseries.csv")
    assert "fill_pct" in ts and ts.fill_pct.iloc[-1] > 80 > ts.fill_pct.iloc[0]

    assert sensors.pair_dates(["20250801", "20250825"], ["20250802", "20250803", "20250830"], 3) == \
        [("20250801", "20250802", 1)]
    summ = sensors.compare_runs(tmp_path / "out_eos", [tmp_path / "out_s1", tmp_path / "out_s1b"], max_days=3)
    assert summ["pairs"] == 4 and summ["median_iou"] > 0.8
    assert summ["patterns"] == {"agree": 1}
    assert summ["dates_combined"] == 10                    # 4 EOS-04 + 4 + 2 Sentinel-1 dates
    sd = tmp_path / "out_eos" / "sensors"
    for f in ("sensor_pairs.csv", "sensor_lakes.csv", "lakes_combined.csv", "SENSORS.md", "lakes_combined.png"):
        assert (sd / f).exists(), f


def test_classify_lake_patterns():
    assert sensors.classify_lake([0.05, -0.1, 0.02]) == "agree"
    assert sensors.classify_lake([0.4, 0.3, 0.5]) == "a_higher"
    assert sensors.classify_lake([-0.4, -0.3, 0.1]) == "b_higher"
    assert sensors.classify_lake([0.5, -0.5, 0.4, -0.4]) == "unstable"
    assert sensors.classify_lake([]) == "no_pairs"


# ------------------------------------------------------------------ flood event ----

def test_flood_event_against_reports(tmp_path):
    _lakes_geojson(tmp_path / "lakes.geojson")
    d = tmp_path / "s1"
    d.mkdir()
    _write_scene(d / "S1_20251026_o092.tif", _scene(lake_r=12, seed=1))
    _write_scene(d / "S1_20251101_o092.tif", _scene(lake_r=18, flood=True, street=True, seed=2))
    lc = np.full((H, W), 40, np.uint8)                     # cropland
    lc[TOWN] = 50
    lc[LAKE] = 80
    with rasterio.open(tmp_path / "wc.tif", "w", driver="GTiff", height=H, width=W, count=1, dtype="uint8",
                       crs=CRS, transform=TR, nodata=0) as dst:
        dst.write(lc, 1)

    def ll(r, c):
        x, y = TR @ (c + 0.5, r + 0.5)
        lon, lat = TO_WGS(x, y)
        return lat, lon
    rows = [("Field Colony", *ll(90, 35)), ("Street Colony", *ll(90, 88)), ("Dry Colony", *ll(105, 105)),
            ("Far Away", 10.0, 70.0), ("No Coords", np.nan, np.nan), ("Twin A", *ll(60, 100)), ("Twin B", *ll(60, 100))]
    rep = pd.DataFrame([{"name": n, "kind": "colony", "area_hint": "Hanamkonda", "lat": la, "lon": lo}
                        for n, la, lo in rows] +
                       [{"name": "Bhadrakali Lake", "kind": "tank", "area_hint": "Warangal", "lat": np.nan, "lon": np.nan}])
    rep.to_csv(tmp_path / "reports.csv", index=False)

    cfg = _cfg(tmp_path)
    _write_scene(d / "S1_20251014_o092.tif", _scene(lake_r=12, seed=3))      # no-event pair 14 Oct -> 26 Oct
    s = event.run_event(d, "2025-10-26", "2025-11-01", cfg, tmp_path / "ev", reports=tmp_path / "reports.csv",
                        landcover=tmp_path / "wc.tif", buffer_m=60, controls=200,
                        baseline=["2025-10-14", "2025-10-26"])
    b = s["baseline"]
    assert b["new_water_ha"] < 0.1 * s["new_water_ha"] and b["urban_rise_ha"] < 0.2 * s["urban_rise_ha"]
    assert b["reported_hit_rate"] == 0.0 and b["control_hit_rate"] < s["reports"]["control_hit_rate"]
    field_ha = FIELD.sum() * 18 * 18 / 1e4
    assert 0.7 * field_ha < s["new_water_ha"] < 1.3 * field_ha
    assert s["new_water_kinds"] == {"cropland_water": 1}
    assert s["urban_rise_ha"] > 0.5 * STREET.sum() * 18 * 18 / 1e4
    assert s["lakes_rising"] == 1
    r = s["reports"]
    assert r["reported_points"] == 3 and r["not_geocoded"] == 1 and r["dropped_shared_points"] == 2
    chk = pd.read_csv(tmp_path / "ev" / "event_20251026_20251101" / "reports_check.csv").set_index("name")
    assert chk.loc["Field Colony", "hit_new_water"] and chk.loc["Street Colony", "hit_urban_rise"]
    assert not chk.loc["Dry Colony", "hit_any"]
    assert chk.loc["Far Away", "note"] == "outside grid"
    assert r["reported_hit_rate"] > r["control_hit_rate"]
    out = tmp_path / "ev" / "event_20251026_20251101"
    for f in ("EVENT.md", "event.png", "event.geojson", "lakes_event.csv", "new_water.tif", "urban_rise.tif"):
        assert (out / f).exists(), f


def test_geocode_fills_and_keeps_existing(tmp_path):
    pd.DataFrame([{"name": "Shivanagar", "area_hint": "Warangal", "lat": np.nan, "lon": np.nan, "geocode_note": ""},
                  {"name": "Known", "area_hint": "Warangal", "lat": 17.9, "lon": 79.5, "geocode_note": "hand"},
                  {"name": "Nowhere", "area_hint": "Warangal", "lat": np.nan, "lon": np.nan, "geocode_note": ""},
                  {"name": "Shiva Twin", "area_hint": "Warangal", "lat": 17.97, "lon": 79.59, "geocode_note": "hand"}]
                 ).to_csv(tmp_path / "r.csv", index=False)
    calls = []

    def handler(req):
        calls.append(req.url.params["q"])
        assert req.url.params["bounded"] == "1"
        if "Shivanagar" in req.url.params["q"]:
            return httpx.Response(200, json=[{"lat": "17.97", "lon": "79.59", "addresstype": "suburb",
                                              "display_name": "Shiva Nagar, Warangal"}])
        return httpx.Response(200, json=[])
    df = event.geocode_reports(tmp_path / "r.csv", [79.45, 17.88, 79.75, 18.1],
                               client=httpx.Client(transport=httpx.MockTransport(handler)), pause=0)
    assert df.loc[0, "lat"] == 17.97 and "suburb" in df.loc[0, "geocode_note"]
    assert df.loc[1, "geocode_note"] == "hand" and df.loc[2, "geocode_note"].startswith("not found")
    assert not any("Known" in q for q in calls)
    assert df.loc[0, "geocode_note"].startswith("SHARED POINT with Shiva Twin")
    assert df.loc[3, "geocode_note"].startswith("SHARED POINT with Shivanagar")


# ----------------------------------------------------------------------- volume ----

def test_volume_power_law_and_matching(tmp_path):
    ts = pd.DataFrame({"lake_id": ["L001", "L002", "L003"], "name": ["Bhadrakali Lake", "Waddepally", "x"],
                       "date": ["2025-10-01"] * 3, "cover": [0.25, 1.0, 0.5]})
    cap = pd.DataFrame({"lake_id": ["L001", None], "name": [None, "waddepally "], "capacity_mcft": [100.0, 50.0]})
    cap.to_csv(tmp_path / "cap.csv", index=False)
    out = volume.add_volume(ts, volume.load_capacities(tmp_path / "cap.csv"))
    v1 = 100 * volume.MCFT_TO_MCM
    assert out.fill_pct.tolist() == [25.0, 100.0, 50.0]
    assert abs(out.volume_mcm[0] - v1 * 0.25 ** 1.5) < 1e-4                 # 1/8 of capacity
    assert out.volume_mcm_low[0] < out.volume_mcm[0] < out.volume_mcm_high[0]
    assert abs(out.volume_mcm[1] - 50 * volume.MCFT_TO_MCM) < 1e-4          # full tank = capacity (name match)
    assert np.isnan(out.volume_mcm[2])                                      # unknown capacity -> no guess
    with pytest.raises(ValueError):
        pd.DataFrame({"name": ["a"]}).to_csv(tmp_path / "bad.csv", index=False)
        volume.load_capacities(tmp_path / "bad.csv")


# ------------------------------------------------------------- reference labels ----

def _mask_out(tmp_path):
    out = tmp_path / "out"
    (out / "masks").mkdir(parents=True)
    m = LAKE.astype(np.uint8)
    m[:4] = 255
    with rasterio.open(out / "masks" / "water_20250923.tif", "w", driver="GTiff", height=H, width=W, count=1,
                       dtype="uint8", crs=CRS, transform=TR, nodata=255) as dst:
        dst.write(m, 1)
    (out / "validation").mkdir()
    pd.DataFrame([{"radar_date": "2025-09-23", "s2_date": "2025-09-29"}]).to_csv(
        out / "validation" / "validation.csv", index=False)
    return out


def test_reference_sheet_is_blind_and_accuracy_estimates(tmp_path):
    out = _mask_out(tmp_path)

    def fake_rgb(grid, s2_date):
        assert s2_date == "2025-09-29"
        crs, tr, w, h = grid
        tr10 = from_origin(tr.c, tr.f, 10, 10)
        rgb = np.full((int(h * 1.8) + 1, int(w * 1.8) + 1, 3), 120, np.uint8)
        return rgb, tr10
    r = reference.make_sample(out, "2025-09-23", 30, 30, 20, rgb_reader=fake_rgb)
    assert r["points"] == 80 and r["chips"] and r["s2_date"] == "2025-09-29"
    page = (out / "validation" / "reference_20250923.html").read_text()
    assert "data:image/png;base64," in page and "copernicus" in page
    assert "dry_near" not in page and "radar\":" not in page                 # radar answer hidden
    key = pd.read_csv(r["key"])
    assert key.id.is_unique and set(key.stratum) == {"water", "dry_near", "dry_far"}
    assert (key[key.stratum == "water"].radar == 1).all() and (key[key.stratum != "water"].radar == 0).all()

    # Labels: radar is right everywhere except 6 near-shore dry points that are weeds.
    lab = key[["id"]].copy()
    lab["label"] = np.where(key.radar == 1, "water", "dry")
    near = key[key.stratum == "dry_near"].index[:6]
    lab.loc[near, "label"] = "weeds"
    lab.loc[key.index[-1], "label"] = "unsure"
    lab.to_csv(tmp_path / "labels.csv", index=False)
    acc = reference.accuracy(out, "20250923", tmp_path / "labels.csv", boot=300)
    assert acc["cloud_excluded"] is None                      # no optical_water file -> no mask
    # Sentinel-2 cloud mask: a cloudy point labelled wrongly is dropped, not counted.
    opt = np.zeros((H, W), np.uint8)
    p0 = key.iloc[0]
    opt[p0.row, p0.col] = 255
    with rasterio.open(out / "validation" / "optical_water_20250929.tif", "w", driver="GTiff", height=H, width=W,
                       count=1, dtype="uint8", crs=CRS, transform=TR, nodata=255) as dst:
        dst.write(opt, 1)
    lab2 = lab.copy()
    lab2.loc[0, "label"] = "dry" if p0.radar == 1 else "water"
    lab2.to_csv(tmp_path / "labels2.csv", index=False)
    acc2 = reference.accuracy(out, "20250923", tmp_path / "labels2.csv", boot=50)
    assert acc2["cloud_excluded"] == 1 and acc2["open_water"]["overall_accuracy"] == 1.0
    (out / "validation" / "optical_water_20250929.tif").unlink()
    assert (out / "validation" / "reference_20250923_points.csv").exists()
    ow, wet = acc["open_water"], acc["water_or_weeds"]
    assert acc["unsure"] == 1 and acc["labelled"] == 79
    assert ow["overall_accuracy"] == 1.0 and ow["users_accuracy_water"] == 1.0 and ow["producers_accuracy_water"] == 1.0
    assert abs(ow["estimated_water_ha"] - acc["mapped_water_ha"]) < 0.5
    assert wet["producers_accuracy_water"] < 0.9 and wet["estimated_water_ha"] > acc["mapped_water_ha"]
    lo, hi = wet["estimated_water_ha_ci95"]
    assert lo <= wet["estimated_water_ha"] <= hi
    assert (out / "validation" / "REFERENCE_20250923.md").exists()
    empty = key[["id"]].assign(label="", note="")
    empty.to_csv(tmp_path / "empty.csv", index=False)
    with pytest.raises(ValueError, match="none of the 80 points"):
        reference.accuracy(out, "20250923", tmp_path / "empty.csv", boot=10)
    with pytest.raises(ValueError):
        lab.loc[key.index[0], "label"] = "lake"
        lab.to_csv(tmp_path / "bad.csv", index=False)
        reference.accuracy(out, "20250923", tmp_path / "bad.csv", boot=10)


def test_new_cli_commands_parse():
    from jalnetra.cli import main
    for cmd in ("s1", "compare-sensors", "geocode", "event", "volume", "sample", "accuracy"):
        with pytest.raises(SystemExit) as e:
            main([cmd, "--help"])
        assert e.value.code == 0
    assert load_config("config/warangal_s1.toml")["calibration"]["mode"] == "linear"
    rep = pd.read_csv("config/montha_reports.csv")
    assert len(rep) >= 50 and set(rep.kind) >= {"colony", "tank"} and rep.name.is_unique


def test_gdal_http_allows_tiff_urls():
    # Planetary Computer blobs end in .tiff; with only ".tif" allowed GDAL refuses them without trying.
    from jalnetra.landcover import GDAL_HTTP
    assert ".tiff" in GDAL_HTTP["CPL_VSIL_CURL_ALLOWED_EXTENSIONS"].split(",")


def test_fixed_flood_reference_date(tmp_path):
    from jalnetra.pipeline import run
    _lakes_geojson(tmp_path / "lakes.geojson")
    _season(tmp_path / "s1", ["20250604", "20250616", "20250628"], [6, 18, 10], linear=True)
    cfg = _cfg(tmp_path)
    assert run(tmp_path / "s1", tmp_path / "o1", cfg, quicklooks=False)["reference_date"] == "2025-06-04"
    cfg["flood"]["reference_date"] = "2025-06-28"
    assert run(tmp_path / "s1", tmp_path / "o2", cfg, quicklooks=False)["reference_date"] == "2025-06-28"
    cfg["flood"]["reference_date"] = "2025-07-01"
    with pytest.raises(ValueError):
        run(tmp_path / "s1", tmp_path / "o3", cfg, quicklooks=False)
