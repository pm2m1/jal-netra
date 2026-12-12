"""v0.3: Sentinel-2 check of radar water, and land-cover tagging of floods (all offline)."""
import json

import httpx
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.transform import from_origin
from shapely.geometry import Point, box, mapping

from jalnetra import landcover, optical
from jalnetra.tanks import shp_transform

CRS = "EPSG:32644"
X0, Y0 = 780000, 1990000
GRID_TR = from_origin(X0, Y0, 18, 18)
H = W = 100
TO_WGS = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True).transform


def _write(path, arr, tr, crs=CRS, nodata=None, dtype=None):
    with rasterio.open(path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                       dtype=dtype or arr.dtype, crs=crs, transform=tr, nodata=nodata) as dst:
        dst.write(arr, 1)


def _outputs(tmp_path):
    out = tmp_path / "out"
    (out / "masks").mkdir(parents=True)
    yy, xx = np.mgrid[0:H, 0:W]
    lake = np.hypot(yy - 50, xx - 50) < 20
    m = lake.astype(np.uint8)
    m[:5, :] = 255                                   # radar no-data strip
    _write(out / "masks" / "water_20251004.tif", m, GRID_TR, nodata=255)
    g = shp_transform(TO_WGS, Point(*(GRID_TR @ (50, 50))).buffer(20 * 18))
    (out / "lakes.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": mapping(g), "properties": {"id": "L001", "name": "Test Lake"}}]}))
    return out


def _s2(tmp_path, offset: int):
    """One clear day (2025-10-06) and one cloudy day (2025-10-03), 10 m bands."""
    tr = from_origin(X0, Y0, 10, 10)
    n = 180
    yy, xx = np.mgrid[0:n, 0:n]
    cy = cx = 90                                     # same centre as the radar lake
    water = np.hypot(yy - cy, xx - cx) < 32          # optical lake a bit smaller (32*10 m < 20*18 m)
    green = np.where(water, 500, 800).astype("uint16") + offset
    nir = np.where(water, 200, 3000).astype("uint16") + offset
    scl = np.where(water, 6, 4).astype("uint8")
    scl[:20, :] = 9                                   # a cloud band
    d = tmp_path / "s2"
    d.mkdir()
    items = []
    for day, cloudy in (("2025-10-06", False), ("2025-10-03", True)):
        sd = d / day
        sd.mkdir()
        _write(sd / "B03.tif", green, tr, nodata=0)
        _write(sd / "B08.tif", nir, tr, nodata=0)
        _write(sd / "SCL.tif", np.full_like(scl, 9) if cloudy else scl, tr, nodata=0)
        items.append({"id": f"S2_{day}", "properties": {"datetime": f"{day}T05:24:00Z",
                                                        "earthsearch:boa_offset_applied": True,
                                                        "s2:processing_baseline": "05.11"},
                      "assets": {"green": {"href": str(sd / "B03.tif")}, "nir": {"href": str(sd / "B08.tif")},
                                 "scl": {"href": str(sd / "SCL.tif")}}})
    seen = {}

    def handler(req: httpx.Request):
        seen["body"] = json.loads(req.content)
        return httpx.Response(200, json={"features": items, "links": []})
    return httpx.Client(transport=httpx.MockTransport(handler)), seen


def test_optical_validation_end_to_end_with_offset(tmp_path):
    out = _outputs(tmp_path)
    client, seen = _s2(tmp_path, offset=1000)          # flag says applied, data says not: data wins
    s = optical.run_validation(out, days=7, client=client, pictures=4)
    assert seen["body"]["collections"] == ["sentinel-2-l2a"] and seen["body"]["datetime"].startswith("2025-09-27")
    v = pd.read_csv(out / "validation" / "validation.csv").iloc[0]
    assert v.s2_date == "2025-10-06" and v.gap_days == 2          # cloudy 10-03 not chosen
    assert "+1000 shift removed" in v.offset
    assert 0.6 < v.iou <= 1 and v.precision < v.recall           # radar lake drawn bigger than optical
    lk = pd.read_csv(out / "validation" / "lakes_validation.csv").iloc[0]
    assert lk.usable and lk.radar_ha > lk.optical_ha > 0 and abs(lk.optical_ha - lk.optical_scl_ha) < 3
    assert s["matched_dates"] == 1 and s["lake_dates_used"] == 1 and s["lake_bias_ha"] > 0
    assert (out / "validation" / "optical_water_20251006.tif").exists()
    assert list((out / "validation" / "pictures").glob("L001_*.png"))
    assert "Radar vs Sentinel-2" in (out / "validation" / "VALIDATION.md").read_text()


def test_optical_offset_absent(tmp_path):
    out = _outputs(tmp_path)
    client, _ = _s2(tmp_path, offset=0)
    optical.run_validation(out, client=client, pictures=0)
    v = pd.read_csv(out / "validation" / "validation.csv").iloc[0]
    assert "no shift" in v.offset and v.iou > 0.6


def test_optical_no_clear_day(tmp_path):
    out = _outputs(tmp_path)
    client, _ = _s2(tmp_path, offset=0)
    s = optical.run_validation(out, client=client, min_clear=0.99, pictures=0)
    v = pd.read_csv(out / "validation" / "validation.csv").iloc[0]
    assert pd.isna(v.s2_date) and "no Sentinel-2 day" in v.note and s["matched_dates"] == 0


def test_worldcover_tiles_and_fetch(tmp_path):
    assert landcover.worldcover_tiles([79.45, 17.88, 79.75, 18.10]) == ["N15E078", "N18E078"]
    assert landcover.worldcover_tiles([-1.0, -0.5, 0.5, 0.5]) == ["S03W003", "S03E000", "N00W003", "N00E000"]
    # Fake 3x3-degree tiles in EPSG:4326 for whatever tiles the test grid touches.
    grid = (rasterio.crs.CRS.from_user_input(CRS), GRID_TR, W, H)
    tiles = landcover.worldcover_tiles(landcover.grid_bbox_wgs84(grid))
    for k, tile in enumerate(tiles):
        lat = int(tile[1:3]) * (1 if tile[0] == "N" else -1)
        lon = int(tile[4:7]) * (1 if tile[3] == "E" else -1)
        _write(tmp_path / f"WC_{tile}.tif", np.full((300, 300), 40 if k % 2 == 0 else 50, np.uint8),
               from_origin(lon, lat + 3, 0.01, 0.01), crs="EPSG:4326", nodata=0)
    dest = landcover.fetch_worldcover(grid, tmp_path / "wc.tif", url=str(tmp_path / "WC_{tile}.tif"))
    with rasterio.open(dest) as src:
        a = src.read(1)
    assert set(np.unique(a)) <= {40, 50} and (a > 0).all()


def test_tag_floods_and_retag_outputs(tmp_path):
    out = tmp_path / "out"
    (out / "masks").mkdir(parents=True)
    _write(out / "masks" / "water_20250801.tif", np.zeros((H, W), np.uint8), GRID_TR, nodata=255)
    fm = np.zeros((H, W), np.uint8)
    fm[40:60, 10:30] = 1
    fm[40:60, 70:90] = 1
    _write(out / "masks" / "flood_20250801.tif", fm, GRID_TR)
    lc = np.full((H, W), 40, np.uint8)
    lc[:, 50:] = 50
    lc[0:10, 0:10] = 80
    _write(tmp_path / "wc.tif", lc, GRID_TR, nodata=0)

    def poly(c0, c1):
        x0, y1 = GRID_TR @ (c0, 40)
        x1, y0 = GRID_TR @ (c1, 60)
        return mapping(shp_transform(TO_WGS, box(x0, y0, x1, y1)))
    fc = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": poly(10, 30), "properties": {"date": "2025-08-01", "area_ha": 13.0}},
        {"type": "Feature", "geometry": poly(70, 90), "properties": {"date": "2025-08-01", "area_ha": 13.0}}]}
    (out / "floods.geojson").write_text(json.dumps(fc))
    pd.DataFrame([{"date": "2025-08-01", "flood_ha": 25.9}]).to_csv(out / "scenes.csv", index=False)
    counts = landcover.retag_outputs(out, tmp_path / "wc.tif")
    kinds = [f["properties"]["kind"] for f in json.loads((out / "floods.geojson").read_text())["features"]]
    assert kinds == ["cropland_water", "flood"] and counts == {"cropland_water": 1, "flood": 1}
    sc = pd.read_csv(out / "scenes.csv").iloc[0]
    assert abs(sc.flood_ha_noncrop - 400 * 18 * 18 / 1e4) < 0.2          # only the built-up block
    assert landcover.classify({"water": 0.3, "wetland": 0.3}, 0.5) == "permanent_water"


def test_cli_lists_new_commands():
    import subprocess
    import sys
    r = subprocess.run([sys.executable, "-m", "jalnetra.cli", "--help"], capture_output=True, text=True)
    for c in ("optical", "worldcover", "tag-floods"):
        assert c in r.stdout


def test_optical_flags_unreliable_reference_and_landcover_breakdown(tmp_path, monkeypatch):
    out = _outputs(tmp_path)
    client, _ = _s2(tmp_path, offset=0)
    # Turbid water: NIR above green inside the lake, but SCL still says water -> NDWI misses it.
    import rasterio as rio
    for p in (tmp_path / "s2").glob("2025-10-06/B08.tif"):
        with rio.open(p, "r+") as ds:
            a = ds.read(1)
            a[a == 200] = 900
            ds.write(a, 1)
    lc = np.full((H, W), 40, np.uint8)
    _write(tmp_path / "wc.tif", lc, GRID_TR, nodata=0)
    s = optical.run_validation(out, client=client, pictures=0, landcover=tmp_path / "wc.tif")
    v = pd.read_csv(out / "validation" / "validation.csv").iloc[0]
    assert v.reference == "ndwi_scl_disagree" and v.iou_scl > 0.6
    assert s["unreliable_optical_dates"] == ["2025-10-04"] and "median_iou" not in s
    assert v.radar_only_cropland_ha > 0
    assert "Where the maps disagree" in (out / "validation" / "VALIDATION.md").read_text()
