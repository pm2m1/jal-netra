"""v0.2: known lake outlines, contrast rule, confidence flags, point API, OSM parsing."""
import json

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.transform import from_origin
from shapely.geometry import Point, mapping

from jalnetra import lakes
from jalnetra.config import load_config

RNG = np.random.default_rng(1)


def test_osm_parsing_ways_relations_and_filters():
    sq = lambda x0, y0, d: [{"lon": x0, "lat": y0}, {"lon": x0 + d, "lat": y0}, {"lon": x0 + d, "lat": y0 + d},
                            {"lon": x0, "lat": y0 + d}, {"lon": x0, "lat": y0}]
    data = {"elements": [
        {"type": "way", "id": 1, "tags": {"natural": "water", "name": "Big Tank"}, "geometry": sq(79.5, 17.9, 0.01)},
        {"type": "way", "id": 2, "tags": {"natural": "water", "water": "river"}, "geometry": sq(79.6, 17.9, 0.01)},
        {"type": "way", "id": 3, "tags": {"natural": "water"}, "geometry": sq(79.7, 17.9, 0.0001)},   # < 2 ha
        {"type": "way", "id": 4, "tags": {"natural": "water"}, "geometry": sq(79.55, 17.95, 0.005)[:3]},  # open way
        {"type": "relation", "id": 9, "tags": {"natural": "water", "name": "Ring Lake"}, "members": [
            {"type": "way", "ref": 10, "role": "outer", "geometry": sq(79.4, 17.8, 0.02)[:3]},
            {"type": "way", "ref": 11, "role": "outer", "geometry": sq(79.4, 17.8, 0.02)[2:]},
            {"type": "way", "ref": 12, "role": "inner", "geometry": sq(79.405, 17.805, 0.01)}]},
        {"type": "way", "id": 10, "tags": {"natural": "water"}, "geometry": sq(79.4, 17.8, 0.02)},   # member dup
    ]}
    feats = lakes.osm_to_features(data, min_area_ha=2.0)
    names = [f["properties"]["name"] for f in feats]
    assert names == ["Ring Lake", "Big Tank"]                  # largest first, river/tiny/open/dup gone
    ring = feats[0]
    assert ring["geometry"]["type"] == "Polygon" and len(ring["geometry"]["coordinates"]) == 2   # has a hole
    assert 300 < ring["properties"]["area_ha"] < 400           # 0.02 deg square minus 0.01 deg hole
    assert feats[0]["properties"]["id"] == "L001"
    assert "relation/9" == ring["properties"]["osm_id"]


def test_fetch_uses_overpass_with_bbox():
    seen = {}

    class FakeResp:
        def raise_for_status(self):
            pass

        def json(self):
            return {"elements": []}

    class FakeClient:
        def post(self, url, data):
            seen["url"], seen["q"] = url, data["data"]
            return FakeResp()

    fc = lakes.fetch_osm_lakes([79.45, 17.88, 79.75, 18.10], client=FakeClient())
    assert fc == {"type": "FeatureCollection", "features": []}
    assert "17.88,79.45,18.1,79.75" in seen["q"] and "natural" in seen["q"]


def test_contrast_rule_catches_rough_lake_not_weeds():
    h = w = 120
    lab = np.zeros((h, w), np.int32)
    yy, xx = np.mgrid[0:h, 0:w]
    lake = np.hypot(yy - 60, xx - 60) < 30
    lab[lake] = 1
    co = np.full((h, w), -6.0)                    # bright urban land around (like Hanamkonda)
    open_w = lake & (xx < 60)
    weeds = lake & (xx >= 60)
    co[open_w], co[weeds] = -14.0, -10.0
    co += RNG.normal(0, 0.6, co.shape)
    ring = lakes.rings(lab, 3, 15)
    assert ring[lake].max() == 0 and (ring == 1).sum() > 500
    m, ref = lakes.contrast_water(co, lab, ring, contrast_db=6, max_db=-12)
    assert abs(ref[1] + 6) < 0.3
    assert m[open_w].mean() > 0.95 and m[weeds].mean() < 0.02 and not m[~lake].any()
    st = lakes.lake_stats(lab, m, np.ones_like(m), co, ref, 400.0)[1]
    assert 0.4 < st["cover"] < 0.6 and st["rest_gap_db"] > 3
    assert lakes.flag(st["cover"], 1.0, 0.5, st["rest_gap_db"])[0] == "check_optical"
    # Same lake in dark soil: -14 dB is not clearly darker than -11 dB land -> nothing added.
    co2 = np.where(lake, co, -11.0 + RNG.normal(0, 0.6, co.shape))
    m2, _ = lakes.contrast_water(co2, lab, ring, contrast_db=6, max_db=-12)
    assert m2.sum() == 0


def test_flags():
    assert lakes.flag(0.8, 1.0, 0.5, 0.0)[0] == "ok"
    assert lakes.flag(0.3, 1.0, 0.5, 0.5)[0] == "partly_full"
    assert lakes.flag(0.3, 1.0, 0.5, 4.0)[0] == "check_optical"
    assert lakes.flag(0.9, 0.2, 0.5, 0.0)[0] == "no_radar"


def _season(tmp_path, n=5, h=160, w=160):
    """Urban land at -6 dB with a weedy rough lake (open half -14 dB) and a clean tank."""
    transform = from_origin(780000, 1990000, 20, 20)
    yy, xx = np.mgrid[0:h, 0:w]
    rough = np.hypot(yy - 50, xx - 50) < 25
    open_w = rough & (xx < 50)
    tank = np.hypot(yy - 115, xx - 115) < 18
    d = tmp_path / "scenes"
    d.mkdir()
    for i in range(n):
        co = np.full((h, w), -6.0)
        cr = np.full((h, w), -13.0)
        co[rough], cr[rough] = -10.0, -16.0       # weeds
        co[open_w], cr[open_w] = -14.0, -20.0     # rough open water
        co[tank], cr[tank] = -21.0, -27.0
        g = RNG.gamma(4, 0.25, (2, h, w))
        data = 10 * np.log10(np.stack([10 ** (co / 10), 10 ** (cr / 10)]) * g)
        if i == 2:
            data[:, :, 120:] = np.nan                # partial swath
        with rasterio.open(d / f"S_2025080{i + 1}.tif", "w", driver="GTiff", height=h, width=w, count=2,
                           dtype="float32", crs="EPSG:32644", transform=transform, nodata=np.nan) as dst:
            dst.write(data.astype("float32"))
    to_wgs = Transformer.from_crs("EPSG:32644", "EPSG:4326", always_xy=True).transform

    def circle(cy, cx, r):
        x, y = transform @ (cx, cy)
        g = Point(x, y).buffer(r * 20)
        from jalnetra.tanks import shp_transform
        return mapping(shp_transform(to_wgs, g))

    fc = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": circle(50, 50, 25), "properties": {"name": "Weedy Lake"}},
        {"type": "Feature", "geometry": circle(115, 115, 18), "properties": {"name": "Clean Tank"}}]}
    (tmp_path / "lakes.geojson").write_text(json.dumps(fc))
    return d, open_w, transform, to_wgs


def test_pipeline_with_outlines_and_point_api(tmp_path):
    from jalnetra.api import load_outputs, point_info
    from jalnetra.pipeline import run
    scenes, open_w, transform, to_wgs = _season(tmp_path)
    cfg = load_config("config/warangal.toml")
    cfg["aoi"]["bbox"] = None
    cfg["calibration"]["mode"] = "db"
    cfg["tanks"]["min_area_ha"] = 1.0

    cfg["lakes"]["outlines"] = ""
    run(scenes, tmp_path / "plain", cfg, quicklooks=False)
    with rasterio.open(tmp_path / "plain" / "masks" / "water_20250801.tif") as src:
        plain = src.read(1) == 1
    cfg["lakes"]["outlines"] = str(tmp_path / "lakes.geojson")
    summary = run(scenes, tmp_path / "out", cfg, quicklooks=False)
    with rasterio.open(tmp_path / "out" / "masks" / "water_20250801.tif") as src:
        withl = src.read(1) == 1
    with rasterio.open(tmp_path / "out" / "masks" / "water_20250803.tif") as src:
        assert (src.read(1)[:, 125:] == 255).all()          # no-data strip kept as 255
    assert plain[open_w].mean() < 0.3 < 0.8 < withl[open_w].mean()

    lk = {f["properties"]["name"]: f["properties"] for f in load_outputs(tmp_path / "out")["lakes"]["features"]}
    assert lk["Weedy Lake"]["flag"] == "check_optical"
    assert lk["Clean Tank"]["flag"] == "ok"
    assert summary["lakes"] == {"check_optical": 1, "ok": 1}
    assert (tmp_path / "out" / "lakes_timeseries.csv").exists()

    # Point API: inside open water / outside the grid / in the no-data strip on date 3.
    x, y = transform @ (35, 50)
    lon, lat = to_wgs(x, y)
    p = point_info(tmp_path / "out", lat, lon)
    assert p["in_grid"] and p["covered"] == 5 and p["water_dates"] >= 4
    assert point_info(tmp_path / "out", 10.0, 70.0)["in_grid"] is False
    x, y = transform @ (140, 20)
    lon, lat = to_wgs(x, y)
    p = point_info(tmp_path / "out", lat, lon)
    assert p["covered"] == 4 and p["dates"][2]["state"] == "no_data"


def test_cli_verbose_before_or_after_subcommand():
    import logging

    import pytest

    from jalnetra.cli import main
    for argv in (["run", "-v"], ["-v", "run"], ["run"]):
        logging.getLogger().handlers.clear()
        with pytest.raises(FileNotFoundError):      # parsing succeeded; run then finds no scenes
            main(argv + ["--scenes", "/nonexistent", "--out", "/tmp/x", "-c", "config/synthetic.toml"])
        want = logging.WARNING if argv == ["run"] else logging.INFO
        assert logging.getLogger().level == want, argv


def test_configs_load():
    real = load_config("config/warangal.toml")
    syn = load_config("config/synthetic.toml")
    assert real["calibration"]["mode"] == "dn" and abs(real["calibration"]["dn_offset_db"] - 68.24) < 1e-6
    assert real["tanks"]["water_median_max_db"] == -14.0 and real["grid"]["res"] == 18.0
    assert syn["calibration"]["mode"] == "auto" and syn["lakes"]["outlines"] == ""
    assert isinstance(pd, object)
