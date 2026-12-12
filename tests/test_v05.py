"""v0.5: tank names from OpenStreetMap (en/te/hi) and the public website."""
import json
import re
import shutil
import subprocess

import pytest
from shapely.geometry import mapping, shape

from jalnetra import names, public
from jalnetra.cli import main
from jalnetra.config import load_config
from test_lakes import _season


def _overpass(lake_center, far_point):
    return {"elements": [
        {"type": "way", "id": 11, "tags": {"name": "Weedy Lake", "name:te": "కలుపు చెరువు", "name:hi": "खरपतवार झील",
                                            "natural": "water"}, "center": lake_center},
        {"type": "node", "id": 1, "lat": far_point[1], "lon": far_point[0],
         "tags": {"place": "village", "name": "Rangampet", "name:te": "రంగంపేట"}},
        {"type": "node", "id": 2, "lat": far_point[1] + 0.05, "lon": far_point[0] + 0.05,
         "tags": {"place": "town", "name": "Hanamkonda", "name:hi": "हनमकोंडा"}},
        {"type": "node", "id": 3, "lat": 0, "lon": 0, "tags": {"place": "village"}},        # no name: ignored
    ]}


@pytest.fixture(scope="module")
def run_out(tmp_path_factory):
    from jalnetra.pipeline import run
    tmp = tmp_path_factory.mktemp("v05")
    scenes, _, _, _ = _season(tmp)
    cfg = load_config("config/warangal.toml")
    cfg["aoi"]["bbox"] = None
    cfg["calibration"]["mode"] = "db"
    cfg["tanks"]["min_area_ha"] = 1.0
    cfg["lakes"]["outlines"] = str(tmp / "lakes.geojson")
    run(scenes, tmp / "out", cfg, quicklooks=False)
    lakes = json.loads((tmp / "out" / "lakes.geojson").read_text())
    # give the weedy lake an OSM id so names can be matched by id
    for f in lakes["features"]:
        if f["properties"]["name"] == "Weedy Lake":
            f["properties"]["osm_id"] = "way/11"
    (tmp / "out" / "lakes.geojson").write_text(json.dumps(lakes))
    weedy = next(f for f in lakes["features"] if f["properties"]["name"] == "Weedy Lake")
    c = shape(weedy["geometry"]).centroid
    (tmp / "osm.json").write_text(json.dumps(_overpass({"lat": c.y, "lon": c.x}, (c.x + 0.02, c.y)), ensure_ascii=False))
    names.name_tanks(tmp / "out", overpass_json=tmp / "osm.json")          # independent of test order
    return tmp / "out"


def test_overpass_query_and_parse():
    q = names.overpass_query([79.45, 17.88, 79.75, 18.10])
    assert "out tags center" in q and 'node["place"~' in q and "(17.85000,79.42000,18.13000,79.78000)" in q
    places, water = names.parse_overpass(_overpass({"lat": 1, "lon": 2}, (79.5, 18.0)))
    assert len(places) == 2 and water["way/11"]["te"] == "కలుపు చెరువు"
    village = next(p for p in places if p["kind"] == "village")
    assert village["names"] == {"en": "Rangampet", "te": "రంగంపేట", "hi": "Rangampet"}   # no name:hi -> English


def test_name_tanks_lake_village_and_town(run_out):
    tanks = json.loads((run_out / "tanks.geojson").read_text())
    lakes = json.loads((run_out / "lakes.geojson").read_text())
    weedy = next(f for f in lakes["features"] if f["properties"]["name"] == "Weedy Lake")
    c = shape(weedy["geometry"]).centroid
    far = max(tanks["features"], key=lambda f: shape(f["geometry"]).centroid.distance(c))
    fc = shape(far["geometry"]).centroid

    class Client:
        def post(self, url, data):
            assert "overpass" in url and "place" in data["data"]
            return type("R", (), {"raise_for_status": lambda s: None,
                                  "json": lambda s: _overpass({"lat": c.y, "lon": c.x}, (fc.x, fc.y))})()

    dest = names.name_tanks(run_out, client=Client())
    d = json.loads(dest.read_text())
    assert (run_out / "osm_places.json").exists() and d["source"].startswith("OpenStreetMap")
    in_weedy = [v for v in d["tanks"].values() if v["lake_id"] == weedy["properties"]["id"]]
    assert in_weedy and in_weedy[0]["lake"]["hi"] == "खरपतवार झील"
    assert all(v["place"]["en"] == "Rangampet" for v in d["tanks"].values())
    assert all(v["town"]["en"] == "Hanamkonda" for v in d["tanks"].values())
    assert d["tanks"][far["properties"]["id"]]["place_km"] < 0.5
    assert d["lakes"][weedy["properties"]["id"]]["lake"]["te"] == "కలుపు చెరువు"
    # reusing the saved reply gives the same answer without the network
    again = names.name_tanks(run_out, overpass_json=run_out / "osm_places.json")
    assert json.loads(again.read_text())["tanks"] == d["tanks"]


def test_public_site_data_and_page(run_out, tmp_path):
    (run_out / "validation").mkdir(exist_ok=True)
    (run_out / "validation" / "summary.json").write_text(json.dumps({"lake_r2": 0.95, "lake_dates_used": 10,
                                                                    "lake_mae_ha": 5.0, "secret": 1}))
    ev = tmp_path / "event.json"
    ev.write_text(json.dumps({"pre": "2025-10-26", "post": "2025-11-01", "new_water_ha": 174.8,
                              "baseline": {"new_water_ha": 14.6}}))
    info = public.build_site(run_out, tmp_path / "docs" / "index.html", event=ev, author="Tester")
    html = (tmp_path / "docs" / "index.html").read_text(encoding="utf-8")
    assert (tmp_path / "docs" / ".nojekyll").exists()
    blob = re.search(r"window\.JALNETRA = (.*?);</script>", html, re.S).group(1)
    data = json.loads(blob)
    m = data["meta"]
    assert m["author"] == "Tester" and len(m["dates"]) == 5 and m["has_names"]
    lakes = {e["id"]: e for e in data["entries"] if e["type"] == "lake"}
    tanks = [e for e in data["entries"] if e["type"] == "tank"]
    assert all(e["basis"] == "outline" for e in lakes.values()) and all(e["basis"] == "season" for e in tanks)
    weedy = next(e for e in lakes.values() if e["flag"] == "check_optical")
    assert weedy["name"]["te"] == "కలుపు చెరువు" and weedy["tanks"]          # radar tank linked to the lake
    linked = [e for e in tanks if e["lake"]]
    assert linked and all(e["lake"] in lakes for e in linked)
    assert info["water_bodies_public"] == len(data["entries"]) - len(linked) - sum(e["kind"] == "river" for e in tanks if not e["lake"])
    # lake fill = radar cover of the outline, aligned to the dates
    import pandas as pd
    ls = pd.read_csv(run_out / "lakes_timeseries.csv")
    row = ls[(ls.lake_id == weedy["id"]) & (ls.date == m["dates"][0])].iloc[0]
    assert weedy["fill"][0] == pytest.approx(row.cover, abs=1e-3)
    assert all(len(e["fill"]) == len(m["dates"]) == len(e["q"]) for e in data["entries"])
    # evidence comes from the run's own reports, filtered to known fields
    assert data["evidence"]["optical"] == {"lake_dates_used": 10, "lake_r2": 0.95, "lake_mae_ha": 5.0}
    assert data["evidence"]["event"]["baseline"]["new_water_ha"] == 14.6
    assert "</script" not in blob and set(data["geoms"]) == {e["id"] for e in data["entries"]}
    for lang in ("te", "hi"):
        assert f"{lang}: {{" in html                                       # all three languages ship


def test_public_page_javascript_parses(run_out, tmp_path):
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    public.build_site(run_out, tmp_path / "index.html")
    html = (tmp_path / "index.html").read_text(encoding="utf-8")
    js = re.findall(r"<script>(.*?)</script>", html, re.S)[-1]
    (tmp_path / "page.js").write_text(js, encoding="utf-8")
    r = subprocess.run([node, "--check", str(tmp_path / "page.js")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_site_without_names_still_builds(run_out, tmp_path):
    shutil.copytree(run_out, tmp_path / "o")
    (tmp_path / "o" / "tank_names.json").unlink(missing_ok=True)
    data = public.build_data(tmp_path / "o")
    assert not data["meta"]["has_names"] and all(e["near"] is None for e in data["entries"])


def test_cli_v05_commands_parse(run_out, tmp_path, capsys):
    main(["site", "--out", str(run_out), "--dest", str(tmp_path / "s" / "index.html"), "--author", "A"])
    out = capsys.readouterr().out
    assert '"water_bodies_public"' in out and (tmp_path / "s" / "index.html").exists()
    with pytest.raises(SystemExit):
        main(["name-tanks"])                                               # --out is required
