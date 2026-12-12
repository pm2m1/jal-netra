"""v0.6: Earth Engine app (any area) and packing EOS-04 water masks + names for it."""
import csv
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import rasterio
from shapely import wkt

from jalnetra import gee, public
from jalnetra.cli import main
from test_v05 import run_out  # noqa: F401  (module fixture: pipeline run with outlines + names)

APP = Path(__file__).resolve().parents[1] / "gee" / "jalnetra_app.js"


def test_gee_pack_masks_names_and_dates(run_out, tmp_path):
    info = gee.gee_pack(run_out, tmp_path / "up")
    masks = sorted((run_out / "masks").glob("water_*.tif"))
    assert info["bands"] == len(masks) == 5
    with rasterio.open(tmp_path / "up" / "eos04_water.tif") as src:
        assert src.count == 5 and src.dtypes[0] == "uint8" and src.nodata == 255
        assert src.descriptions[0] == "water_2025-08-01"
        assert src.tags()["dates"].split(",")[0] == "2025-08-01"
        a = src.read()
        with rasterio.open(masks[2]) as m:
            assert (a[2] == m.read(1)).all()                      # band 3 = date 3, unchanged
    assert set(int(v) for v in set(a.ravel().tolist())) <= {0, 1, 255}
    line = (tmp_path / "up" / "eos04_dates.js").read_text()
    assert line.startswith("var EOS04_DATES = [") and '"2025-08-05"' in line
    rows = list(csv.DictReader((tmp_path / "up" / "water_bodies.csv").open(encoding="utf-8")))
    assert rows and rows[0]["type"] == "lake"                     # lakes first
    weedy = next(r for r in rows if r["name_en"] == "Weedy Lake")
    assert weedy["name_te"] == "కలుపు చెరువు" and weedy["flag"] == "check_optical"
    assert all(wkt.loads(r["geometry"]).is_valid for r in rows)
    assert any(r["type"] == "tank" and r["name_en"] in ("Weedy Lake", "Clean Tank") for r in rows)   # tank in a lake
    near = {"en": "Rangampet", "te": "రంగంపేట", "hi": "Rangampet"}
    lab = gee._label({"type": "tank", "name": None, "near": near})
    assert lab == {"en": "Tank near Rangampet", "te": "రంగంపేట దగ్గర చెరువు", "hi": "Rangampet के पास तालाब"}
    assert gee._label({"type": "tank", "name": None, "near": None}) is None


def test_gee_pack_needs_masks(tmp_path):
    with pytest.raises(FileNotFoundError):
        gee.pack_masks(tmp_path, tmp_path / "x.tif")


def test_site_links_to_app(run_out, tmp_path):
    public.build_site(run_out, tmp_path / "index.html", app_url="https://example.users.earthengine.app/view/jalnetra")
    html = (tmp_path / "index.html").read_text(encoding="utf-8")
    data = json.loads(re.search(r"window\.JALNETRA = (.*?);</script>", html, re.S).group(1))
    assert data["meta"]["app_url"].endswith("/view/jalnetra") and 'id="applink"' in html


def test_earth_engine_app_is_valid_and_ships_without_private_paths():
    src = APP.read_text(encoding="utf-8")
    assert "var EOS04_ASSET = '';" in src and "var NAMES_ASSET = '';" in src      # owner fills these in
    assert "MAX_SIDE_KM = 30" in src and "COPERNICUS/S1_GRD" in src
    for lang in ("en", "te", "hi"):
        assert re.search(rf"\n  {lang}: {{", src)
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    r = subprocess.run([node, "--check", str(APP)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_cli_gee_pack(run_out, tmp_path, capsys):
    main(["gee-pack", "--out", str(run_out), "--dest", str(tmp_path / "g")])
    assert "paste_into_app" in capsys.readouterr().out and (tmp_path / "g" / "eos04_water.tif").exists()


def test_site_ignores_placeholder_app_url(run_out, tmp_path):
    data = public.build_data(run_out, app_url="PASTE-APP-LINK")
    assert data["meta"]["app_url"] == ""


def test_overpass_falls_back_to_mirror_and_to_saved_reply(run_out, tmp_path, monkeypatch):
    import time
    from jalnetra import names
    monkeypatch.setattr(time, "sleep", lambda s: None)
    calls = []

    class Flaky:
        def post(self, url, data):
            calls.append(url)
            if "overpass-api.de" in url:
                raise RuntimeError("502 Bad Gateway")
            return type("R", (), {"raise_for_status": lambda s: None, "json": lambda s: {"elements": []}})()

    assert names.fetch([79.4, 17.9, 79.7, 18.1], client=Flaky()) == {"elements": []}
    assert calls[:2] == [names.MIRRORS[0]] * 2 and "kumi" in calls[2]

    class Down:
        def post(self, url, data):
            raise RuntimeError("504")

    shutil.copytree(run_out, tmp_path / "o")
    saved = json.loads((tmp_path / "o" / "osm_places.json").read_text()) if (tmp_path / "o" / "osm_places.json").exists() else None
    if saved is None:                                     # fixture used a local file; save one like a real run would
        (tmp_path / "o" / "osm_places.json").write_text(json.dumps({"elements": []}))
    dest = names.name_tanks(tmp_path / "o", client=Down())              # all servers down -> reuse saved reply
    assert dest.exists()
    (tmp_path / "o" / "osm_places.json").unlink()
    with pytest.raises(RuntimeError):
        names.name_tanks(tmp_path / "o", client=Down())


def test_basemap_key_is_optional(run_out, tmp_path):
    assert public.build_data(run_out)["meta"]["carto_key"] == ""
    public.build_site(run_out, tmp_path / "i.html", carto_key="abc123")
    html = (tmp_path / "i.html").read_text(encoding="utf-8")
    assert '"carto_key":"abc123"' in html and "tile.openstreetmap.org" in html      # OSM stays as the fallback
