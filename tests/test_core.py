import json

import httpx
import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.transform import from_origin

from jalnetra import speckle
from jalnetra.bhoonidhi import Bhoonidhi
from jalnetra.config import load_config
from jalnetra.io import date_from_name, guess_mode, to_db
from jalnetra.timeseries import correct, flag_wind_dips
from jalnetra.water import ashman_d, detect_water, split_threshold

RNG = np.random.default_rng(0)


def scene(water_frac=0.05, shape=(256, 256), looks=4, land_db=-8.0, water_db=-22.0):
    """Land with a square lake; multiplicative gamma speckle."""
    db = np.full(shape, land_db, np.float32)
    truth = np.zeros(shape, bool)
    side = int(np.sqrt(water_frac) * shape[0])
    truth[40:40 + side, 60:60 + side] = True
    db[truth] = water_db
    lin = 10 ** (db / 10) * RNG.gamma(looks, 1 / looks, shape)
    return (10 * np.log10(lin)).astype(np.float32), truth


def iou(a, b):
    return (a & b).sum() / max((a | b).sum(), 1)


def test_date_parsing():
    assert date_from_name("EOS04_MRS_20250728T053012.tif").strftime("%Y-%m-%d") == "2025-07-28"
    assert date_from_name("x_2025-08-03_y.tif").day == 3
    assert date_from_name("E04_05JUL2025_HH.tif").month == 7
    with pytest.raises(ValueError):
        date_from_name("nodate.tif")


def test_calibration_modes():
    lin = np.array([[0.01, 0.1], [1.0, 0.0]], np.float32)
    assert guess_mode(lin) == "linear"
    db = to_db(lin, "linear")
    assert np.isclose(db[0, 0], -20) and np.isnan(db[1, 1])
    assert guess_mode(db) == "db"
    dn = to_db(np.array([[100.0]]), "dn", dn_offset_db=60)
    assert np.isclose(dn[0, 0], -20)


def test_lee_reduces_speckle_and_keeps_mean():
    db, _ = scene(water_frac=0.0)
    f = speckle.lee(db, 7, 4)
    reg = (slice(100, 200), slice(100, 200))
    assert speckle.enl(f, reg) > 3 * speckle.enl(db, reg)
    m0 = speckle.db_to_lin(db[reg]).mean()
    m1 = speckle.db_to_lin(f[reg]).mean()
    assert abs(m1 / m0 - 1) < 0.05            # mean preserved in linear power


def test_quegan_improves_enl():
    stack = np.stack([scene(0.0)[0] for _ in range(8)])
    q = speckle.quegan(stack, 7)
    reg = (slice(100, 200), slice(100, 200))
    assert speckle.enl(q[3], reg) > 4 * speckle.enl(stack[3], reg)


def test_split_beats_global_otsu_when_water_is_rare():
    db, truth = scene(water_frac=0.01)
    db = speckle.lee(db, 7, 4)
    g = detect_water(db, method="otsu", hysteresis_db=0, dual_pol=False, min_area_px=5)
    s = detect_water(db, method="split", tile=32, hysteresis_db=1.5, dual_pol=False, min_area_px=5)
    assert iou(s.mask, truth) > 0.8
    assert iou(s.mask, truth) > iou(g.mask, truth)
    assert -20 < s.threshold_db < -10


def test_split_ignores_land_land_bimodality():
    # Two land covers (-7 and -12 dB) are bimodal but neither is water.
    db = np.full((256, 256), -7.0, np.float32)
    db[:, 128:] = -12.0
    db = 10 * np.log10(10 ** (db / 10) * RNG.gamma(30, 1 / 30, db.shape))
    t, n = split_threshold(db, tile=32)
    assert t is None and n == 0


def test_ashman():
    v = np.r_[RNG.normal(-22, 1, 500), RNG.normal(-8, 1, 500)]
    d, frac = ashman_d(v, -15)
    assert d > 5 and frac == pytest.approx(0.5, abs=0.02)


def test_wind_dips_and_partial_coverage():
    s = np.array([10, 11, 4, 12, 13.0])
    assert flag_wind_dips(s, 0.7).tolist() == [False, False, True, False, False]
    assert not flag_wind_dips(s, 0.7, min_drop=20).any()
    df = pd.DataFrame({"tank_id": "T001", "date": [f"2025-07-0{i}" for i in range(1, 6)],
                       "water_ha": [10, 11, 4, 12, 13.0], "bed_ha": 20.0,
                       "coverage": [1, 1, 1, 0.3, 1]})
    out = correct(df, spike_ratio=0.7, min_drop_fill=0.1)
    assert out["partial"].tolist() == [False, False, False, True, False]
    assert out.loc[3, "water_ha_corr"] != 12          # partial date interpolated, not trusted
    assert out.loc[2, "wind_flag"]


def test_bhoonidhi_client_with_mock(tmp_path, monkeypatch):
    monkeypatch.setenv("JALNETRA_CACHE", str(tmp_path))
    import importlib
    import jalnetra.bhoonidhi as bh
    importlib.reload(bh)
    calls = {"token": 0, "search": 0}

    def handler(req: httpx.Request):
        if req.url.path == "/auth/token":
            calls["token"] += 1
            body = json.loads(req.content)
            assert body["grant_type"] == "password" and body["userId"] == "u"
            return httpx.Response(200, json={"access_token": "A", "refresh_token": "R",
                                             "token_type": "Bearer", "expires_in": 3600})
        if req.url.path == "/data/search":
            calls["search"] += 1
            assert req.headers["authorization"] == "Bearer A"
            body = json.loads(req.content)
            assert body["filter"]["args"][1] == "Y" and body["filter-lang"] == "cql2-json"
            page = calls["search"]
            links = [{"rel": "next", "href": str(req.url), "method": "POST", "body": {"token": "p2"}}] if page == 1 else []
            return httpx.Response(200, json={"features": [{"id": f"I{page}", "collection": "EOS-04_SAR-MRS_L2B",
                                                           "properties": {"datetime": "2025-07-01T00:00:00Z", "Online": "Y"}}],
                                             "links": links})
        if req.url.path == "/download":
            return httpx.Response(200, content=b"tif-bytes",
                                  headers={"content-disposition": 'attachment; filename="E04_20250701.tif"'})
        return httpx.Response(404)

    cl = bh.Bhoonidhi("u", "p")
    cl.http = httpx.Client(transport=httpx.MockTransport(handler), base_url=bh.BASE)
    items = cl.search(["EOS-04_SAR-MRS_L2B"], [79.4, 17.8, 79.8, 18.1], "2025-06-01T00:00:00Z", "2025-10-31T00:00:00Z")
    assert [i["id"] for i in items] == ["I1", "I2"]
    assert calls["token"] == 1                      # token reused across requests
    p = cl.download(items[0], tmp_path / "raw", extract=False)
    assert p.name == "E04_20250701.tif" and p.read_bytes() == b"tif-bytes"


def test_pipeline_end_to_end_small(tmp_path):
    """Tiny 2-band season on a real UTM grid: tank fills, then a flood appears."""
    from jalnetra.pipeline import run
    cfg = load_config(None)
    cfg["aoi"]["bbox"] = None
    cfg["tanks"]["min_area_ha"] = 1.0
    transform = from_origin(780000, 1990000, 20, 20)
    h = w = 200
    yy, xx = np.mgrid[0:h, 0:w]
    r = np.hypot(yy - 100, xx - 140)
    scenes_dir = tmp_path / "scenes"
    scenes_dir.mkdir()
    levels = [8, 10, 14, 18, 22, 25]
    for i, rad in enumerate(levels):
        co = np.full((h, w), -8.0)
        cr = np.full((h, w), -15.0)
        wet = r < rad
        if i == 4:
            wet |= (xx > 20) & (xx < 50)            # flood strip on one date
        co[wet], cr[wet] = -22, -28
        g = RNG.gamma(4, 0.25, (2, h, w))
        data = 10 * np.log10(np.stack([10 ** (co / 10), 10 ** (cr / 10)]) * g)
        with rasterio.open(scenes_dir / f"S_2025070{i + 1}.tif", "w", driver="GTiff", height=h, width=w,
                           count=2, dtype="float32", crs="EPSG:32644", transform=transform) as dst:
            dst.write(data.astype("float32"))
    summary = run(scenes_dir, tmp_path / "out", cfg, quicklooks=False)
    ts = pd.read_csv(tmp_path / "out" / "timeseries.csv")
    big = ts[ts.tank_id == "T001"].sort_values("date")
    true_ha = [np.pi * (rr ** 2) * 400 / 1e4 for rr in levels]
    err = np.abs(big.water_ha.to_numpy() - true_ha) / true_ha[-1]
    assert err.mean() < 0.12
    assert big.water_ha.is_monotonic_increasing or np.corrcoef(big.water_ha, true_ha)[0, 1] > 0.98
    scenes = pd.read_csv(tmp_path / "out" / "scenes.csv")
    assert scenes.loc[4, "flood_ha"] > 50 and scenes.drop(index=4).flood_ha.max() < 10
    assert summary["tanks"] >= 1


def test_download_skips_existing_and_retries_timeouts(tmp_path, monkeypatch):
    import io
    import zipfile as zf
    monkeypatch.setenv("JALNETRA_CACHE", str(tmp_path))
    import importlib
    import jalnetra.bhoonidhi as bh
    importlib.reload(bh)
    monkeypatch.setattr(bh.time, "sleep", lambda s: None)
    buf = io.BytesIO()
    with zf.ZipFile(buf, "w") as z:
        z.writestr("BAND_META.txt", "x")
    payload, calls = buf.getvalue(), {"dl": 0}

    def handler(req: httpx.Request):
        if req.url.path == "/auth/token":
            return httpx.Response(200, json={"access_token": "A", "refresh_token": "R", "expires_in": 3600})
        if req.url.path == "/download":
            calls["dl"] += 1
            if calls["dl"] == 1:
                raise httpx.ReadTimeout("slow server", request=req)
            return httpx.Response(200, content=payload,
                                  headers={"content-disposition": f'attachment; filename="{req.url.params["id"]}.zip"'})
        return httpx.Response(404)

    cl = bh.Bhoonidhi("u", "p")
    cl.http = httpx.Client(transport=httpx.MockTransport(handler), base_url=bh.BASE)
    item = {"id": "E04_SAR_MRS_06SEP2025_X_DH_D_R", "collection": "EOS-04_SAR-MRS_L2B"}
    out = cl.download(item, tmp_path / "raw")
    assert calls["dl"] == 2                                   # one timeout, then success
    assert out.is_dir() and (out / "BAND_META.txt").exists()
    assert not list((tmp_path / "raw").glob("*.part"))
    assert cl.existing(item, tmp_path / "raw") == out
    assert cl.download(item, tmp_path / "raw") == out and calls["dl"] == 2   # skipped, no request


def test_safe_extract_blocks_prefix_trick(tmp_path):
    import io
    import zipfile as zf

    import pytest

    from jalnetra.bhoonidhi import _safe_extract
    buf = io.BytesIO()
    with zf.ZipFile(buf, "w") as z:
        z.writestr("../raw_evil/x.txt", "x")
    with zf.ZipFile(io.BytesIO(buf.getvalue())) as z, pytest.raises(RuntimeError):
        _safe_extract(z, tmp_path / "raw")
