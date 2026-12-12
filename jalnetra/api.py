"""FastAPI app serving pipeline outputs and the map dashboard.

Run:  jalnetra serve --out outputs --port 8000   then open http://localhost:8000
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse, HTMLResponse

WEB = Path(__file__).parent / "web" / "index.html"


def _records(path: Path) -> list[dict]:
    if not path.exists():
        return []
    df = pd.read_csv(path)
    return json.loads(df.to_json(orient="records"))


def load_outputs(out_dir: str | Path) -> dict:
    out = Path(out_dir)
    tanks = json.loads((out / "tanks.geojson").read_text()) if (out / "tanks.geojson").exists() \
        else {"type": "FeatureCollection", "features": []}
    floods = json.loads((out / "floods.geojson").read_text()) if (out / "floods.geojson").exists() \
        else {"type": "FeatureCollection", "features": []}
    lakes = json.loads((out / "lakes.geojson").read_text()) if (out / "lakes.geojson").exists() \
        else {"type": "FeatureCollection", "features": []}
    vdir = out / "validation"
    validation = {"summary": json.loads((vdir / "summary.json").read_text()) if (vdir / "summary.json").exists() else None,
                  "dates": _records(vdir / "validation.csv"), "lakes": _records(vdir / "lakes_validation.csv")}
    return {"tanks": tanks, "floods": floods, "lakes": lakes, "validation": validation,
            "series": _records(out / "timeseries.csv"),
            "lake_series": _records(out / "lakes_timeseries.csv"), "scenes": _records(out / "scenes.csv")}


def point_info(out_dir: str | Path, lat: float, lon: float) -> dict:
    """Radar evidence at one point: per-date water / dry / no data, and water frequency."""
    import rasterio
    from rasterio.warp import transform as warp_xy
    out = Path(out_dir)
    masks = sorted((out / "masks").glob("water_*.tif"))
    if not masks:
        return {"in_grid": False, "dates": []}
    dates = []
    for m in masks:
        with rasterio.open(m) as src:
            xs, ys = warp_xy("EPSG:4326", src.crs, [lon], [lat])
            r, c = src.index(xs[0], ys[0])
            if not (0 <= r < src.height and 0 <= c < src.width):
                return {"in_grid": False, "dates": []}
            v = int(src.read(1, window=((r, r + 1), (c, c + 1)))[0, 0])
        d = m.stem.split("_")[1]
        dates.append({"date": f"{d[:4]}-{d[4:6]}-{d[6:]}",
                      "state": "no_data" if v == 255 else ("water" if v == 1 else "dry")})
    covered = [d for d in dates if d["state"] != "no_data"]
    wet = sum(d["state"] == "water" for d in covered)
    return {"in_grid": True, "dates": dates, "covered": len(covered), "water_dates": wet,
            "frequency": round(wet / len(covered), 3) if covered else None}


def create_app(out_dir: str | Path) -> FastAPI:
    out = Path(out_dir)
    app = FastAPI(title="Jalnetra", version="0.5.0",
                  description="Tank fill and flood extent from SAR. Values are radar estimates.")

    def data() -> dict:          # re-read on every call so a new pipeline run shows up live
        return load_outputs(out)

    @app.get("/", response_class=HTMLResponse)
    def index():
        return WEB.read_text()

    @app.get("/api/tanks")
    def tanks():
        return data()["tanks"]

    @app.get("/api/tanks/{tank_id}")
    def tank(tank_id: str):
        d = data()
        f = next((f for f in d["tanks"]["features"] if f["properties"]["id"] == tank_id), None)
        if f is None:
            raise HTTPException(404, f"No tank {tank_id}")
        return {**f, "series": [r for r in d["series"] if r["tank_id"] == tank_id]}

    @app.get("/api/timeseries")
    def timeseries(tank_id: str | None = None):
        rows = data()["series"]
        return [r for r in rows if tank_id is None or r["tank_id"] == tank_id]

    @app.get("/api/floods")
    def floods(date: str | None = None):
        fc = data()["floods"]
        if date:
            fc = {**fc, "features": [f for f in fc["features"] if f["properties"]["date"] == date]}
        return fc

    @app.get("/api/lakes")
    def lakes():
        return data()["lakes"]

    @app.get("/api/lakes/{lake_id}")
    def lake(lake_id: str):
        d = data()
        f = next((f for f in d["lakes"]["features"] if f["properties"]["id"] == lake_id), None)
        if f is None:
            raise HTTPException(404, f"No lake {lake_id}")
        return {**f, "series": [r for r in d["lake_series"] if r["lake_id"] == lake_id]}

    @app.get("/api/lakes_timeseries")
    def lakes_timeseries(lake_id: str | None = None):
        return [r for r in data()["lake_series"] if lake_id is None or r["lake_id"] == lake_id]

    @app.get("/api/validation")
    def validation():
        return data()["validation"]

    @app.get("/api/point")
    def point(lat: float, lon: float):
        return point_info(out, lat, lon)

    @app.get("/api/scenes")
    def scenes():
        return data()["scenes"]

    @app.get("/api/quicklook/{date}")
    def quicklook(date: str):
        p = out / "quicklooks" / f"{date.replace('-', '')}.png"
        if not p.exists():
            raise HTTPException(404, "No quicklook for that date")
        return FileResponse(p)

    return app


def export_html(out_dir: str | Path, dest: str | Path) -> Path:
    """Single self-contained dashboard file with the data embedded (no server needed)."""
    d = load_outputs(out_dir)
    html = WEB.read_text().replace(
        "<script>\n(async function",
        "<script>window.JALNETRA_DATA = " + json.dumps(d, separators=(",", ":")) + ";</script>\n<script>\n(async function", 1)
    dest = Path(dest)
    dest.write_text(html)
    return dest
