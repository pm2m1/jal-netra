"""Command line: jalnetra <command> --help"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from .config import load_config


def _cfg(a):
    return load_config(a.config)


def cmd_search(a):
    from .bhoonidhi import Bhoonidhi, summarize
    c = _cfg(a)
    s = c["search"]
    items = Bhoonidhi().search(s["collections"], c["aoi"]["bbox"], s["start"], s["end"], s["limit"])
    Path(a.items).write_text(json.dumps(items, indent=1))
    for r in summarize(items):
        print(f"{r['datetime']}  {r['collection']:<24} {r['id']}  online={r['online']}")
    print(f"{len(items)} items -> {a.items}")


def cmd_download(a):
    import re as _re

    from .bhoonidhi import Bhoonidhi
    items = json.loads(Path(a.items).read_text())
    if a.match:
        items = [it for it in items if _re.search(a.match, it["id"])]
    if a.max:
        items = items[: a.max]
    cl = Bhoonidhi()
    failed = []
    for i, it in enumerate(items, 1):
        have = None if a.force else cl.existing(it, a.out)
        if have is not None:
            print(f"[{i}/{len(items)}] {it['id']}  already here, skipped")
            continue
        print(f"[{i}/{len(items)}] {it['id']}")
        try:
            print("   ->", cl.download(it, a.out, skip_existing=not a.force))
        except RuntimeError as e:
            print("   FAILED:", e)
            failed.append(it["id"])
    if failed:
        sys.exit(f"{len(failed)} downloads failed; run the same command again to resume.")


def cmd_prepare(a):
    from .prepare import prepare
    prepare(a.raw, a.out, a.co, a.cross)


def cmd_inspect(a):
    from .io import inspect
    for p in a.files:
        print(json.dumps(inspect(p), indent=1, default=str))


def cmd_run(a):
    from .pipeline import run
    c = _cfg(a)
    if a.lakes is not None:
        c["lakes"]["outlines"] = a.lakes
    print(json.dumps(run(a.scenes, a.out, c, quicklooks=not a.no_quicklooks), indent=1))


def cmd_lakes(a):
    from .lakes import fetch_osm_lakes
    c = _cfg(a)
    bbox = c["aoi"]["bbox"]
    if not bbox:
        sys.exit("Set [aoi].bbox in the config first.")
    import httpx
    try:
        fc = fetch_osm_lakes(bbox, a.min_area_ha if a.min_area_ha is not None else c["lakes"]["min_area_ha"],
                             url=a.url)
    except httpx.HTTPError as e:
        sys.exit(f"Overpass request failed ({e}). It is often just busy: wait a minute and retry, or use "
                 "--url https://overpass.kumi.systems/api/interpreter")
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(fc))
    named = sum(1 for f in fc["features"] if not f["properties"]["name"].startswith("unnamed"))
    print(f"{len(fc['features'])} lake outlines ({named} named) -> {out}")
    print("Check or edit them at https://geojson.io, then set [lakes].outlines in the config and re-run.")


def cmd_worldcover(a):
    from .io import target_grid
    from .landcover import fetch_worldcover, grid_from_outputs
    c = _cfg(a)
    grid = grid_from_outputs(a.out) if a.out else target_grid(c)
    if grid is None:
        sys.exit("Set [aoi].bbox in the config or pass --out with a pipeline output folder.")
    dest = a.dest or c["flood"].get("landcover") or "data/worldcover.tif"
    print("WorldCover ->", fetch_worldcover(grid, dest))


def cmd_tag_floods(a):
    from .landcover import retag_outputs
    c = _cfg(a)
    lc = a.landcover or c["flood"].get("landcover") or "data/worldcover.tif"
    print(json.dumps(retag_outputs(a.out, lc, c["flood"].get("paddy_crop_frac", 0.5)), indent=1))


def cmd_optical(a):
    from .optical import run_validation
    c = _cfg(a)["optical"]
    lc = _cfg(a)["flood"].get("landcover") or None
    s = run_validation(a.out, days=a.days or int(c["days"]), max_cloud=float(c["max_cloud"]),
                       min_clear=float(c["min_clear"]), ndwi_thr=float(c["ndwi_threshold"]),
                       lake_min_clear=float(c["lake_min_clear"]), url=c["stac_url"],
                       landcover=lc if lc and Path(lc).exists() else None)
    print(json.dumps(s, indent=1))
    print(f"Report: {Path(a.out) / 'validation' / 'VALIDATION.md'}")


def cmd_s1(a):
    from .io import target_grid
    from .sentinel1 import Signer, fetch
    c = _cfg(a)
    s1, srch = c["sentinel1"], c["search"]
    grid = target_grid(c)
    if grid is None:
        sys.exit("Set [aoi].bbox in the config first.")
    orbit = a.orbit if a.orbit is not None else int(s1["orbit"])
    if a.min_cover is not None:
        s1["min_cover"] = a.min_cover
    start = a.start or srch["start"]
    end = a.end or srch["end"]
    if a.dry_run:
        info = fetch(grid, start, end, "", orbit, float(s1["min_cover"]), url=s1["stac_url"], dry_run=True)
    else:
        from .sentinel1 import plan, search_s1
        from .landcover import grid_bbox_wgs84
        bbox = grid_bbox_wgs84(grid)
        pl = plan(search_s1(bbox, start, end, url=s1["stac_url"], collection=s1["collection"]), bbox, orbit,
                  float(s1["min_cover"]))
        if pl["orbit"] is None:
            sys.exit(f"No Sentinel-1 day covers the AOI. Orbits found: {pl['orbits']}")
        dest = a.dest or f"{s1['dest']}_o{pl['orbit']:03d}"
        info = fetch(grid, start, end, dest, pl["orbit"], float(s1["min_cover"]), url=s1["stac_url"],
                     sign=Signer(s1["collection"]))
        info["dest"] = dest
    print(json.dumps(info, indent=1))
    if info.get("warning"):
        print("WARNING:", info["warning"])
    elif not a.dry_run:
        print(f"Next: jalnetra run -c {a.config} --scenes {info['dest']} --out outputs_S1_o{info['orbit']:03d}")


def cmd_compare_sensors(a):
    from .sensors import compare_runs
    print(json.dumps(compare_runs(a.a, a.b, a.days, label_a=a.label_a), indent=1))
    print(f"Report: {Path(a.a) / 'sensors' / 'SENSORS.md'}")


def cmd_geocode(a):
    from .event import geocode_reports
    c = _cfg(a)
    df = geocode_reports(a.reports or c["event"]["reports"], c["aoi"]["bbox"], overwrite=a.overwrite)
    ok = df.lat.notna().sum()
    print(f"{ok}/{len(df)} places have coordinates. Check them on a map (geojson.io) before trusting the event check.")


def cmd_event(a):
    from .event import run_event
    c = _cfg(a)
    e = c["event"]
    lc = c["flood"].get("landcover") or None
    s = run_event(a.scenes, a.pre, a.post, c, a.out, reports=a.reports or e["reports"],
                  landcover=lc if lc and Path(lc).exists() else None, buffer_m=float(e["buffer_m"]),
                  urban_rise_db=float(e["urban_rise_db"]), controls=int(e["controls"]),
                  baseline=a.baseline.split(",") if a.baseline else None)
    print(json.dumps(s, indent=1))
    print(f"Report: {Path(s['out_dir']) / 'EVENT.md'}")


def cmd_volume(a):
    from .volume import apply_to_outputs
    v = _cfg(a)["volume"]
    print(json.dumps(apply_to_outputs(a.out, a.capacities or v["capacities"] or None, float(v["exponent"]),
                                      tuple(v["exponent_range"])), indent=1))


def cmd_sample(a):
    from .reference import make_sample
    r = make_sample(a.out, a.date, a.n_water, a.n_near, a.n_far, seed=a.seed, s2_date=a.s2_date,
                    chips=not a.no_chips)
    print(json.dumps(r, indent=1))
    print(f"Open {r['page']} in a browser, label every point, press Save CSV, then:\n"
          f"  jalnetra accuracy --out {a.out} --date {a.date} --labels ~/Downloads/labels_{a.date.replace('-', '')}.csv")


def cmd_accuracy(a):
    from .reference import accuracy
    print(json.dumps(accuracy(a.out, a.date, a.labels, exclude_cloud=not a.keep_cloud), indent=1))


def cmd_synth(a):
    from .synthetic import make_season
    meta = make_season(a.out, _cfg(a), seed=a.seed)
    print(f"Wrote {len(meta['dates'])} synthetic scenes to {a.out}/scenes (truth in {a.out}/truth)")


def cmd_benchmark(a):
    from .evaluate import benchmark
    res = benchmark(a.syn, a.out, _cfg(a))
    print((Path(a.out) / "BENCHMARK.md").read_text())
    return res


def cmd_compare(a):
    from .evaluate import compare_masks
    print(json.dumps(compare_masks(a.pred, a.ref), indent=1))


def cmd_serve(a):
    import uvicorn
    from .api import create_app
    uvicorn.run(create_app(a.out), host=a.host, port=a.port)


def cmd_name_tanks(a):
    from .names import name_tanks
    dest = name_tanks(a.out, overpass_json=a.osm)
    d = json.loads(Path(dest).read_text())
    t = d["tanks"]
    print(json.dumps({"tanks": len(t), "named_from_lake": sum(1 for v in t.values() if v["lake"]),
                      "with_nearby_place": sum(1 for v in t.values() if v["place"]),
                      "lakes": len(d["lakes"]), "file": str(dest)}, indent=1))


def cmd_site(a):
    from .public import build_site
    print(json.dumps(build_site(a.out, a.dest, a.names, a.event, a.area, a.author, app_url=a.app_url,
                                carto_key=a.carto_key), indent=1))
    print("Preview it (map tiles need http, not file://):  python3 -m http.server -d " + str(Path(a.dest).parent)
          + " 8000   then open http://localhost:8000")


def cmd_gee_pack(a):
    from .gee import gee_pack
    print(json.dumps(gee_pack(a.out, a.dest), indent=1, ensure_ascii=False))
    print("Upload both files in the Earth Engine Code Editor (Assets -> NEW), then paste the line above into the app.")


def cmd_export(a):
    from .api import export_html
    print(export_html(a.out, a.dest))


def main(argv=None):
    p = argparse.ArgumentParser("jalnetra", description="Cloud-proof monsoon tank & flood monitor (SAR)")
    p.add_argument("-v", "--verbose", action="store_true", help="log progress (put before the command)")
    sub = p.add_subparsers(dest="cmd", required=True)

    def add(name, fn, help_, config=True, default_config="config/warangal.toml"):
        sp = sub.add_parser(name, help=help_)
        if config:
            sp.add_argument("--config", "-c", default=default_config)
        sp.add_argument("-v", "--verbose", action="store_true", default=argparse.SUPPRESS,
                        help="log progress")
        sp.set_defaults(fn=fn)
        return sp

    sp = add("search", cmd_search, "search Bhoonidhi for scenes over the AOI")
    sp.add_argument("--items", default="items.json")
    sp = add("download", cmd_download, "download items found by search (skips what is already there)",
             config=False)
    sp.add_argument("--items", default="items.json")
    sp.add_argument("--match", default=None, help="only ids matching this regex, e.g. _DH_D_R_")
    sp.add_argument("--force", action="store_true", help="download again even if already present")
    sp.add_argument("--out", default="data/raw")
    sp.add_argument("--max", type=int, default=0)
    sp = add("prepare", cmd_prepare, "stack HH/HV (VV/VH) files into dated 2-band GeoTIFFs", config=False)
    sp.add_argument("raw")
    sp.add_argument("out")
    sp.add_argument("--co", help="regex for co-pol file names (default HH|VV)")
    sp.add_argument("--cross", help="regex for cross-pol file names (default HV|VH)")
    sp = add("inspect", cmd_inspect, "show how a GeoTIFF stores backscatter", config=False)
    sp.add_argument("files", nargs="+")
    sp = add("run", cmd_run, "process a season of scenes")
    sp.add_argument("--scenes", default="data/scenes")
    sp.add_argument("--out", default="outputs")
    sp.add_argument("--no-quicklooks", action="store_true")
    sp.add_argument("--lakes", default=None, help="lake outlines GeoJSON (overrides [lakes].outlines; '' = off)")
    sp = add("lakes", cmd_lakes, "download lake/tank outlines in the AOI from OpenStreetMap")
    sp.add_argument("--out", default="data/lakes.geojson")
    sp.add_argument("--min-area-ha", type=float, default=None)
    sp.add_argument("--url", default="https://overpass-api.de/api/interpreter", help="Overpass API endpoint")
    sp = add("worldcover", cmd_worldcover, "download ESA WorldCover land cover onto the analysis grid")
    sp.add_argument("--dest", default=None)
    sp.add_argument("--out", default=None, help="use the grid of this output folder")
    sp = add("tag-floods", cmd_tag_floods, "tag flood polygons as flood / cropland_water / permanent_water")
    sp.add_argument("--out", required=True)
    sp.add_argument("--landcover", default=None)
    sp = add("optical", cmd_optical, "check radar water against Sentinel-2 on clear days")
    sp.add_argument("--out", required=True)
    sp.add_argument("--days", type=int, default=None)
    sp = add("s1", cmd_s1, "download Sentinel-1 (Planetary Computer, no login) onto the analysis grid",
             default_config="config/warangal_s1.toml")
    sp.add_argument("--orbit", type=int, default=None, help="relative orbit (default: config; 0 = best)")
    sp.add_argument("--start", default=None)
    sp.add_argument("--end", default=None)
    sp.add_argument("--dest", default=None)
    sp.add_argument("--dry-run", action="store_true", help="list dates and orbits, download nothing")
    sp.add_argument("--min-cover", type=float, default=None,
                    help="share of the AOI a day must cover (default config, 0.95); lower keeps partial days")
    sp = add("compare-sensors", cmd_compare_sensors, "compare EOS-04 and Sentinel-1 runs; merged lake series",
             config=False)
    sp.add_argument("--a", required=True, help="EOS-04 output folder")
    sp.add_argument("--b", required=True, nargs="+", help="Sentinel-1 output folder(s), same grid")
    sp.add_argument("--days", type=int, default=3, help="max gap between paired dates")
    sp.add_argument("--label-a", default="EOS-04")
    sp = add("geocode", cmd_geocode, "fill lat/lon of news-reported flood places (OpenStreetMap Nominatim)",
             default_config="config/warangal_s1.toml")
    sp.add_argument("--reports", default=None)
    sp.add_argument("--overwrite", action="store_true")
    sp = add("event", cmd_event, "flood event check: before/after radar vs news-reported places",
             default_config="config/warangal_s1.toml")
    sp.add_argument("--scenes", required=True, help="folder with the before and after scenes (one orbit)")
    sp.add_argument("--pre", required=True, help="before date, e.g. 2025-10-26")
    sp.add_argument("--post", required=True, help="after date, e.g. 2025-11-01")
    sp.add_argument("--out", default="outputs_events")
    sp.add_argument("--reports", default=None)
    sp.add_argument("--baseline", default=None,
                    help="no-event pair PRE,POST (same orbit), e.g. 2025-10-14,2025-10-26: what the same test finds "
                         "when nothing happened")
    sp = add("volume", cmd_volume, "add fill %% (and volume if capacities are given) to lake outputs")
    sp.add_argument("--out", required=True)
    sp.add_argument("--capacities", default=None, help="CSV: lake_id or name, capacity_mcm or capacity_mcft")
    sp = add("sample", cmd_sample, "blind labelling sheet for an independent accuracy check", config=False)
    sp.add_argument("--out", required=True)
    sp.add_argument("--date", required=True, help="radar date, e.g. 2025-09-23")
    sp.add_argument("--n-water", type=int, default=40)
    sp.add_argument("--n-near", type=int, default=40)
    sp.add_argument("--n-far", type=int, default=20)
    sp.add_argument("--seed", type=int, default=1)
    sp.add_argument("--s2-date", default=None, help="Sentinel-2 day for chips (default: from validation.csv)")
    sp.add_argument("--no-chips", action="store_true")
    sp = add("accuracy", cmd_accuracy, "accuracy + area estimate from your labels (stratified, with 95%% CI)",
             config=False)
    sp.add_argument("--out", required=True)
    sp.add_argument("--date", required=True)
    sp.add_argument("--labels", required=True)
    sp.add_argument("--keep-cloud", action="store_true",
                    help="keep points that the Sentinel-2 scene classification marks as cloud/shadow")
    sp = add("synth", cmd_synth, "generate a synthetic monsoon season with ground truth",
             default_config="config/synthetic.toml")
    sp.add_argument("--out", default="demo")
    sp.add_argument("--seed", type=int, default=7)
    sp = add("benchmark", cmd_benchmark, "score methods on a synthetic season",
             default_config="config/synthetic.toml")
    sp.add_argument("--syn", default="demo")
    sp.add_argument("--out", default="bench")
    sp = add("compare", cmd_compare, "score a water mask against a reference mask", config=False)
    sp.add_argument("pred")
    sp.add_argument("ref")
    sp = add("serve", cmd_serve, "serve API + map dashboard", config=False)
    sp.add_argument("--out", default="outputs")
    sp.add_argument("--host", default="127.0.0.1")
    sp.add_argument("--port", type=int, default=8000)
    sp = add("name-tanks", cmd_name_tanks, "name tanks after nearby villages and lakes (OpenStreetMap, en/te/hi)",
             config=False)
    sp.add_argument("--out", required=True, help="pipeline output folder, e.g. outputs_DR9")
    sp.add_argument("--osm", default=None, help="reuse a saved Overpass reply (osm_places.json) instead of downloading")
    sp = add("site", cmd_site, "build the public web page (simple / map / how it works; English, Telugu, Hindi)",
             config=False)
    sp.add_argument("--out", required=True, help="pipeline output folder, e.g. outputs_DR9")
    sp.add_argument("--dest", default="docs/index.html", help="docs/index.html is what GitHub Pages serves")
    sp.add_argument("--names", default=None, help="tank_names.json (default: <out>/tank_names.json)")
    sp.add_argument("--event", default=None, help="flood event summary.json to show on the 'How it works' page")
    sp.add_argument("--area", default="Warangal – Hanamkonda")
    sp.add_argument("--author", default="", help='shown in the footer, e.g. "Parth Mishra, NIT Warangal"')
    sp.add_argument("--app-url", default="", help="link to the Earth Engine app (analyse any area)")
    sp.add_argument("--carto-key", default="", help="free CARTO basemap key (carto.com/basemaps/apikey); "
                    "without it the map uses OpenStreetMap tiles, which work on GitHub Pages but not from file://")
    sp = add("gee-pack", cmd_gee_pack, "pack EOS-04 water masks + named water bodies for the Earth Engine app",
             config=False)
    sp.add_argument("--out", required=True, help="pipeline output folder, e.g. outputs_DR9")
    sp.add_argument("--dest", default="gee_upload")
    sp = add("export-html", cmd_export, "write a standalone dashboard HTML with data embedded", config=False)
    sp.add_argument("--out", default="outputs")
    sp.add_argument("--dest", default="dashboard.html")

    a = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO if a.verbose else logging.WARNING,
                        format="%(levelname)s %(message)s")
    for noisy in ("rasterio", "botocore", "boto3", "httpx", "httpcore", "PIL", "matplotlib"):
        logging.getLogger(noisy).setLevel(logging.WARNING)
    a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
