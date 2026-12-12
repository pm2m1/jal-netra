"""Pack a finished EOS-04 run for the Earth Engine app.

    jalnetra gee-pack --out outputs_DR9 --dest gee_upload

Writes, ready to upload in the Earth Engine Code Editor (Assets → NEW):
- eos04_water.tif   one band per radar pass (b1, b2, ... in date order): 1 water, 0 dry, 255 no data.
                    Only the derived water masks go up, never the EOS-04 backscatter itself.
- water_bodies.csv  outline (WKT) + names in English / Telugu / Hindi for named lakes and tanks.
- eos04_dates.js    the line to paste into the app's settings (band order = these dates).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import rasterio
from shapely.geometry import shape

from .public import build_data


def pack_masks(out_dir: str | Path, dest: str | Path) -> tuple[Path, list[str]]:
    out = Path(out_dir)
    masks = sorted((out / "masks").glob("water_*.tif"))
    if not masks:
        raise FileNotFoundError(f"No masks in {out / 'masks'}: run the pipeline first.")
    dates = [f"{m.stem[6:10]}-{m.stem[10:12]}-{m.stem[12:14]}" for m in masks]
    with rasterio.open(masks[0]) as src:
        prof, shape0 = src.profile, (src.height, src.width)
    prof.update(count=len(masks), dtype="uint8", nodata=255, compress="deflate", predictor=2, tiled=True,
                blockxsize=256, blockysize=256, BIGTIFF="IF_SAFER")
    prof.pop("photometric", None)
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(dest, "w", **prof) as dst:
        for i, (m, d) in enumerate(zip(masks, dates), 1):
            with rasterio.open(m) as src:
                if (src.height, src.width) != shape0:
                    raise ValueError(f"{m.name} is on a different grid from {masks[0].name}")
                a = src.read(1)
            a = np.where(np.isin(a, (0, 1)), a, 255).astype("uint8")
            dst.write(a, i)
            dst.set_band_description(i, f"water_{d}")
        dst.update_tags(source="Jalnetra water masks derived from EOS-04 (NRSC/ISRO)", dates=",".join(dates))
    return dest, dates


def _label(e: dict) -> dict | None:
    if e.get("name"):
        n = e["name"]
        return {"en": n.get("en", ""), "te": n.get("te") or n.get("en", ""), "hi": n.get("hi") or n.get("en", "")}
    near = e.get("near")
    if not near:
        return None
    kind = "lake" if e["type"] == "lake" else "tank"
    return {"en": f"{'Lake' if kind == 'lake' else 'Tank'} near {near['en']}",
            "te": f"{near.get('te') or near['en']} దగ్గర {'సరస్సు' if kind == 'lake' else 'చెరువు'}",
            "hi": f"{near.get('hi') or near['en']} के पास {'झील' if kind == 'lake' else 'तालाब'}"}


def pack_names(out_dir: str | Path, dest: str | Path) -> tuple[Path, int]:
    data = build_data(out_dir)
    dest = Path(dest)
    n = 0
    with dest.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "type", "name_en", "name_te", "name_hi", "flag", "area_ha", "geometry"])
        # lakes first, so a tank inside a named lake is matched to the lake's name too
        for e in sorted(data["entries"], key=lambda x: (x["type"] != "lake", -(x["area_ha"] or 0))):
            if e["kind"] == "river":
                continue
            lab = _label(e)
            g = data["geoms"].get(e["id"])
            if not lab or not g:
                continue
            w.writerow([e["id"], e["type"], lab["en"], lab["te"], lab["hi"], e.get("flag") or "",
                        e.get("area_ha") or "", shape(g).wkt])
            n += 1
    return dest, n


def gee_pack(out_dir: str | Path, dest_dir: str | Path = "gee_upload") -> dict:
    d = Path(dest_dir)
    d.mkdir(parents=True, exist_ok=True)
    tif, dates = pack_masks(out_dir, d / "eos04_water.tif")
    csv_p, n = pack_names(out_dir, d / "water_bodies.csv")
    line = "var EOS04_DATES = " + json.dumps(dates) + ";"
    (d / "eos04_dates.js").write_text(line + "\n")
    return {"image": str(tif), "image_mb": round(tif.stat().st_size / 1e6, 1), "bands": len(dates),
            "names_csv": str(csv_p), "named_water_bodies": n, "paste_into_app": line}


__all__ = ["pack_masks", "pack_names", "gee_pack"]
