"""Turn downloaded products into the one-file-per-date, 2-band GeoTIFFs the pipeline reads.

Products often store each polarisation as its own file. This finds them by name
(HH/VV = co-pol, HV/VH = cross-pol), stacks co + cross into one GeoTIFF and names it
with the acquisition date. File naming differs between product versions, so check
the result with `jalnetra inspect` and pass --co / --cross patterns if needed.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import rasterio

from .io import date_from_name

CO = re.compile(r"(^|[^A-Z])(HH|VV)([^A-Z]|$)", re.I)
CROSS = re.compile(r"(^|[^A-Z])(HV|VH)([^A-Z]|$)", re.I)


def _date_for(product: Path, files: list[Path]):
    for cand in [product.name, *[f.name for f in files], *[p.name for p in product.parents]]:
        try:
            return date_from_name(cand)
        except ValueError:
            continue
    # Fall back to GeoTIFF metadata tags.
    for f in files:
        with rasterio.open(f) as src:
            for v in src.tags().values():
                try:
                    return date_from_name(str(v))
                except ValueError:
                    continue
    raise ValueError(f"No date found for {product}")


def find_pols(product: Path, co_pat: str | None = None, cross_pat: str | None = None):
    tifs = sorted(p for p in product.rglob("*") if p.suffix.lower() in (".tif", ".tiff"))
    co_re = re.compile(co_pat, re.I) if co_pat else CO
    cr_re = re.compile(cross_pat, re.I) if cross_pat else CROSS
    co = [t for t in tifs if co_re.search(t.stem)]
    cross = [t for t in tifs if cr_re.search(t.stem)]
    return tifs, (co[0] if co else None), (cross[0] if cross else None)


def prepare(raw_dir: str | Path, out_dir: str | Path, co_pat: str | None = None,
            cross_pat: str | None = None) -> list[Path]:
    raw_dir, out_dir = Path(raw_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    products = [p for p in raw_dir.iterdir() if p.is_dir()] or [raw_dir]
    written = []
    for prod in products:
        tifs, co, cross = find_pols(prod, co_pat, cross_pat)
        if not tifs:
            continue
        if co is None and len(tifs) == 1:
            co = tifs[0]          # single multi-band file: keep its band order
        if co is None:
            print(f"skip {prod.name}: no co-pol (HH/VV) file among {[t.name for t in tifs]}")
            continue
        d = _date_for(prod, tifs)
        dest = out_dir / f"{d:%Y%m%d}_{prod.name}.tif"   # date first so it is parsed first
        with rasterio.open(co) as a:
            prof = a.profile.copy()
            bands = [a.read(1)]
            if cross is None and a.count >= 2:
                bands.append(a.read(2))
        if cross is not None:
            with rasterio.open(cross) as b:
                if (b.width, b.height, b.transform) != (prof["width"], prof["height"], prof["transform"]):
                    print(f"warn {prod.name}: co/cross grids differ, keeping co-pol only")
                else:
                    bands.append(b.read(1))
        prof.update(count=len(bands), compress="deflate", driver="GTiff")
        with rasterio.open(dest, "w", **prof) as dst:
            dst.write(np.stack(bands))
        written.append(dest)
        print(f"{dest.name}: co={co.name} cross={cross.name if cross else '-'}")
    return written
