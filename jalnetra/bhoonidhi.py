"""Client for the Bhoonidhi Open Data API (NRSC/ISRO).

Spec: https://bhoonidhi.nrsc.gov.in/bhoonidhi-api/
* Any registered Bhoonidhi login can use the API (no separate approval; confirmed by
  bhoonidhi@nrsc.gov.in, Dec 2026). Data use follows the Indian Space Policy 2023.
* Token: POST /auth/token. Limit 20 token requests/hour/IP, so the token is cached
  on disk and refreshed with the refresh_token instead of logging in again.
* Search: POST /data/search (STAC). 3 requests/s/IP.
* Download: GET /download?id=..&collection=..  Only items with Online = "Y".
  Max 5 concurrent downloads, 5 requests/minute/IP (429 -> wait 60 s).

Credentials come from the environment: BHOONIDHI_USER, BHOONIDHI_PASSWORD.
"""
from __future__ import annotations

import json
import os
import re
import time
import zipfile
from pathlib import Path

import httpx

BASE = "https://bhoonidhi-api.nrsc.gov.in"
CACHE = Path(os.environ.get("JALNETRA_CACHE", Path.home() / ".cache" / "jalnetra"))


class Bhoonidhi:
    def __init__(self, user: str | None = None, password: str | None = None, base: str = BASE,
                 timeout: float = 300.0):
        self.user = user or os.environ.get("BHOONIDHI_USER")
        self.password = password or os.environ.get("BHOONIDHI_PASSWORD")
        if not self.user:
            raise RuntimeError("Set BHOONIDHI_USER and BHOONIDHI_PASSWORD environment variables.")
        self.base = base.rstrip("/")
        # Long read timeout: the server sometimes pauses mid-file on 1 GB scenes.
        self.http = httpx.Client(timeout=httpx.Timeout(timeout, connect=30.0), follow_redirects=True)
        self._tok: dict | None = None
        self._last_search = 0.0
        self._download_times: list[float] = []

    # ---------- auth ----------
    @property
    def _tok_path(self) -> Path:
        return CACHE / f"token_{re.sub(r'[^A-Za-z0-9]', '_', self.user)}.json"

    def _save(self, tok: dict) -> None:
        tok["obtained_at"] = time.time()
        CACHE.mkdir(parents=True, exist_ok=True)
        self._tok_path.write_text(json.dumps(tok))
        try:
            os.chmod(self._tok_path, 0o600)
        except OSError:
            pass
        self._tok = tok

    def _load(self) -> dict | None:
        if self._tok:
            return self._tok
        if self._tok_path.exists():
            self._tok = json.loads(self._tok_path.read_text())
        return self._tok

    def token(self) -> str:
        tok = self._load()
        now = time.time()
        if tok and now < tok["obtained_at"] + float(tok.get("expires_in", 0)) - 60:
            return tok["access_token"]
        if tok and tok.get("refresh_token"):
            r = self.http.post(f"{self.base}/auth/token", json={
                "userId": self.user, "refresh_token": tok["refresh_token"], "grant_type": "refresh_token"})
            if r.status_code == 200:
                self._save(r.json())
                return self._tok["access_token"]
        if not self.password:
            raise RuntimeError("Token expired and BHOONIDHI_PASSWORD is not set.")
        r = self.http.post(f"{self.base}/auth/token", json={
            "userId": self.user, "password": self.password, "grant_type": "password"})
        r.raise_for_status()
        self._save(r.json())
        return self._tok["access_token"]

    def _h(self) -> dict:
        return {"Authorization": f"Bearer {self.token()}"}

    # ---------- catalogue ----------
    def collections(self) -> list[dict]:
        r = self.http.get(f"{self.base}/data/collections", headers=self._h())
        r.raise_for_status()
        js = r.json()
        return js.get("collections", js)

    def _throttle_search(self) -> None:
        wait = 0.35 - (time.time() - self._last_search)
        if wait > 0:
            time.sleep(wait)
        self._last_search = time.time()

    def search(self, collections: list[str], bbox: list[float], start: str, end: str,
               limit: int = 100, online_only: bool = True, max_items: int = 1000) -> list[dict]:
        body = {"collections": collections, "bbox": bbox, "datetime": f"{start}/{end}",
                "limit": min(limit, 500)}
        if online_only:
            body["filter"] = {"op": "eq", "args": [{"property": "Online"}, "Y"]}
            body["filter-lang"] = "cql2-json"
        items: list[dict] = []
        url, method, payload = f"{self.base}/data/search", "POST", body
        while url and len(items) < max_items:
            self._throttle_search()
            if method == "POST":
                r = self.http.post(url, json=payload, headers=self._h())
            else:
                r = self.http.get(url, headers=self._h())
            r.raise_for_status()
            js = r.json()
            items.extend(js.get("features", []))
            nxt = next((l for l in js.get("links", []) if l.get("rel") == "next"), None)
            if not nxt:
                break
            url = nxt["href"]
            method = nxt.get("method", "GET").upper()
            payload = {**payload, **nxt.get("body", {})} if method == "POST" else None
        return items[:max_items]

    # ---------- download ----------
    def _throttle_download(self) -> None:
        now = time.time()
        self._download_times = [t for t in self._download_times if now - t < 60]
        if len(self._download_times) >= 5:
            time.sleep(60 - (now - self._download_times[0]) + 1)
        self._download_times.append(time.time())

    @staticmethod
    def existing(item: dict, out_dir: str | Path) -> Path | None:
        """Already-downloaded copy of this item in out_dir (extracted folder or complete zip)."""
        out_dir = Path(out_dir)
        iid = item["id"]
        d = out_dir / iid
        if d.is_dir() and any(d.iterdir()):
            return d
        for z in out_dir.glob(f"{iid}*.zip"):
            if zipfile.is_zipfile(z):
                return z
        return None

    def download(self, item: dict, out_dir: str | Path, extract: bool = True, retries: int = 4,
                 skip_existing: bool = True, backoff: tuple = (10, 30, 60, 120)) -> Path:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        coll = item.get("collection")
        iid = item["id"]
        if skip_existing and (have := self.existing(item, out_dir)) is not None:
            if extract and have.suffix == ".zip":
                return self._extract(have, out_dir)
            return have
        last_err: Exception | None = None
        for attempt in range(retries):
            self._throttle_download()
            tmp = None
            try:
                with self.http.stream("GET", f"{self.base}/download", params={"id": iid, "collection": coll},
                                      headers=self._h()) as r:
                    if r.status_code in (429, 412):
                        time.sleep(61)
                        continue
                    r.raise_for_status()
                    name = _filename(r.headers.get("content-disposition"), iid)
                    dest = out_dir / name
                    tmp = dest.with_suffix(dest.suffix + ".part")
                    with open(tmp, "wb") as f:
                        for chunk in r.iter_bytes(1 << 20):
                            f.write(chunk)
                    tmp.rename(dest)
            except httpx.TransportError as e:         # timeout, reset, dropped connection
                last_err = e
                if tmp is not None and tmp.exists():
                    tmp.unlink()
                wait = backoff[min(attempt, len(backoff) - 1)]
                print(f"   network error ({type(e).__name__}); retry {attempt + 1}/{retries - 1} in {wait} s")
                time.sleep(wait)
                continue
            if extract and zipfile.is_zipfile(dest):
                return self._extract(dest, out_dir)
            return dest
        raise RuntimeError(f"Download failed after {retries} attempts: {iid} ({last_err})")

    @staticmethod
    def _extract(zpath: Path, out_dir: Path) -> Path:
        target = out_dir / zpath.stem
        if target.is_dir() and any(target.iterdir()):
            return target
        with zipfile.ZipFile(zpath) as z:
            _safe_extract(z, target)
        return target


def _filename(cd: str | None, fallback: str) -> str:
    if cd:
        m = re.search(r'filename\*?=(?:UTF-8\'\')?"?([^";]+)"?', cd)
        if m:
            return Path(m.group(1)).name
    return re.sub(r"[^A-Za-z0-9._-]", "_", fallback) + ".zip"


def _safe_extract(z: zipfile.ZipFile, target: Path) -> None:
    target = target.resolve()
    for m in z.infolist():
        dest = (target / m.filename).resolve()
        if dest != target and not dest.is_relative_to(target):
            raise RuntimeError(f"Unsafe path in archive: {m.filename}")
    z.extractall(target)


def summarize(items: list[dict]) -> list[dict]:
    rows = []
    for it in items:
        p = it.get("properties", {})
        rows.append({"id": it.get("id"), "collection": it.get("collection"),
                     "datetime": p.get("datetime") or p.get("start_datetime"),
                     "online": p.get("Online"), "orbit": p.get("sat:relative_orbit") or p.get("Path")})
    return rows
