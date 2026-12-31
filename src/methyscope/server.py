"""Lightweight cross-platform HTTP backend for MethyScope."""

from __future__ import annotations

import json
import mimetypes
import os
import threading
import urllib.parse
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Optional

from .bigwig import BigWigTrack
from .config import resolve_path
from .indexer import SpatialIndex, norm_chrom

STATIC_DIR = Path(__file__).parent / "static"


class ProjectBackend:
    """Holds open BigWig handles and SQLite spatial index for fast region queries."""

    def __init__(self, cfg: Optional[Dict[str, Any]] = None, db_path: Optional[str] = None):
        self.cfg = cfg
        self.demo_mode = cfg is None
        self.index: Optional[SpatialIndex] = SpatialIndex(db_path) if (db_path and os.path.exists(db_path)) else None
        self._bw_lock = threading.Lock()
        self._bw_cache: Dict[str, BigWigTrack] = {}

    def close(self) -> None:
        if self.index is not None:
            self.index.close()
        with self._bw_lock:
            for bw in self._bw_cache.values():
                bw.close()
            self._bw_cache.clear()

    def _get_bw(self, sample_id: str) -> Optional[BigWigTrack]:
        if not self.cfg:
            return None
        with self._bw_lock:
            if sample_id in self._bw_cache:
                return self._bw_cache[sample_id]
            for s in self.cfg.get("samples", []):
                if s["id"] == sample_id:
                    fp = resolve_path(self.cfg, s.get("methylation_bw"))
                    if fp and os.path.exists(fp):
                        bw = BigWigTrack(fp)
                        self._bw_cache[sample_id] = bw
                        return bw
            return None

    def get_manifest(self) -> dict:
        if self.demo_mode or not self.cfg:
            return {"mode": "demo"}
        samples = []
        for s in self.cfg.get("samples", []):
            samples.append(
                {
                    "id": s["id"],
                    "group": s.get("group", "Samples"),
                    "color": s.get("color", "#2A5CAA"),
                    "has_bw": bool(resolve_path(self.cfg, s.get("methylation_bw"))),
                    "domain_sources": list((s.get("domains") or {}).keys()),
                }
            )
        contrasts = []
        for c in self.cfg.get("contrasts", []):
            callers = []
            for cname, meta in (c.get("dmrs") or {}).items():
                glyph = meta.get("glyph", "circle") if isinstance(meta, dict) else "circle"
                callers.append({"name": cname, "glyph": glyph})
            contrasts.append({"id": c["id"], "callers": callers})

        return {
            "mode": "server",
            "project_name": self.cfg.get("project_name", "MethyScope Project"),
            "genome": (self.cfg.get("genome") or {}).get("name", "mm39"),
            "default_locus": self.cfg.get("default_locus", "chr7:142060000-142210000"),
            "bookmarks": self.cfg.get("bookmarks", []),
            "samples": samples,
            "contrasts": contrasts,
        }

    def query_region(
        self,
        chrom: str,
        start: int,
        end: int,
        sample_ids: List[str],
        contrast_ids: List[str],
        bins: int = 450,
    ) -> dict:
        c = norm_chrom(chrom)
        out: Dict[str, Any] = {
            "chrom": c,
            "start": start,
            "end": end,
            "genes": self.index.query_genes(c, start, end) if self.index else [],
            "cgi": self.index.query_cgi(c, start, end) if self.index else [],
            "samples": {},
            "contrasts": {},
        }
        if not self.cfg:
            return out

        sample_meta = {s["id"]: s for s in self.cfg.get("samples", [])}
        for sid in sample_ids:
            if sid not in sample_meta:
                continue
            bw = self._get_bw(sid)
            with self._bw_lock:
                meth = bw.fetch_lod(c, start, end, bins=bins) if bw else {"mode": "points", "points": []}
            doms = {}
            if self.index:
                for src in (sample_meta[sid].get("domains") or {}).keys():
                    doms[src] = self.index.query_domains(sid, src, c, start, end)
            out["samples"][sid] = {"methylation": meth, "domains": doms}

        con_meta = {con["id"]: con for con in self.cfg.get("contrasts", [])}
        for cid in contrast_ids:
            if cid not in con_meta:
                continue
            dmr_res = {}
            if self.index:
                for caller in (con_meta[cid].get("dmrs") or {}).keys():
                    dmr_res[caller] = self.index.query_dmrs(cid, caller, c, start, end)
            out["contrasts"][cid] = dmr_res

        return out

    def search(self, q: str) -> List[dict]:
        if not self.index:
            return []
        return self.index.search_genes(q)


def create_server(
    backend: ProjectBackend, host: str = "127.0.0.1", port: int = 8050
) -> ThreadingHTTPServer:
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: Any) -> None:
            pass

        def _send_json(self, obj: Any, status: int = 200) -> None:
            body = json.dumps(obj, separators=(",", ":")).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _send_file(self, fp: Path) -> None:
            if not fp.exists() or not fp.is_file():
                self.send_error(HTTPStatus.NOT_FOUND, "Not Found")
                return
            ctype, _ = mimetypes.guess_type(str(fp))
            body = fp.read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", ctype or "application/octet-stream")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-cache")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self) -> None:
            parsed = urllib.parse.urlparse(self.path)
            path = parsed.path
            qs = urllib.parse.parse_qs(parsed.query)

            if path in ("/api/manifest", "/api/search", "/api/matrix"):
                try:
                    if path == "/api/manifest":
                        self._send_json(backend.get_manifest())
                    elif path == "/api/search":
                        self._send_json({"results": backend.search(qs.get("q", [""])[0])})
                    elif hasattr(backend, "matrix"):
                        self._send_json(backend.matrix(
                            int(qs["id"][0]), qs["chrom"][0], int(qs["start"][0]),
                            int(qs["end"][0]), int(qs.get("resolution", ["0"])[0]),
                            qs.get("norm", ["NONE"])[0]))
                    else:
                        self._send_json({"error": "Start methyscope studio --hic FILE"}, 400)
                except Exception as exc:
                    self._send_json({"error": str(exc)}, 400)
                return

            if path == "/api/region":
                try:
                    chrom = qs.get("chrom", ["chr7"])[0]
                    start = int(float(qs.get("start", ["0"])[0]))
                    end = int(float(qs.get("end", ["100000"])[0]))
                    s_raw = qs.get("samples", [""])[0]
                    c_raw = qs.get("contrasts", [""])[0]
                    bins = max(80, min(1200, int(qs.get("bins", ["450"])[0])))
                    s_ids = [x for x in s_raw.split(",") if x]
                    c_ids = [x for x in c_raw.split(",") if x]
                    data = backend.query_region(chrom, start, end, s_ids, c_ids, bins=bins)
                    self._send_json(data)
                except Exception as exc:
                    self._send_json({"error": str(exc)}, status=400)
                return

            if path in ("/", "/index.html"):
                self._send_file(STATIC_DIR / "index.html")
                return

            rel = path.lstrip("/")
            candidate = (STATIC_DIR / rel).resolve()
            if candidate.is_relative_to(STATIC_DIR.resolve()) and candidate.is_file():
                self._send_file(candidate)
                return
            self.send_error(HTTPStatus.NOT_FOUND, "Not Found")

    return ThreadingHTTPServer((host, port), Handler)
