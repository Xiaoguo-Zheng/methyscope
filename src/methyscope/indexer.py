"""Cross-platform SQLite spatial indexer for Domains, DMRs, Genes, and CGI.

Uses UCSC hierarchical binning (``reg2bin`` / ``reg2bins``) over standard SQLite
B-tree indexes so range queries complete in <5 ms on Windows, macOS, and Linux
with zero external binary tools (no tabix/htslib required).
"""

from __future__ import annotations

import gzip
import json
import os
import re
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional

from .config import resolve_path

_BIN_OFFSETS = (512 + 64 + 8 + 1, 64 + 8 + 1, 8 + 1, 1, 0)
_BIN_FIRST_SHIFT = 17
_BIN_NEXT_SHIFT = 3


def reg2bin(start: int, end: int) -> int:
    end_m1 = max(start, end - 1)
    s = start >> _BIN_FIRST_SHIFT
    e = end_m1 >> _BIN_FIRST_SHIFT
    for offset in _BIN_OFFSETS:
        if s == e:
            return offset + s
        s >>= _BIN_NEXT_SHIFT
        e >>= _BIN_NEXT_SHIFT
    return 0


def reg2bins(start: int, end: int) -> List[int]:
    end_m1 = max(start, end - 1)
    s = start >> _BIN_FIRST_SHIFT
    e = end_m1 >> _BIN_FIRST_SHIFT
    bins: List[int] = []
    for offset in _BIN_OFFSETS:
        bins.extend(range(offset + s, offset + e + 1))
        s >>= _BIN_NEXT_SHIFT
        e >>= _BIN_NEXT_SHIFT
    return bins


def norm_chrom(chrom: str) -> str:
    c = chrom.strip()
    if not c:
        return c
    if c.lower().startswith("chr"):
        return "chr" + c[3:]
    if c.isdigit() or c in ("X", "Y", "M", "MT"):
        return "chr" + c
    return c


def _open_text(path: str):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _norm_domain_state(raw: str) -> str:
    u = raw.strip().upper()
    for key in ("PMD", "DMV", "UMR", "LMR", "HMR"):
        if key in u:
            return key
    return u[:12] if u else "REG"


def _parse_float(val: str) -> Optional[float]:
    try:
        return float(val)
    except Exception:
        return None


def _init_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(
        """
        PRAGMA journal_mode=DELETE;
        PRAGMA synchronous=NORMAL;
        CREATE TABLE IF NOT EXISTS domains (
            sample_id TEXT NOT NULL,
            source TEXT NOT NULL,
            chrom TEXT NOT NULL,
            bin INTEGER NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            state TEXT NOT NULL,
            score REAL
        );
        CREATE INDEX IF NOT EXISTS idx_domains_q
            ON domains (sample_id, source, chrom, bin, start);

        CREATE TABLE IF NOT EXISTS dmrs (
            contrast_id TEXT NOT NULL,
            caller TEXT NOT NULL,
            chrom TEXT NOT NULL,
            bin INTEGER NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            direction TEXT NOT NULL,
            delta REAL,
            qval REAL,
            label TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_dmrs_q
            ON dmrs (contrast_id, caller, chrom, bin, start);

        CREATE TABLE IF NOT EXISTS genes (
            gene_name TEXT NOT NULL,
            gene_name_lc TEXT NOT NULL,
            chrom TEXT NOT NULL,
            bin INTEGER NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            strand TEXT NOT NULL,
            exons_json TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_genes_q ON genes (chrom, bin, start);
        CREATE INDEX IF NOT EXISTS idx_genes_name ON genes (gene_name_lc);

        CREATE TABLE IF NOT EXISTS annotations (
            track TEXT NOT NULL,
            chrom TEXT NOT NULL,
            bin INTEGER NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            label TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_annot_q ON annotations (track, chrom, bin, start);
        """
    )


def _ingest_domains(conn: sqlite3.Connection, sample_id: str, source: str, path: str) -> int:
    if not os.path.exists(path):
        return 0
    rows = []
    count = 0
    with _open_text(path) as fh:
        header = None
        for line in fh:
            if not line or line.startswith("#") or line.startswith("track ") or line.startswith("browser "):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            if header is None and not parts[1].lstrip("-").isdigit():
                header = [c.strip().lower() for c in parts]
                continue
            chrom = norm_chrom(parts[0])
            try:
                start = int(float(parts[1]))
                end = int(float(parts[2]))
            except ValueError:
                continue
            if end <= start:
                continue
            state = _norm_domain_state(parts[3] if len(parts) > 3 else "REG")
            score = _parse_float(parts[4]) if len(parts) > 4 else None
            rows.append((sample_id, source, chrom, reg2bin(start, end), start, end, state, score))
            if len(rows) >= 20000:
                conn.executemany("INSERT INTO domains VALUES (?,?,?,?,?,?,?,?)", rows)
                count += len(rows)
                rows.clear()
    if rows:
        conn.executemany("INSERT INTO domains VALUES (?,?,?,?,?,?,?,?)", rows)
        count += len(rows)
    return count


def _ingest_dmrs(conn: sqlite3.Connection, contrast_id: str, caller: str, path: str) -> int:
    if not os.path.exists(path):
        return 0
    rows = []
    count = 0
    with _open_text(path) as fh:
        header = None
        col_delta = None
        col_qval = None
        col_dir = None
        for line in fh:
            if not line or line.startswith("#") or line.startswith("track ") or line.startswith("browser "):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            if header is None and not parts[1].lstrip("-").isdigit():
                header = [c.strip().lower() for c in parts]
                for idx, cname in enumerate(header):
                    if any(k in cname for k in ("diff", "delta", "meth.diff", "stat")):
                        col_delta = idx if col_delta is None else col_delta
                    if any(k in cname for k in ("qval", "fdr", "padj", "pval")):
                        col_qval = idx if col_qval is None else col_qval
                    if any(k in cname for k in ("dir", "state", "type", "class")):
                        col_dir = idx if col_dir is None else col_dir
                continue

            chrom = norm_chrom(parts[0])
            try:
                start = int(float(parts[1]))
                end = int(float(parts[2]))
            except ValueError:
                continue
            if end <= start:
                continue

            label = parts[3] if len(parts) > 3 else ""
            delta = None
            qval = None
            if col_delta is not None and col_delta < len(parts):
                delta = _parse_float(parts[col_delta])
            elif len(parts) > 4:
                delta = _parse_float(parts[4])
            if delta is not None and abs(delta) <= 1.05:
                delta = round(delta * 100.0, 2)

            if col_qval is not None and col_qval < len(parts):
                qval = _parse_float(parts[col_qval])

            dir_str = parts[col_dir] if (col_dir is not None and col_dir < len(parts)) else label
            dlow = dir_str.lower()
            if "hypo" in dlow or "down" in dlow or "loss" in dlow:
                direction = "Hypo"
            elif "hyper" in dlow or "up" in dlow or "gain" in dlow:
                direction = "Hyper"
            elif delta is not None:
                direction = "Hyper" if delta >= 0 else "Hypo"
            else:
                direction = "Hyper"

            rows.append(
                (
                    contrast_id,
                    caller,
                    chrom,
                    reg2bin(start, end),
                    start,
                    end,
                    direction,
                    delta,
                    qval,
                    label[:40],
                )
            )
            if len(rows) >= 20000:
                conn.executemany("INSERT INTO dmrs VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
                count += len(rows)
                rows.clear()
    if rows:
        conn.executemany("INSERT INTO dmrs VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
        count += len(rows)
    return count


def _ingest_genes(conn: sqlite3.Connection, path: str) -> int:
    if not path or not os.path.exists(path):
        return 0
    low = path.lower()

    if low.endswith((".gtf", ".gtf.gz", ".gff", ".gff3", ".gff3.gz")):
        genes: Dict[str, Dict[str, Any]] = {}
        re_gname = re.compile(r'gene_name[ ="]+?([^";\s]+)')
        re_gid = re.compile(r'gene_id[ ="]+?([^";\s]+)')
        with _open_text(path) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 9:
                    continue
                ftype = parts[2].lower()
                if ftype not in ("gene", "exon"):
                    continue
                m = re_gname.search(parts[8]) or re_gid.search(parts[8])
                if not m:
                    continue
                gname = m.group(1).strip('"')
                chrom = norm_chrom(parts[0])
                s = int(parts[3]) - 1
                e = int(parts[4])
                strand = parts[6] if parts[6] in ("+", "-") else "."
                key = f"{chrom}:{gname}:{strand}"
                rec = genes.get(key)
                if rec is None:
                    rec = {"name": gname, "chrom": chrom, "start": s, "end": e, "strand": strand, "exons": []}
                    genes[key] = rec
                else:
                    if s < rec["start"]:
                        rec["start"] = s
                    if e > rec["end"]:
                        rec["end"] = e
                if ftype == "exon":
                    rec["exons"].append([s, e])
        rows = []
        for rec in genes.values():
            ex = sorted(rec["exons"])
            merged: List[List[int]] = []
            for s, e in ex:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            rows.append(
                (
                    rec["name"],
                    rec["name"].lower(),
                    rec["chrom"],
                    reg2bin(rec["start"], rec["end"]),
                    rec["start"],
                    rec["end"],
                    rec["strand"],
                    json.dumps(merged[:80]),
                )
            )
        conn.executemany("INSERT INTO genes VALUES (?,?,?,?,?,?,?,?)", rows)
        return len(rows)

    rows = []
    with _open_text(path) as fh:
        for line in fh:
            if not line or line.startswith("#") or line.startswith("track "):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 4 or not parts[1].isdigit():
                continue
            chrom = norm_chrom(parts[0])
            s, e = int(parts[1]), int(parts[2])
            gname = parts[3].strip()
            strand = parts[5] if len(parts) > 5 and parts[5] in ("+", "-") else "."
            exons = [[s, e]]
            if len(parts) >= 12:
                try:
                    sizes = [int(x) for x in parts[10].strip(",").split(",") if x]
                    starts = [int(x) for x in parts[11].strip(",").split(",") if x]
                    exons = [[s + st, s + st + sz] for st, sz in zip(starts, sizes)]
                except Exception:
                    pass
            rows.append((gname, gname.lower(), chrom, reg2bin(s, e), s, e, strand, json.dumps(exons)))
    conn.executemany("INSERT INTO genes VALUES (?,?,?,?,?,?,?,?)", rows)
    return len(rows)


def _ingest_bed_annot(conn: sqlite3.Connection, track: str, path: str) -> int:
    if not path or not os.path.exists(path):
        return 0
    rows = []
    with _open_text(path) as fh:
        for line in fh:
            if not line or line.startswith("#") or line.startswith("track "):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3 or not parts[1].isdigit():
                continue
            chrom = norm_chrom(parts[0])
            s, e = int(parts[1]), int(parts[2])
            lbl = parts[3] if len(parts) > 3 else track
            rows.append((track, chrom, reg2bin(s, e), s, e, lbl))
    conn.executemany("INSERT INTO annotations VALUES (?,?,?,?,?,?)", rows)
    return len(rows)


def build_index(cfg: Dict[str, Any], db_path: str) -> Dict[str, int]:
    p = Path(db_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists():
        p.unlink()

    conn = sqlite3.connect(str(p))
    _init_schema(conn)
    stats = {"domains": 0, "dmrs": 0, "genes": 0, "cgi": 0}

    with conn:
        for samp in cfg.get("samples", []):
            sid = samp["id"]
            for src, raw_fp in (samp.get("domains") or {}).items():
                fp = resolve_path(cfg, raw_fp)
                if fp:
                    stats["domains"] += _ingest_domains(conn, sid, src, fp)

        for con in cfg.get("contrasts", []):
            cid = con["id"]
            for caller, meta in (con.get("dmrs") or {}).items():
                raw_fp = meta["path"] if isinstance(meta, dict) else meta
                fp = resolve_path(cfg, raw_fp)
                if fp:
                    stats["dmrs"] += _ingest_dmrs(conn, cid, caller, fp)

        genome = cfg.get("genome") or {}
        gfp = resolve_path(cfg, genome.get("genes") or genome.get("genes_gtf"))
        if gfp:
            stats["genes"] += _ingest_genes(conn, gfp)
        cfp = resolve_path(cfg, genome.get("cgi") or genome.get("cgi_bed"))
        if cfp:
            stats["cgi"] += _ingest_bed_annot(conn, "cgi", cfp)

    conn.close()
    return stats


class SpatialIndex:
    """Read-only query interface over the SQLite spatial index."""

    def __init__(self, db_path: str):
        self.db_path = db_path
        self._conn = sqlite3.connect(db_path, check_same_thread=False)

    def close(self) -> None:
        self._conn.close()

    def query_domains(self, sample_id: str, source: str, chrom: str, start: int, end: int) -> List[dict]:
        c = norm_chrom(chrom)
        bins = reg2bins(start, end)
        ph = ",".join("?" * len(bins))
        sql = (
            f"SELECT start, end, state, score FROM domains "
            f"WHERE sample_id=? AND source=? AND chrom=? AND bin IN ({ph}) "
            f"AND end > ? AND start < ? ORDER BY start"
        )
        cur = self._conn.execute(sql, [sample_id, source, c, *bins, start, end])
        return [{"start": r[0], "end": r[1], "state": r[2], "score": r[3]} for r in cur.fetchall()]

    def query_dmrs(self, contrast_id: str, caller: str, chrom: str, start: int, end: int) -> List[dict]:
        c = norm_chrom(chrom)
        bins = reg2bins(start, end)
        ph = ",".join("?" * len(bins))
        sql = (
            f"SELECT start, end, direction, delta, qval, label FROM dmrs "
            f"WHERE contrast_id=? AND caller=? AND chrom=? AND bin IN ({ph}) "
            f"AND end > ? AND start < ? ORDER BY start"
        )
        cur = self._conn.execute(sql, [contrast_id, caller, c, *bins, start, end])
        return [
            {
                "start": r[0],
                "end": r[1],
                "direction": r[2],
                "delta": r[3],
                "qval": r[4],
                "label": r[5],
            }
            for r in cur.fetchall()
        ]

    def query_genes(self, chrom: str, start: int, end: int) -> List[dict]:
        c = norm_chrom(chrom)
        bins = reg2bins(start, end)
        ph = ",".join("?" * len(bins))
        sql = (
            f"SELECT gene_name, start, end, strand, exons_json FROM genes "
            f"WHERE chrom=? AND bin IN ({ph}) AND end > ? AND start < ? ORDER BY start LIMIT 120"
        )
        cur = self._conn.execute(sql, [c, *bins, start, end])
        return [
            {
                "name": r[0],
                "start": r[1],
                "end": r[2],
                "strand": r[3],
                "exons": json.loads(r[4]) if r[4] else [[r[1], r[2]]],
            }
            for r in cur.fetchall()
        ]

    def query_cgi(self, chrom: str, start: int, end: int) -> List[dict]:
        c = norm_chrom(chrom)
        bins = reg2bins(start, end)
        ph = ",".join("?" * len(bins))
        sql = (
            f"SELECT start, end, label FROM annotations "
            f"WHERE track='cgi' AND chrom=? AND bin IN ({ph}) AND end > ? AND start < ? ORDER BY start LIMIT 500"
        )
        cur = self._conn.execute(sql, [c, *bins, start, end])
        return [{"start": r[0], "end": r[1], "label": r[2]} for r in cur.fetchall()]

    def search_genes(self, query: str, limit: int = 12) -> List[dict]:
        q = query.strip().lower()
        if not q:
            return []
        cur = self._conn.execute(
            "SELECT gene_name, chrom, start, end, strand FROM genes "
            "WHERE gene_name_lc LIKE ? ORDER BY (gene_name_lc = ?) DESC, length(gene_name) ASC LIMIT ?",
            (q + "%", q, limit),
        )
        return [
            {"name": r[0], "chrom": r[1], "start": r[2], "end": r[3], "strand": r[4]}
            for r in cur.fetchall()
        ]
