"""Cross-platform BigWig reader.

Uses ``pyBigWig`` when available (Linux/macOS HPC acceleration) and seamlessly
falls back to a pure-Python UCSC BigWig v1-v4 reader using only the standard
library (``struct`` + ``zlib``), guaranteeing zero-C-dependency support on
native Windows.
"""

from __future__ import annotations

import os
import struct
import zlib
from typing import Dict, List, Optional, Tuple

try:
    import pyBigWig as _pyBigWig  # type: ignore
except Exception:
    _pyBigWig = None

BIGWIG_MAGIC = 0x888FFC26
BIGWIG_MAGIC_SWAPPED = 0x26FC8F88


def _resolve_chrom(chrom_dict: Dict[str, int], chrom: str) -> Optional[str]:
    if chrom in chrom_dict:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in chrom_dict:
        return chrom[3:]
    if not chrom.startswith("chr") and ("chr" + chrom) in chrom_dict:
        return "chr" + chrom
    return None


class PureBigWigReader:
    """Pure-Python random-access UCSC BigWig reader (Windows/macOS/Linux)."""

    def __init__(self, path: str):
        self.path = os.fspath(path)
        self._fh = open(self.path, "rb")
        self._endian = "<"
        self.version = 0
        self.zoom_levels = 0
        self.chrom_tree_offset = 0
        self.full_data_offset = 0
        self.full_index_offset = 0
        self.uncompress_buf_size = 0
        self.zoom_headers: List[Tuple[int, int, int]] = []
        self._chroms: Dict[str, Tuple[int, int]] = {}
        self._parse_header()
        self._parse_chrom_tree()

    def close(self) -> None:
        if self._fh and not self._fh.closed:
            self._fh.close()

    def __enter__(self) -> "PureBigWigReader":
        return self

    def __exit__(self, *args) -> None:
        self.close()

    def chroms(self) -> Dict[str, int]:
        return {k: v[1] for k, v in self._chroms.items()}

    def _read_at(self, offset: int, size: int) -> bytes:
        self._fh.seek(offset)
        return self._fh.read(size)

    def _parse_header(self) -> None:
        raw = self._read_at(0, 64)
        if len(raw) < 64:
            raise ValueError(f"Invalid BigWig file (too short): {self.path}")
        magic_le = struct.unpack("<I", raw[:4])[0]
        if magic_le == BIGWIG_MAGIC:
            self._endian = "<"
        elif magic_le == BIGWIG_MAGIC_SWAPPED:
            self._endian = ">"
        else:
            raise ValueError(f"Not a BigWig file (magic=0x{magic_le:08x}): {self.path}")

        e = self._endian
        (
            _magic,
            self.version,
            self.zoom_levels,
            self.chrom_tree_offset,
            self.full_data_offset,
            self.full_index_offset,
            _field_count,
            _defined_field_count,
            _auto_sql_offset,
            _total_summary_offset,
            self.uncompress_buf_size,
            _reserved,
        ) = struct.unpack(e + "IHHQQQHHQQIQ", raw)

        if self.zoom_levels > 0:
            zraw = self._read_at(64, 24 * self.zoom_levels)
            for i in range(self.zoom_levels):
                red, _res, doff, ioff = struct.unpack(e + "IIQQ", zraw[i * 24 : (i + 1) * 24])
                self.zoom_headers.append((red, doff, ioff))

    def _parse_chrom_tree(self) -> None:
        e = self._endian
        hdr = self._read_at(self.chrom_tree_offset, 32)
        magic, _block_size, key_size, val_size, _item_count, _res = struct.unpack(e + "IIIIQQ", hdr)
        if magic != 0x78CA8C91:
            raise ValueError(f"Invalid BigWig B+ tree magic: 0x{magic:08x}")
        self._walk_bpt_node(self.chrom_tree_offset + 32, key_size, val_size)

    def _walk_bpt_node(self, offset: int, key_size: int, val_size: int) -> None:
        e = self._endian
        is_leaf, _pad, count = struct.unpack(e + "BBH", self._read_at(offset, 4))
        pos = offset + 4
        if is_leaf:
            rec_len = key_size + val_size
            buf = self._read_at(pos, count * rec_len)
            for i in range(count):
                rec = buf[i * rec_len : (i + 1) * rec_len]
                name = rec[:key_size].split(b"\x00", 1)[0].decode("utf-8", errors="replace")
                cid, csize = struct.unpack(e + "II", rec[key_size : key_size + 8])
                self._chroms[name] = (cid, csize)
        else:
            rec_len = key_size + 8
            buf = self._read_at(pos, count * rec_len)
            child_offsets = []
            for i in range(count):
                rec = buf[i * rec_len : (i + 1) * rec_len]
                child_off = struct.unpack(e + "Q", rec[key_size : key_size + 8])[0]
                child_offsets.append(child_off)
            for co in child_offsets:
                self._walk_bpt_node(co, key_size, val_size)

    def _query_rtree(
        self, index_offset: int, chrom_id: int, start: int, end: int
    ) -> List[Tuple[int, int]]:
        e = self._endian
        hdr = self._read_at(index_offset, 48)
        magic = struct.unpack(e + "I", hdr[:4])[0]
        if magic != 0x2468ACE0:
            raise ValueError(f"Invalid BigWig R-tree magic: 0x{magic:08x}")
        blocks: List[Tuple[int, int]] = []
        self._walk_rtree_node(index_offset + 48, chrom_id, start, end, blocks)
        return blocks

    def _walk_rtree_node(
        self,
        offset: int,
        chrom_id: int,
        start: int,
        end: int,
        out: List[Tuple[int, int]],
    ) -> None:
        e = self._endian
        is_leaf, _pad, count = struct.unpack(e + "BBH", self._read_at(offset, 4))
        pos = offset + 4
        if is_leaf:
            buf = self._read_at(pos, count * 32)
            for i in range(count):
                sc, sb, ec, eb, doff, dsize = struct.unpack(
                    e + "IIIIQQ", buf[i * 32 : (i + 1) * 32]
                )
                if self._overlaps(sc, sb, ec, eb, chrom_id, start, end):
                    out.append((doff, dsize))
        else:
            buf = self._read_at(pos, count * 24)
            children = []
            for i in range(count):
                sc, sb, ec, eb, coff = struct.unpack(e + "IIIIQ", buf[i * 24 : (i + 1) * 24])
                if self._overlaps(sc, sb, ec, eb, chrom_id, start, end):
                    children.append(coff)
            for coff in children:
                self._walk_rtree_node(coff, chrom_id, start, end, out)

    @staticmethod
    def _overlaps(
        sc: int, sb: int, ec: int, eb: int, qcid: int, qstart: int, qend: int
    ) -> bool:
        if ec < qcid or sc > qcid:
            return False
        if ec == qcid and eb <= qstart:
            return False
        if sc == qcid and sb >= qend:
            return False
        return True

    def intervals(self, chrom: str, start: int, end: int) -> List[Tuple[int, int, float]]:
        resolved = _resolve_chrom({k: v[1] for k, v in self._chroms.items()}, chrom)
        if resolved is None:
            return []
        cid, csize = self._chroms[resolved]
        start = max(0, int(start))
        end = min(csize, int(end))
        if start >= end:
            return []

        blocks = self._query_rtree(self.full_index_offset, cid, start, end)
        e = self._endian
        res: List[Tuple[int, int, float]] = []
        for doff, dsize in blocks:
            raw = self._read_at(doff, dsize)
            data = zlib.decompress(raw) if self.uncompress_buf_size > 0 else raw
            if len(data) < 24:
                continue
            bcid, bstart, _bend, bstep, bspan, btype, _res, item_count = struct.unpack(
                e + "IIIIIBBH", data[:24]
            )
            if bcid != cid:
                continue
            p = 24
            if btype == 1:  # BedGraph
                for _ in range(item_count):
                    s, en, val = struct.unpack(e + "IIf", data[p : p + 12])
                    p += 12
                    if en > start and s < end:
                        res.append((s, en, float(val)))
            elif btype == 2:  # VariableStep
                for _ in range(item_count):
                    s, val = struct.unpack(e + "If", data[p : p + 8])
                    p += 8
                    en = s + bspan
                    if en > start and s < end:
                        res.append((s, en, float(val)))
            elif btype == 3:  # FixedStep
                cur = bstart
                for _ in range(item_count):
                    (val,) = struct.unpack(e + "f", data[p : p + 4])
                    p += 4
                    en = cur + bspan
                    if en > start and cur < end:
                        res.append((cur, en, float(val)))
                    cur += bstep
        return res

    def binned_zoom(
        self, chrom: str, start: int, end: int, n_bins: int
    ) -> Optional[List[Tuple[float, float, float, float]]]:
        resolved = _resolve_chrom({k: v[1] for k, v in self._chroms.items()}, chrom)
        if resolved is None or not self.zoom_headers:
            return None
        cid, csize = self._chroms[resolved]
        start = max(0, int(start))
        end = min(csize, int(end))
        span = end - start
        if span <= 0:
            return []
        target_red = span / max(1, n_bins)
        best = None
        for red, doff, ioff in sorted(self.zoom_headers, key=lambda x: x[0]):
            if red <= target_red * 1.5:
                best = (red, doff, ioff)
        if best is None:
            return None
        _red, _doff, ioff = best
        blocks = self._query_rtree(ioff, cid, start, end)
        e = self._endian
        sums = [0.0] * n_bins
        cnts = [0] * n_bins
        mins = [1e9] * n_bins
        maxs = [-1e9] * n_bins
        bin_w = span / n_bins
        for doff, dsize in blocks:
            raw = self._read_at(doff, dsize)
            data = zlib.decompress(raw) if self.uncompress_buf_size > 0 else raw
            n_items = len(data) // 32
            for i in range(n_items):
                zcid, zs, ze, valid, vmin, vmax, vsum, _vsq = struct.unpack(
                    e + "IIIIffff", data[i * 32 : (i + 1) * 32]
                )
                if zcid != cid or ze <= start or zs >= end or valid == 0:
                    continue
                mid = 0.5 * (zs + ze)
                bi = int((mid - start) / bin_w)
                if 0 <= bi < n_bins:
                    sums[bi] += vsum
                    cnts[bi] += valid
                    if vmin < mins[bi]:
                        mins[bi] = vmin
                    if vmax > maxs[bi]:
                        maxs[bi] = vmax
        out = []
        for bi in range(n_bins):
            if cnts[bi] > 0:
                pos = start + (bi + 0.5) * bin_w
                out.append((pos, sums[bi] / cnts[bi], mins[bi], maxs[bi]))
        return out


class BigWigTrack:
    """Unified cross-platform BigWig track with automatic LOD downsampling."""

    def __init__(self, path: str):
        self.path = os.fspath(path)
        self._use_c = _pyBigWig is not None
        self._bw = _pyBigWig.open(self.path) if self._use_c else PureBigWigReader(self.path)

    def close(self) -> None:
        if self._bw is not None:
            self._bw.close()
            self._bw = None

    def chroms(self) -> Dict[str, int]:
        return dict(self._bw.chroms())

    def fetch_lod(
        self,
        chrom: str,
        start: int,
        end: int,
        max_points: int = 2500,
        bins: int = 450,
        single_cpg_limit: int = 60000,
    ) -> dict:
        cdict = self.chroms()
        resolved = _resolve_chrom(cdict, chrom)
        if resolved is None:
            return {"mode": "points", "points": [], "scale": 100}

        csize = cdict[resolved]
        start = max(0, int(start))
        end = min(csize, int(end))
        span = end - start
        if span <= 0:
            return {"mode": "points", "points": [], "scale": 100}

        if span <= single_cpg_limit:
            ivs = self._bw.intervals(resolved, start, end) or []
            if not ivs:
                return {"mode": "points", "points": [], "scale": 100}
            sample_max = max(v for _, _, v in ivs[: min(200, len(ivs))])
            mult = 100.0 if sample_max <= 1.05 else 1.0
            if len(ivs) <= max_points:
                pts = [[int(0.5 * (s + e)), round(v * mult, 2)] for s, e, v in ivs]
                return {"mode": "points", "points": pts, "n_raw": len(ivs)}
            step = len(ivs) / max_points
            pts = []
            idx = 0.0
            while int(idx) < len(ivs):
                s, e, v = ivs[int(idx)]
                pts.append([int(0.5 * (s + e)), round(v * mult, 2)])
                idx += step
            return {"mode": "points", "points": pts, "n_raw": len(ivs)}

        if self._use_c:
            vals = self._bw.stats(resolved, start, end, type="mean", nBins=bins)
            mins = self._bw.stats(resolved, start, end, type="min", nBins=bins)
            maxs = self._bw.stats(resolved, start, end, type="max", nBins=bins)
            valid_vals = [v for v in vals if v is not None]
            mult = 100.0 if (valid_vals and max(valid_vals) <= 1.05) else 1.0
            bin_w = span / bins
            bdata = []
            for i, v in enumerate(vals):
                if v is not None:
                    pos = int(start + (i + 0.5) * bin_w)
                    lo = mins[i] if mins[i] is not None else v
                    hi = maxs[i] if maxs[i] is not None else v
                    bdata.append([pos, round(v * mult, 2), round(lo * mult, 2), round(hi * mult, 2)])
            return {"mode": "binned", "bins": bdata}

        z = self._bw.binned_zoom(resolved, start, end, bins)
        if z is not None and len(z) > 0:
            sample_max = max(row[1] for row in z[: min(100, len(z))])
            mult = 100.0 if sample_max <= 1.05 else 1.0
            bdata = [
                [int(pos), round(m * mult, 2), round(lo * mult, 2), round(hi * mult, 2)]
                for pos, m, lo, hi in z
            ]
            return {"mode": "binned", "bins": bdata}

        ivs = self._bw.intervals(resolved, start, end)
        if not ivs:
            return {"mode": "binned", "bins": []}
        sample_max = max(v for _, _, v in ivs[: min(200, len(ivs))])
        mult = 100.0 if sample_max <= 1.05 else 1.0
        sums = [0.0] * bins
        cnts = [0] * bins
        mins_a = [1e9] * bins
        maxs_a = [-1e9] * bins
        bin_w = span / bins
        for s, e, v in ivs:
            vv = v * mult
            bi = int((0.5 * (s + e) - start) / bin_w)
            if 0 <= bi < bins:
                sums[bi] += vv
                cnts[bi] += 1
                if vv < mins_a[bi]:
                    mins_a[bi] = vv
                if vv > maxs_a[bi]:
                    maxs_a[bi] = vv
        bdata = []
        for bi in range(bins):
            if cnts[bi] > 0:
                pos = int(start + (bi + 0.5) * bin_w)
                bdata.append([pos, round(sums[bi] / cnts[bi], 2), round(mins_a[bi], 2), round(maxs_a[bi], 2)])
        return {"mode": "binned", "bins": bdata}
