"""End-to-end unit and integration tests for MethyScope."""

from __future__ import annotations

import gzip
import json
import struct
import threading
import urllib.request
import zlib
from pathlib import Path

from methyscope.bigwig import BigWigTrack, PureBigWigReader
from methyscope.config import auto_discover_igv_dir, dump_config, load_config
from methyscope.indexer import SpatialIndex, build_index, reg2bin, reg2bins
from methyscope.server import ProjectBackend, create_server


def _write_minimal_bigwig(path: Path, chrom: str, chrom_size: int, intervals: list[tuple[int, int, float]]) -> None:
    """Create a spec-compliant UCSC BigWig (version 4, BedGraph, zlib-compressed)."""
    # 1. Build B+ tree (1 leaf, 1 chrom)
    key_size = 8
    val_size = 8
    bpt_hdr = struct.pack("<IIIIQQ", 0x78CA8C91, 1, key_size, val_size, 1, 0)
    cname = chrom.encode("utf-8")[:key_size].ljust(key_size, b"\x00")
    bpt_leaf = struct.pack("<BBH", 1, 0, 1) + cname + struct.pack("<II", 0, chrom_size)
    bpt_blob = bpt_hdr + bpt_leaf

    # 2. Build 1 BedGraph data block (zlib compressed)
    b_start = min(s for s, _, _ in intervals)
    b_end = max(e for _, e, _ in intervals)
    sec_hdr = struct.pack("<IIIIIBBH", 0, b_start, b_end, 0, 0, 1, 0, len(intervals))
    sec_body = b"".join(struct.pack("<IIf", s, e, float(v)) for s, e, v in intervals)
    raw_block = sec_hdr + sec_body
    comp_block = zlib.compress(raw_block)

    # Offsets layout:
    # 0..64: main header
    # 64..64+len(bpt): chrom tree
    # data_offset: 4-byte section count + comp_block
    # index_offset: R-tree header (48 bytes) + leaf node (4 + 32 bytes)
    chrom_tree_off = 64
    full_data_off = chrom_tree_off + len(bpt_blob)
    block_off = full_data_off + 4
    full_index_off = block_off + len(comp_block)

    main_hdr = struct.pack(
        "<IHHQQQHHQQIQ",
        0x888FFC26,  # magic
        4,           # version
        0,           # zoomLevels
        chrom_tree_off,
        full_data_off,
        full_index_off,
        0, 0, 0, 0,
        len(raw_block),  # uncompressBufSize
        0,
    )

    data_sec_count = struct.pack("<I", 1)
    rtree_hdr = struct.pack(
        "<IIQIIIIQII",
        0x2468ACE0,  # magic
        1,           # blockSize
        1,           # nItems
        0, b_start,  # startChrom, startBase
        0, b_end,    # endChrom, endBase
        full_index_off,
        1,           # itemsPerSlot
        0,
    )
    rtree_leaf = struct.pack("<BBH", 1, 0, 1) + struct.pack(
        "<IIIIQQ", 0, b_start, 0, b_end, block_off, len(comp_block)
    )

    path.write_bytes(main_hdr + bpt_blob + data_sec_count + comp_block + rtree_hdr + rtree_leaf)


def test_pure_bigwig_reader_and_lod(tmp_path: Path) -> None:
    bw_fp = tmp_path / "ESC_WT.merged.percent.Cov5.bw"
    ivs = [(142130000 + i * 200, 142130001 + i * 200, float((i * 7) % 100)) for i in range(60)]
    _write_minimal_bigwig(bw_fp, "chr7", 145000000, ivs)

    with PureBigWigReader(str(bw_fp)) as r:
        assert r.chroms() == {"chr7": 145000000}
        got = r.intervals("7", 142130000, 142140000)  # test chr prefix normalization
        assert len(got) == 50
        assert abs(got[0][2] - 0.0) < 1e-4

    tr = BigWigTrack(str(bw_fp))
    pts = tr.fetch_lod("chr7", 142130000, 142145000)
    assert pts["mode"] == "points"
    assert len(pts["points"]) == 60

    binned = tr.fetch_lod("chr7", 142000000, 142200000, bins=50)
    assert binned["mode"] == "binned"
    assert len(binned["bins"]) > 0
    tr.close()


def test_ucsc_binning_and_full_pipeline(tmp_path: Path) -> None:
    b = reg2bin(142133885, 142136283)
    assert b in reg2bins(142060000, 142210000)

    # Build a mock l.igv_tracks structure
    igv = tmp_path / "l.igv_tracks"
    (igv / "1.methylation").mkdir(parents=True)
    (igv / "2.DMR" / "C23_EpiLC_P6KO_vs_WT").mkdir(parents=True)
    (igv / "3.domains" / "MethyLasso").mkdir(parents=True)
    (igv / "3.domains" / "MethylSeekR").mkdir(parents=True)
    (igv / "4.annotations").mkdir(parents=True)

    bw_fp = igv / "1.methylation" / "EpiLC_P6KO.merged.percent.Cov5.bw"
    _write_minimal_bigwig(
        bw_fp,
        "chr7",
        145000000,
        [(142134000 + i * 50, 142134001 + i * 50, 29.0) for i in range(40)],
    )

    (igv / "3.domains" / "MethyLasso" / "EpiLC_P6KO.domains.bed").write_text(
        "chr7\t142133800\t142136400\tUMR\t29.0\n"
        "chr7\t142155000\t142195000\tPMD\t56.0\n",
        encoding="utf-8",
    )
    (igv / "3.domains" / "MethylSeekR" / "EpiLC_P6KO.domains.bed").write_text(
        "7\t142133900\t142136300\tUMR\t28.5\n",
        encoding="utf-8",
    )

    dmr_dir = igv / "2.DMR" / "C23_EpiLC_P6KO_vs_WT"
    for caller in ("consensus", "DSS", "dmrseq", "MethyLasso", "metilene"):
        with gzip.open(dmr_dir / f"C23_{caller}.bed.gz", "wt", encoding="utf-8") as fh:
            fh.write("chr\tstart\tend\tdirection\tdiff\tqval\n")
            fh.write("chr7\t142133885\t142136283\tHyper\t0.24\t1e-6\n")

    (igv / "4.annotations" / "mm39_genes.gtf").write_text(
        'chr7\tTest\tgene\t142129262\t142131886\t.\t-\t.\tgene_id "G1"; gene_name "H19";\n'
        'chr7\tTest\texon\t142129262\t142130000\t.\t-\t.\tgene_id "G1"; gene_name "H19";\n',
        encoding="utf-8",
    )
    (igv / "4.annotations" / "mm39_CGI.bed").write_text(
        "chr7\t142133885\t142136283\tH19_Igf2_ICR\n", encoding="utf-8"
    )

    cfg = auto_discover_igv_dir(str(igv), genome_name="mm39")
    cfg_fp = tmp_path / "project.json"
    dump_config(cfg, str(cfg_fp))
    loaded = load_config(str(cfg_fp))
    assert len(loaded["samples"]) == 1
    assert len(loaded["contrasts"]) == 1
    assert set(loaded["contrasts"][0]["dmrs"].keys()) == {
        "Consensus", "DSS", "dmrseq", "MethyLasso", "metilene"
    }

    db_fp = tmp_path / "index.sqlite"
    stats = build_index(loaded, str(db_fp))
    assert stats["domains"] == 3
    assert stats["dmrs"] == 5
    assert stats["genes"] == 1
    assert stats["cgi"] == 1

    # Live HTTP server integration test
    backend = ProjectBackend(cfg=loaded, db_path=str(db_fp))
    srv = create_server(backend, host="127.0.0.1", port=0)
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    try:
        base = f"http://127.0.0.1:{port}"
        with urllib.request.urlopen(f"{base}/api/manifest") as r:
            m = json.loads(r.read().decode())
            assert m["mode"] == "server"
            assert m["samples"][0]["id"] == "EpiLC_P6KO"

        with urllib.request.urlopen(f"{base}/api/search?q=h19") as r:
            sr = json.loads(r.read().decode())
            assert sr["results"][0]["name"] == "H19"

        with urllib.request.urlopen(
            f"{base}/api/region?chrom=chr7&start=142120000&end=142160000&samples=EpiLC_P6KO&contrasts=C23_EpiLC_P6KO_vs_WT"
        ) as r:
            reg = json.loads(r.read().decode())
            assert len(reg["genes"]) == 1
            assert len(reg["cgi"]) == 1
            assert len(reg["samples"]["EpiLC_P6KO"]["methylation"]["points"]) == 40
            assert len(reg["samples"]["EpiLC_P6KO"]["domains"]["MethyLasso"]) == 2
            assert len(reg["samples"]["EpiLC_P6KO"]["domains"]["MethylSeekR"]) == 1
            assert len(reg["contrasts"]["C23_EpiLC_P6KO_vs_WT"]["metilene"]) == 1
            assert abs(reg["contrasts"]["C23_EpiLC_P6KO_vs_WT"]["DSS"][0]["delta"] - 24.0) < 1e-4

        with urllib.request.urlopen(f"{base}/") as r:
            html = r.read().decode()
            assert "MethyScope" in html
    finally:
        srv.shutdown()
        srv.server_close()
        backend.close()


def test_static_page_matches_installed_viewer():
    import methyscope
    root = Path(__file__).resolve().parents[1]
    offline = (root / "docs/index.html").read_text(encoding="utf-8")
    installed = Path(methyscope.__file__).parent / "static/index.html"
    assert offline == installed.read_text(encoding="utf-8")


def test_missing_track_directory(tmp_path):
    import pytest
    with pytest.raises(NotADirectoryError):
        auto_discover_igv_dir(str(tmp_path / "missing"))
