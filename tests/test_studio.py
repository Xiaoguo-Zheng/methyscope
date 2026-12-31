import json
import threading
import sqlite3
from pathlib import Path
from urllib.request import urlopen

import pytest

from methyscope.server import STATIC_DIR, create_server
from methyscope.studio import Studio


def test_pages_match_wheel():
    docs = Path(__file__).resolve().parents[1] / "docs"
    for name in ("index.html", "studio.html", "studio.js", "reader.js", "haplotypes.js", "genes.js"):
        assert (STATIC_DIR / name).read_text("utf8") == (docs / name).read_text("utf8")


def test_studio_http():
    backend = Studio([])
    with create_server(backend, port=0) as srv:
        thread = threading.Thread(target=srv.serve_forever, daemon=True)
        thread.start()
        try:
            base = f"http://127.0.0.1:{srv.server_port}"
            with urlopen(base + "/studio.html", timeout=4) as r:
                assert b"Track Studio" in r.read()
            with urlopen(base + "/api/manifest", timeout=4) as r:
                assert json.load(r) == {"mode": "local", "matrices": []}
            assert Studio([], srv.server_port).get_manifest()["mode"] == "local"
        finally:
            srv.shutdown()
            thread.join()
            backend.close()


@pytest.mark.parametrize("kind,ext", [("hic", "hic"), ("cooler", "cool")])
def test_binary_matrix(tmp_path, monkeypatch, kind, ext):
    hk = pytest.importorskip("hictkpy")
    pa = pytest.importorskip("pyarrow")
    pytest.importorskip("numpy")
    monkeypatch.chdir(tmp_path)
    path = "synthetic." + ext
    writer = getattr(hk, kind).FileWriter(path, {"chr7": 200000}, 1000)
    writer.add_pixels(pa.table({"bin1_id": [0, 0, 1], "bin2_id": [0, 1, 1], "count": [7, 6, 4]}))
    writer.finalize()
    s = Studio([path])
    assert s.get_manifest()["matrices"][0]["resolutions"] == [1000]
    m = s.matrix(0, "7", 50, 1500)
    assert m["values"] == [[7, 6], [6, 4]]
    with pytest.raises(ValueError):
        s.matrix(0, "chr7", 0, 300000)
    with pytest.raises(ValueError):
        s.matrix(0, "chr7", 0, 1000, norm="NOT_A_NORM")
    s.close()


def test_genes_preserve_unknown_strands(tmp_path):
    from methyscope.indexer import _init_schema, _ingest_genes

    beds = tmp_path / 'ref.bed'
    beds.write_text("chr1\t10\t50\tA\nchr1\t25\t50\tB\t0\t-\nchr1\t5\t30\tC\t0\t+\n")
    gtf = tmp_path / 'ref.gtf'
    gtf.write_text('chr1\tref\tgene\t11\t50\t.\t.\t.\tgene_name "D";\n')
    with sqlite3.connect(':memory:') as db:
        _init_schema(db)
        _ingest_genes(db, str(beds))
        _ingest_genes(db, str(gtf))
        assert dict(db.execute('SELECT gene_name,strand FROM genes')) == {
            'A': '.', 'B': '-', 'C': '+', 'D': '.'
        }
