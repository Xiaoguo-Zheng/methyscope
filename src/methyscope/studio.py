"""Optional, local-only Hi-C reader and viewer for an existing MethyScope tunnel."""
import json
import os
import re
from pathlib import Path
from threading import Lock
from urllib.parse import urlencode
from urllib.request import HTTPRedirectHandler, ProxyHandler, build_opener

from .server import ProjectBackend, create_server

class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None

class Studio(ProjectBackend):
    def __init__(self, paths, upstream=None):
        super().__init__()
        self.upstream = upstream
        self.local = build_opener(ProxyHandler({}), NoRedirect())
        self.lock = Lock()
        self.matrices = []
        self.initial = None
        for raw in paths:
            import hictkpy as hk
            p = Path(raw)
            if not p.is_file() or p.suffix.lower() not in (".hic", ".cool", ".mcool"):
                raise ValueError(f"Expected an existing .hic, .cool or .mcool: {p}")
            if os.name == "nt" and not str(p).isascii():
                try:
                    p = Path(os.path.relpath(p))
                except ValueError:
                    pass
            if p.suffix.lower() == ".cool":
                with hk.File(str(p)) as f:
                    bins = [f.resolution()]
            else:
                with hk.MultiResFile(str(p)) as f:
                    bins = sorted(map(int, f.resolutions()))
            if not bins or min(bins) <= 0:
                raise ValueError("Use a fixed-bin contact matrix")
            if not self.matrices and not upstream:
                with hk.File(str(p), bins[0]) as f:
                    chrom, size = next((c, n) for c, n in f.chromosomes().items()
                                       if c.lower() != "all" and n > 0)
                    self.initial = f"{chrom}:0-{min(size, bins[0] * 80, 2000000)}"
            self.matrices.append((str(p), bins))

    def request(self, endpoint, **params):
        url = f"http://127.0.0.1:{self.upstream}/api/{endpoint}?"+urlencode(params)
        with self.local.open(url, timeout=35) as f:
            return json.load(f)

    def get_manifest(self):
        m = self.request("manifest") if self.upstream else {"mode": "local"}
        if self.initial:
            m["default_locus"] = self.initial
        m["matrices"] = [{"name": Path(p).name, "resolutions": bins}
                         for p, bins in self.matrices]
        return m

    def search(self, q):
        return self.request("search", q=q)["results"] if self.upstream else []

    def query_region(self, chrom, start, end, sample_ids, contrast_ids, bins=450):
        if not self.upstream:
            return super().query_region(chrom, start, end, sample_ids, contrast_ids, bins)
        if not 0 <= start < end or end - start > 2000000:
            raise ValueError("Choose a valid interval up to 2 Mb")
        return self.request("region", chrom=chrom, start=start, end=end, bins=bins,
                            samples=",".join(sample_ids), contrasts=",".join(contrast_ids))

    def matrix(self, index, chrom, start, end, resolution=0, norm="NONE"):
        import hictkpy as hk
        import numpy as np
        if not 0 <= index < len(self.matrices) or not 0 <= start < end:
            raise ValueError("Invalid matrix or interval")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", chrom):
            raise ValueError("Invalid chromosome")
        path, bins = self.matrices[index]
        res = resolution or next((b for b in bins if (end-start) <= 110*b), bins[-1])
        if res not in bins or (end-1)//res-start//res >= 240:
            raise ValueError("Zoom in or choose a coarser resolution (max 240 bins)")
        with self.lock, hk.File(path, res) as f:
            sizes = f.chromosomes()
            alt = chrom[3:] if chrom.startswith("chr") else "chr"+chrom
            c = chrom if chrom in sizes else alt
            if c not in sizes or start >= sizes[c]:
                raise ValueError("Interval outside Hi-C reference")
            if norm != "NONE" and norm not in f.avail_normalizations():
                raise ValueError("Normalization unavailable. Try NONE.")
            lo = start//res*res
            hi = min(sizes[c], ((end-1)//res+1)*res)
            mat = f.fetch(f"{c}:{lo}-{hi}", normalization=None if norm=="NONE" else norm,
                          count_type="float64").to_numpy()
            return dict(offset=lo, resolution=res, end=hi, norm=norm,
                        values=np.where(np.isfinite(mat), mat, None).tolist())

def run(args):
    if args.project_port is not None and (args.port == args.project_port or
                                          not 1 <= args.project_port <= 65535):
        raise ValueError("Use distinct local and project ports")
    try:
        backend = Studio(args.hic, args.project_port)
    except ImportError as err:
        raise SystemExit('Install the Hi-C extra with pip install -e ".[hic]"') from err
    with create_server(backend, "127.0.0.1", args.port) as srv:
        print(f"http://127.0.0.1:{srv.server_port}/studio.html", flush=True)
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            backend.close()
    return 0
