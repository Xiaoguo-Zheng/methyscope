"""Command-line interface for MethyScope (`methyscope init | prep | serve | demo`)."""

from __future__ import annotations

import argparse
import os
import threading
import time
import webbrowser
from pathlib import Path

from . import __version__
from .config import auto_discover_igv_dir, dump_config, load_config
from .indexer import build_index
from .server import ProjectBackend, create_server


def _cmd_init(args: argparse.Namespace) -> int:
    cfg = auto_discover_igv_dir(args.igv_dir, genome_name=args.genome)
    dump_config(cfg, args.output)
    print(f"[MethyScope] Generated config: {args.output}")
    print(f"  Samples discovered  : {len(cfg['samples'])}")
    print(f"  Contrasts discovered: {len(cfg['contrasts'])}")
    print(f"  Next step: methyscope prep -c {args.output} && methyscope serve -c {args.output}")
    return 0


def _cmd_prep(args: argparse.Namespace) -> int:
    cfg = load_config(args.config)
    db_path = args.cache or str(Path(args.config).resolve().parent / ".methyscope_cache" / "index.sqlite")
    t0 = time.time()
    stats = build_index(cfg, db_path)
    dt = time.time() - t0
    print(f"[MethyScope] Index built in {dt:.2f}s -> {db_path}")
    print(f"  Domains indexed: {stats['domains']:,}")
    print(f"  DMRs indexed   : {stats['dmrs']:,}")
    print(f"  Genes indexed  : {stats['genes']:,}")
    print(f"  CGI indexed    : {stats['cgi']:,}")
    return 0


def _open_browser_later(url: str) -> None:
    time.sleep(0.8)
    try:
        webbrowser.open(url)
    except Exception:
        pass


def _cmd_serve(args: argparse.Namespace) -> int:
    cfg = load_config(args.config)
    db_path = args.cache or str(Path(args.config).resolve().parent / ".methyscope_cache" / "index.sqlite")
    if not os.path.exists(db_path):
        print("[MethyScope] Spatial index not found; building automatically...")
        stats = build_index(cfg, db_path)
        print(f"[MethyScope] Indexed {stats['domains']:,} domains, {stats['dmrs']:,} DMRs, {stats['genes']:,} genes.")

    backend = ProjectBackend(cfg=cfg, db_path=db_path)
    srv = create_server(backend, host=args.host, port=args.port)
    url = f"http://{'127.0.0.1' if args.host == '0.0.0.0' else args.host}:{args.port}"
    print(f"[MethyScope v{__version__}] Serving project: {cfg.get('project_name', args.config)}")
    print(f"  Local URL : {url}")
    if args.host == "0.0.0.0":
        print(f"  SSH tunnel: ssh -L {args.port}:localhost:{args.port} <user>@<host>")
    print("  Press Ctrl+C to stop.")
    if not args.no_browser:
        threading.Thread(target=_open_browser_later, args=(url,), daemon=True).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\n[MethyScope] Stopped.")
    finally:
        srv.server_close()
        backend.close()
    return 0


def _cmd_demo(args: argparse.Namespace) -> int:
    backend = ProjectBackend(cfg=None, db_path=None)
    srv = create_server(backend, host=args.host, port=args.port)
    url = f"http://{'127.0.0.1' if args.host == '0.0.0.0' else args.host}:{args.port}"
    print(f"[MethyScope v{__version__}] Interactive Demo Mode (also supports local .bw/.bed drag-and-drop)")
    print(f"  Open in browser: {url}")
    print("  Press Ctrl+C to stop.")
    if not args.no_browser:
        threading.Thread(target=_open_browser_later, args=(url,), daemon=True).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\n[MethyScope] Stopped.")
    finally:
        srv.server_close()
        backend.close()
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="methyscope",
        description="MethyScope: MethylSeekR & IGV-style interactive DNA methylation genome browser.",
    )
    parser.add_argument("-V", "--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_init = sub.add_parser("init", help="Auto-scan an IGV tracks directory and generate project.yaml")
    p_init.add_argument("--igv-dir", required=True, help="Directory containing 1.methylation, 2.DMR, 3.domains, 4.annotations")
    p_init.add_argument("-g", "--genome", default="mm39", help="Genome assembly label (default: mm39)")
    p_init.add_argument("-o", "--output", default="project.json", help="Output config path (default: project.json)")
    p_init.set_defaults(func=_cmd_init)

    p_prep = sub.add_parser("prep", help="Build portable SQLite spatial index for domains, DMRs, and genes")
    p_prep.add_argument("-c", "--config", required=True, help="Path to project.yaml or project.json")
    p_prep.add_argument("--cache", default=None, help="Output SQLite file path (default: .methyscope_cache/index.sqlite)")
    p_prep.set_defaults(func=_cmd_prep)

    p_serve = sub.add_parser("serve", help="Launch interactive browser backed by project config")
    p_serve.add_argument("-c", "--config", required=True, help="Path to project.yaml or project.json")
    p_serve.add_argument("--cache", default=None, help="SQLite index path")
    p_serve.add_argument("--host", default="127.0.0.1", help="Bind address (keep loopback for SSH forwarding)")
    p_serve.add_argument("--port", type=int, default=8050, help="Port number (default: 8050)")
    p_serve.add_argument("--no-browser", action="store_true", help="Do not auto-open browser")
    p_serve.set_defaults(func=_cmd_serve)

    p_demo = sub.add_parser("demo", help="Launch built-in mm39 interactive demo & local file browser")
    p_demo.add_argument("--host", default="127.0.0.1", help="Bind host")
    p_demo.add_argument("--port", type=int, default=8050, help="Port number (default: 8050)")
    p_demo.add_argument("--no-browser", action="store_true", help="Do not auto-open browser")
    p_demo.set_defaults(func=_cmd_demo)

    from .studio import run
    studio = sub.add_parser("studio", help="Integrated tracks, methylation haplotypes and Hi-C")
    studio.add_argument("--port", type=int, default=8053)
    studio.add_argument("--project-port", type=int, help="Local port of a running MethyScope project")
    studio.add_argument("--hic", action="append", default=[], help="Path to .hic/.cool/.mcool (repeatable)")
    studio.set_defaults(func=run)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
