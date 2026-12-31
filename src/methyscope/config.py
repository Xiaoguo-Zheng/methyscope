"""Configuration loader and auto-discovery for MethyScope projects."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, List, Optional

try:
    import yaml as _yaml  # type: ignore
except Exception:
    _yaml = None


def load_config(path: str) -> Dict[str, Any]:
    p = Path(path).resolve()
    text = p.read_text(encoding="utf-8")
    if p.suffix.lower() == ".json":
        cfg = json.loads(text)
    elif _yaml is not None:
        cfg = _yaml.safe_load(text) or {}
    else:
        try:
            cfg = json.loads(text)
        except Exception as exc:
            raise RuntimeError(
                "Reading YAML configs requires PyYAML (`pip install pyyaml`), "
                "or provide a `.json` config file."
            ) from exc
    cfg["_config_dir"] = str(p.parent)
    return cfg


def resolve_path(cfg: Dict[str, Any], raw_path: Optional[str]) -> Optional[str]:
    if not raw_path:
        return None
    p = Path(raw_path)
    if p.is_absolute():
        return str(p)
    base = Path(cfg.get("_config_dir", "."))
    return str((base / p).resolve())


def dump_config(cfg: Dict[str, Any], out_path: str) -> None:
    clean = {k: v for k, v in cfg.items() if not k.startswith("_")}
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.suffix.lower() == ".json" or _yaml is None:
        p.write_text(json.dumps(clean, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    else:
        p.write_text(_yaml.safe_dump(clean, sort_keys=False, allow_unicode=True), encoding="utf-8")


def _infer_group(sample_id: str) -> str:
    s = sample_id.upper()
    if "WT" in s:
        return "Arm 1: WT Dev"
    if "D1KO" in s or "3ABKO" in s or "DNMT" in s:
        return "Arm 2: DNMT KO"
    if "P6KO" in s or "P6OE" in s or "PRMT6" in s:
        return "Arm 3: PRMT6 Gen."
    if "EPZ" in s:
        return "Arm 4: PRMT6i EPZ"
    return "Samples"


def _infer_color(group: str) -> str:
    g = group.lower()
    if "wt" in g:
        return "#2A5CAA"
    if "dnmt" in g:
        return "#1A9E76"
    if "prmt6i" in g or "epz" in g:
        return "#7B68AE"
    if "prmt6" in g:
        return "#E8A02F"
    return "#2A5CAA"


def _infer_caller(filename: str) -> Optional[str]:
    low = filename.lower()
    if "consensus" in low or "platinum" in low or "gold" in low:
        return "Consensus"
    if "dmrseq" in low:
        return "dmrseq"
    if "methylasso" in low or "lasso" in low:
        return "MethyLasso"
    if "metilene" in low:
        return "metilene"
    if "dss" in low:
        return "DSS"
    return None


def auto_discover_igv_dir(igv_dir: str, genome_name: str = "mm39") -> Dict[str, Any]:
    """Scan an IGV tracks folder (e.g., l.igv_tracks/) and generate a project config."""
    root = Path(igv_dir).resolve()
    if not root.is_dir():
        raise NotADirectoryError(str(root))
    cfg: Dict[str, Any] = {
        "project_name": root.name,
        "genome": {
            "name": genome_name,
            "chrom_sizes": None,
            "genes": None,
            "cgi": None,
        },
        "default_locus": "chr7:142060000-142210000",
        "bookmarks": [
            {"label": "H19/Igf2 ICR (chr7)", "locus": "chr7:142060000-142210000"},
            {"label": "Meg3/Dlk1 IG-DMR (chr12)", "locus": "chr12:109400000-109600000"},
            {"label": "Snrpn ICR (chr7)", "locus": "chr7:59750000-59830000"},
            {"label": "Nanog Locus (chr6)", "locus": "chr6:122680000-122760000"},
        ],
        "samples": [],
        "contrasts": [],
    }

    annot_dir = root / "4.annotations"
    if annot_dir.is_dir():
        for f in sorted(annot_dir.iterdir()):
            low = f.name.lower()
            if "chrom" in low and "size" in low:
                cfg["genome"]["chrom_sizes"] = str(f)
            elif any(k in low for k in ["gene", "gencode", "ensembl", "refseq"]) and low.endswith(
                (".gtf", ".gtf.gz", ".gff3", ".gff3.gz", ".bed", ".bed.gz")
            ):
                if cfg["genome"]["genes"] is None:
                    cfg["genome"]["genes"] = str(f)
            elif "cgi" in low or "cpgisland" in low:
                cfg["genome"]["cgi"] = str(f)

    meth_dir = root / "1.methylation"
    if not meth_dir.is_dir():
        meth_dir = root
    bws = sorted(meth_dir.glob("*.merged*.bw"))
    if not bws:
        bws = sorted(meth_dir.glob("*.bw"))

    dom_root = root / "3.domains"
    dom_files: List[Path] = []
    if dom_root.is_dir():
        dom_files = sorted(
            p for p in dom_root.rglob("*")
            if p.is_file() and p.name.lower().endswith((".bed", ".bed.gz", ".tsv", ".tsv.gz"))
        )

    for bw in bws:
        sid = re.sub(r"\.(merged|percent|Cov\d+|5mC|CpG).*$", "", bw.stem, flags=re.IGNORECASE)
        grp = _infer_group(sid)
        domains: Dict[str, str] = {}
        for df in dom_files:
            if sid.lower() in df.name.lower():
                low = str(df).lower()
                if "lasso" in low:
                    domains["MethyLasso"] = str(df)
                elif "seekr" in low or "methylseek" in low:
                    domains["MethylSeekR"] = str(df)
                elif "MethyLasso" not in domains:
                    domains["MethyLasso"] = str(df)
        cfg["samples"].append({
            "id": sid,
            "group": grp,
            "color": _infer_color(grp),
            "methylation_bw": str(bw),
            "domains": domains,
        })

    dmr_root = root / "2.DMR"
    if dmr_root.is_dir():
        subdirs = sorted(p for p in dmr_root.iterdir() if p.is_dir())
        glyphs = {
            "Consensus": "bar",
            "DSS": "circle",
            "dmrseq": "square",
            "MethyLasso": "triangle",
            "metilene": "diamond",
        }
        for sd in subdirs:
            dmr_map: Dict[str, Dict[str, str]] = {}
            for f in sorted(sd.iterdir()):
                if not f.is_file():
                    continue
                if not f.name.lower().endswith((".bed", ".bed.gz", ".tsv", ".tsv.gz")):
                    continue
                caller = _infer_caller(f.name)
                if caller and caller not in dmr_map:
                    dmr_map[caller] = {"path": str(f), "glyph": glyphs[caller]}
            if dmr_map:
                cfg["contrasts"].append({"id": sd.name, "dmrs": dmr_map})

    return cfg
