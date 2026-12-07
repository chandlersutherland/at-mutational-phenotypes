"""Config loading shared by all scripts.

e20 port: the TOML comes from $CS_CONFIG (default config/cross_species.toml) and its relative paths
resolve from the working directory (snakemake runs from the repository root), not from this package's location.
"""
import os
import tomllib
from pathlib import Path
from types import SimpleNamespace

from .genome import Genome

ROOT = Path.cwd()
CONFIG = os.environ.get("CS_CONFIG", "config/cross_species.toml")


def load(path=None):
    raw = tomllib.loads(Path(path or ROOT / CONFIG).read_text())
    p = raw["paths"]
    for c in raw["contrast"]:
        if "tables" in c:
            c["tables"] = str(ROOT / c["tables"])
    return SimpleNamespace(
        raw_cfg=raw,
        genomes=raw["genomes"],
        contrasts=raw["contrast"],
        raw=ROOT / p["raw"], refs=ROOT / p["refs"],
        processed=ROOT / p["processed"], results=ROOT / p["results"],
    )


_cache = {}


def genome_for(cfg, name):
    if name not in _cache:
        g = cfg.genomes[name]
        fasta = Path(g["fasta"]) if "fasta" in g else cfg.refs / f"{name}.fa"
        if not fasta.exists():
            raise FileNotFoundError(f"{fasta} missing - run scripts/00_download.py")
        _cache[name] = Genome(fasta, include=g.get("include"), extra_alias=g.get("alias"))
    return _cache[name]
