#!/usr/bin/env python3
"""Genome-wide denominators per reference: trinucleotide counts (SBS96 opportunity for WGS
studies), total ACGT bp (indel exposure for WGS studies), and ID83 repeat-context counts
(composition adjustment). Cached to data/processed/genomes/<name>.json.

    python scripts/01_genome_denominators.py [GENOME ...]
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # mutspec/ sits next to this script
from mutspec.config import load, genome_for
from mutspec.genome import trinuc_counts, id83_context_counts


def main():
    cfg = load()
    out_dir = cfg.processed / "genomes"
    out_dir.mkdir(parents=True, exist_ok=True)
    names = sys.argv[1:] or sorted({c["genome"] for c in cfg.contrasts})
    for name in names:
        out = out_dir / f"{name}.json"
        if out.exists():
            print(f"have {out}")
            continue
        t0 = time.time()
        g = genome_for(cfg, name)
        tri, n_tri = trinuc_counts(g)
        ctx, bp = id83_context_counts(g)
        out.write_text(json.dumps(dict(genome=name, chroms=g.chroms, total_bp=bp,
                                       trinuc=tri, trinuc_sites=n_tri, id83_context=ctx),
                                  indent=1))
        print(f"{name}: {len(g.chroms)} sequences, {bp:,} bp, {time.time() - t0:.0f}s -> {out}")


if __name__ == "__main__":
    main()
