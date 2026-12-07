#!/usr/bin/env python3
"""Parse every contrast's source data, classify variants against its reference genome, and
write per-contrast tables to data/processed/<contrast_id>/:

    samples.tsv      sample_id, genotype (ko/wt), time, exposure_bp
    sbs96.tsv        sample_id, channel, count, opportunity   (all 96 channels)
    id83.tsv         sample_id, channel, count                (all 83 channels; if indels)
    indel_calls.tsv  every classified indel with its ID83 label (audit trail)
    dropped.log      every variant not used, with the reason

WGS studies: opportunity = genome-wide trinucleotide count (one genome copy per sample),
exposure_bp = genome ACGT bp, both restricted to the config `include` chromosomes.
NanoSeq: duplex-depth denominators from the tables written by 02_nanoseq_tables.py.

    python scripts/03_build_tables.py [CONTRAST_ID ...]
"""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # mutspec/ sits next to this script
from mutspec.channels import SBS96, SBS6, ID83
from mutspec.classify import sbs, to_event, id83, Skip
from mutspec.config import load, genome_for
from mutspec.genome import sbs96_opportunity
from mutspec.sources import PARSERS


def write(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def build(cfg, c):
    out = cfg.processed / c["id"]
    out.mkdir(parents=True, exist_ok=True)
    g = genome_for(cfg, c["genome"])
    nuclear = set(g.chroms)
    gjson = json.loads((cfg.processed / "genomes" / f"{c['genome']}.json").read_text())
    data = PARSERS[c["source"]](c, cfg.raw)
    dropped = [f"# {n}" for n in data.notes]
    roster = {s["sample_id"]: s for s in data.samples}

    if data.sbs6_counts is not None:   # SBS6-only outgroup (E. coli)
        base_sites = {"C": 0, "T": 0}
        for tri, n in gjson["trinuc"].items():
            base_sites[tri[1]] += n
        write(out / "sbs6.tsv",
              [dict(sample_id=s, channel=ch, count=data.sbs6_counts[s].get(ch, 0),
                    opportunity=base_sites[ch[0]]) for s in roster for ch in SBS6],
              ["sample_id", "channel", "count", "opportunity"])
        write(out / "samples.tsv",
              [dict(sample_id=s, genotype=v["genotype"], time=v.get("time"),
                    exposure_bp=gjson["total_bp"]) for s, v in roster.items()],
              ["sample_id", "genotype", "time", "exposure_bp"])
        (out / "dropped.log").write_text("\n".join(dropped) + "\n")
        print(f"{c['id']}: SBS6-only, {len(roster)} samples")
        return

    # SBS96 counts
    if data.sbs_counts is not None:
        counts = {s: Counter(data.sbs_counts.get(s, {})) for s in roster}
    else:
        counts = {s: Counter() for s in roster}
        for sample, chrom, pos, ref, alt in data.snvs:
            if g.resolve(chrom) not in nuclear:
                dropped.append(f"{sample}\t{chrom}:{pos}\t{ref}>{alt}\tnot in included chromosomes")
                continue
            try:
                counts[sample][sbs(g, chrom, pos, ref, alt)] += 1
            except Skip as e:
                dropped.append(f"{sample}\t{chrom}:{pos}\t{ref}>{alt}\t{e}")

    # opportunity / exposure
    if data.sbs_opportunity is not None:
        opp = data.sbs_opportunity
        exposure = data.exposure_bp
    else:
        genome_opp = sbs96_opportunity(gjson["trinuc"])
        opp = {s: genome_opp for s in roster}
        exposure = {s: gjson["total_bp"] for s in roster}

    sbs_rows = [dict(sample_id=s, channel=ch, count=counts[s].get(ch, 0), opportunity=opp[s][ch])
                for s in roster for ch in SBS96]
    write(out / "sbs96.tsv", sbs_rows, ["sample_id", "channel", "count", "opportunity"])

    # ID83
    if c.get("indels", False):
        style = c.get("variant_style", "vcf")
        offset = c.get("isomut_offset", 0)
        id_counts = {s: Counter() for s in roster}
        calls = []
        for sample, chrom, pos, ref, alt in data.indels:
            if g.resolve(chrom) not in nuclear:
                dropped.append(f"{sample}\t{chrom}:{pos}\t{ref}>{alt}\tnot in included chromosomes")
                continue
            try:
                start0, kind, seq = to_event(style, pos, ref, alt, offset)
                label = id83(g, chrom, start0, kind, seq)
            except Skip as e:
                dropped.append(f"{sample}\t{chrom}:{pos}\t{ref}>{alt}\t{e}")
                continue
            id_counts[sample][label] += 1
            calls.append(dict(sample_id=sample, chrom=chrom, pos=pos, ref=ref, alt=alt, id83=label))
        write(out / "id83.tsv",
              [dict(sample_id=s, channel=ch, count=id_counts[s].get(ch, 0))
               for s in roster for ch in ID83], ["sample_id", "channel", "count"])
        write(out / "indel_calls.tsv", calls, ["sample_id", "chrom", "pos", "ref", "alt", "id83"])

    samples = [dict(sample_id=s, genotype=v["genotype"], time=v.get("time"),
                    exposure_bp=exposure[s]) for s, v in roster.items()]
    write(out / "samples.tsv", samples, ["sample_id", "genotype", "time", "exposure_bp"])
    (out / "dropped.log").write_text("\n".join(dropped) + "\n")

    n = Counter(v["genotype"] for v in roster.values())
    n_sbs = {gt: sum(sum(counts[s].values()) for s in roster if roster[s]["genotype"] == gt)
             for gt in ("ko", "wt")}
    n_drop = sum(1 for d in dropped if not d.startswith("#"))
    msg = (f"{c['id']}: {n['ko']} ko / {n['wt']} wt samples; SBS ko={n_sbs['ko']} "
           f"wt={n_sbs['wt']}")
    if c.get("indels", False):
        n_id = {gt: sum(sum(id_counts[s].values()) for s in roster
                        if roster[s]["genotype"] == gt) for gt in ("ko", "wt")}
        msg += f"; ID83 ko={n_id['ko']} wt={n_id['wt']}"
    print(msg + f"; {n_drop} variants dropped (see dropped.log)")


def main():
    cfg = load()
    wanted = set(sys.argv[1:])
    for c in cfg.contrasts:
        if wanted and c["id"] not in wanted:
            continue
        if c["source"] == "nanoseq_tables" and not Path(c["tables"]).exists():
            print(f"{c['id']}: SKIPPED - {c['tables']} not built yet (scripts/02_nanoseq_tables.py)")
            continue
        build(cfg, c)


if __name__ == "__main__":
    main()
