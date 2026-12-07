#!/usr/bin/env python3
"""The four requested outputs, from data/processed/<contrast>/ tables, written to results/:

 1. sbs96_delta.tsv          per contrast: SBS96 rate in KO and WT arms, delta = KO - WT,
                             bootstrap 95% CI. Rates are mutations per trinucleotide site per
                             sample (per_sample) or per site per time unit (per_time).
 2. sbs96_delta_cosine.tsv   cosine similarity between delta signatures of every pair of
                             contrasts, with a sample-bootstrap 95% CI. Same-gene pairs are
                             the cross-species comparisons; cross-gene pairs are included.
    sbs6_delta_cosine.tsv    same at SBS6 resolution, adding the E. coli mutS outgroup.
 3. id83_delta.tsv          per contrast: ID83 rate per bp in KO and WT arms, delta = KO - WT,
                             bootstrap 95% CI, and the context factor used in 4.
    id7_delta.tsv            the same for the 7 indel groups (1bp C/T del, 1bp C/T ins,
                             >1bp del/ins at repeats, MH del).
 4. id83_delta_cosine.tsv    cosine similarity between ID83 delta signatures (KO - WT rate per
                             bp) across contrasts, plain ("bp") and composition-adjusted
                             ("context"; see HANDOFF.md); plus the same on the 7 groups.

Bootstrap = resample samples with replacement within each arm, independently per contrast.
It measures sampling noise only - not study-to-study or batch variation.

    python scripts/04_analyze.py [--boot 1000] [--seed 1]
"""
import argparse
import csv
import json
import sys
import warnings
import zlib
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # mutspec/ sits next to this script
from mutspec.channels import SBS96, SBS6, ID83, ID7, id83_to_id7, sbs96_to_sbs6
from mutspec.config import load


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def cosine(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else np.nan


class Arm:
    """Per-sample count and denominator matrices for one genotype arm of one contrast."""

    def __init__(self, samples, counts, denom):
        self.samples = samples
        self.counts = counts          # samples x channels
        self.denom = denom            # samples x channels (opportunity x time, or exposure)

    def rate(self, idx=None):
        c = self.counts if idx is None else self.counts[idx]
        d = self.denom if idx is None else self.denom[idx]
        return c.sum(0) / d.sum(0)


def load_contrast(cfg, c):
    base = cfg.processed / c["id"]
    samples = {r["sample_id"]: r for r in read_tsv(base / "samples.tsv")}
    per_time = c.get("normalize") == "per_time"

    def tfac(s):
        if not per_time:
            return 1.0
        t = samples[s]["time"]
        if t in ("", "None", None):
            raise ValueError(f"{c['id']}: normalize=per_time but sample {s} has no time")
        return float(t)

    def arms(table, channels, denom_from):
        rows = read_tsv(base / table)
        idx = {ch: i for i, ch in enumerate(channels)}
        out = {}
        for gt in ("ko", "wt"):
            ss = [s for s, r in samples.items() if r["genotype"] == gt]
            pos = {s: i for i, s in enumerate(ss)}
            cnt = np.zeros((len(ss), len(channels)))
            den = np.zeros((len(ss), len(channels)))
            for r in rows:
                if r["sample_id"] in pos:
                    i, j = pos[r["sample_id"]], idx[r["channel"]]
                    cnt[i, j] = float(r["count"])
                    den[i, j] = denom_from(r) * tfac(r["sample_id"])
            out[gt] = Arm(ss, cnt, den)
        return out

    d = dict(cfg=c)
    if c.get("sbs6_only"):
        d["sbs6"] = arms("sbs6.tsv", SBS6, lambda r: float(r["opportunity"]))
    else:
        d["sbs96"] = arms("sbs96.tsv", SBS96, lambda r: float(r["opportunity"]))
        d["sbs6"] = collapse_sbs6(d["sbs96"])
    if c.get("indels"):
        d["id83"] = arms("id83.tsv", ID83,
                         lambda r: float(samples[r["sample_id"]]["exposure_bp"]))
    return d


def collapse_sbs6(arms96):
    groups = [[i for i, ch in enumerate(SBS96) if sbs96_to_sbs6(ch) == s] for s in SBS6]
    out = {}
    for gt, a in arms96.items():
        cnt = np.stack([a.counts[:, g].sum(1) for g in groups], 1)
        den = np.stack([a.denom[:, g].sum(1) for g in groups], 1)
        out[gt] = Arm(a.samples, cnt, den)
    return out


def boot_deltas(arms, B, rng):
    """Point delta and B bootstrap deltas (resampling samples within each arm)."""
    ko, wt = arms["ko"], arms["wt"]
    point = ko.rate() - wt.rate()
    draws = np.empty((B, len(point)))
    for b in range(B):
        i = rng.integers(0, len(ko.samples), len(ko.samples))
        j = rng.integers(0, len(wt.samples), len(wt.samples))
        with np.errstate(invalid="ignore", divide="ignore"):
            draws[b] = ko.rate(i) - wt.rate(j)
    return point, np.nan_to_num(draws)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    cfg = load()
    res = cfg.results
    res.mkdir(parents=True, exist_ok=True)
    # e20 port: one RNG per (table, contrast), seeded from --seed and the contrast id, so a contrast's
    # bootstrap draws do not depend on which other contrasts are configured (upstream used one RNG for all, in order).
    def rng_for(table, contrast):
        return np.random.default_rng([args.seed, zlib.crc32(f"{table}:{contrast}".encode())])

    data = {}
    for c in cfg.contrasts:
        if (cfg.processed / c["id"] / "samples.tsv").exists():
            data[c["id"]] = load_contrast(cfg, c)
        else:
            print(f"{c['id']}: no processed tables - skipped")
    meta = {k: dict(gene=v["cfg"]["gene"], species=v["cfg"]["species"],
                    normalize=v["cfg"].get("normalize", "per_sample"),
                    caveat=v["cfg"].get("caveat", "")) for k, v in data.items()}

    # ---- 1 & 2: SBS96 deltas and cosines --------------------------------------------
    sbs_delta_rows, sbs_point, sbs_draws = [], {}, {}
    for k, d in data.items():
        if "sbs96" not in d:
            continue
        p, dr = boot_deltas(d["sbs96"], args.boot, rng_for("sbs96", k))
        sbs_point[k], sbs_draws[k] = p, dr
        ko, wt = d["sbs96"]["ko"], d["sbs96"]["wt"]
        rk, rw = ko.rate(), wt.rate()
        lo, hi = np.percentile(dr, [2.5, 97.5], axis=0)
        for j, ch in enumerate(SBS96):
            sbs_delta_rows.append(dict(contrast=k, **meta[k], channel=ch,
                                       n_ko=int(ko.counts[:, j].sum()), n_wt=int(wt.counts[:, j].sum()),
                                       rate_ko=rk[j], rate_wt=rw[j], delta=p[j],
                                       delta_lo=lo[j], delta_hi=hi[j]))
    write(res / "sbs96_delta.tsv", sbs_delta_rows)

    def cosine_table(points, draws, label):
        rows = []
        for a, b in combinations_with_replacement(sorted(points), 2):
            cs = np.array([cosine(draws[a][i], draws[b][i]) for i in range(args.boot)])
            lo, hi = np.nanpercentile(cs, [2.5, 97.5]) if a != b else (np.nan, np.nan)
            rows.append(dict(metric=label, contrast_a=a, contrast_b=b,
                             gene_a=meta[a]["gene"], gene_b=meta[b]["gene"],
                             species_a=meta[a]["species"], species_b=meta[b]["species"],
                             same_gene=meta[a]["gene"] == meta[b]["gene"],
                             cosine=cosine(points[a], points[b]), ci_lo=lo, ci_hi=hi))
        return rows

    write(res / "sbs96_delta_cosine.tsv", cosine_table(sbs_point, sbs_draws, "SBS96 delta"))

    s6_point, s6_draws = {}, {}
    for k, d in data.items():
        s6_point[k], s6_draws[k] = boot_deltas(d["sbs6"], args.boot, rng_for("sbs6", k))
    write(res / "sbs6_delta_cosine.tsv", cosine_table(s6_point, s6_draws, "SBS6 delta"))

    # ---- 3: indel deltas -----------------------------------------------------------------
    id_keys = [k for k, d in data.items() if "id83" in d]
    id7_idx = [[i for i, ch in enumerate(ID83) if id83_to_id7(ch) == g] for g in ID7]
    to_id7 = lambda v: np.stack([v[..., ix].sum(-1) for ix in id7_idx], -1)
    genome_of = {k: data[k]["cfg"]["genome"] for k in id_keys}
    densities = {}
    for gname in sorted(set(genome_of.values())):
        gj = json.loads((cfg.processed / "genomes" / f"{gname}.json").read_text())
        densities[gname] = np.array([gj["id83_context"].get(ch, np.nan) / gj["total_bp"]
                                     for ch in ID83])
    # factor = genome's target density / mean over genomes (each genome counted once);
    # channels without a defined repeat target (NaN) are left unadjusted
    factors = {}
    if densities:
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mean_dens = np.nanmean(np.vstack(list(densities.values())), 0)
        factors = {k: np.where(np.isnan(densities[gn]), 1.0, densities[gn] / mean_dens)
                   for k, gn in genome_of.items()}

    id_point, id_draws, d83_rows, d7_rows = {}, {}, [], []
    for k in id_keys:
        p, dr = boot_deltas(data[k]["id83"], args.boot, rng_for("id83", k))
        id_point[k], id_draws[k] = p, dr
        ko, wt = data[k]["id83"]["ko"], data[k]["id83"]["wt"]
        rk, rw = ko.rate(), wt.rate()
        nk, nw = ko.counts.sum(0), wt.counts.sum(0)
        lo, hi = np.percentile(dr, [2.5, 97.5], axis=0)
        for j, ch in enumerate(ID83):
            d83_rows.append(dict(contrast=k, **meta[k], channel=ch, group=id83_to_id7(ch),
                                 n_ko=int(nk[j]), n_wt=int(nw[j]), rate_ko=rk[j], rate_wt=rw[j],
                                 delta=p[j], delta_lo=lo[j], delta_hi=hi[j],
                                 context_factor=factors[k][j]))
        p7, dr7 = to_id7(p), to_id7(dr)
        lo7, hi7 = np.percentile(dr7, [2.5, 97.5], axis=0)
        rk7, rw7, nk7, nw7 = to_id7(rk), to_id7(rw), to_id7(nk), to_id7(nw)
        for j, g in enumerate(ID7):
            d7_rows.append(dict(contrast=k, **meta[k], group=g,
                                n_ko=int(nk7[j]), n_wt=int(nw7[j]), rate_ko=rk7[j], rate_wt=rw7[j],
                                delta=p7[j], delta_lo=lo7[j], delta_hi=hi7[j]))
    write(res / "id83_delta.tsv", d83_rows)
    write(res / "id7_delta.tsv", d7_rows)

    # ---- 4: indel delta cosines (bp-normalised and composition-adjusted) ----------------
    if id_keys:
        # 1:Del:T:5 (A/T homopolymer 6+) dominates every MMR-deficient delta and pushes all
        # MSH2 ID83 cosines towards 1; the third variant drops it to show the rest.
        keep = np.array([ch != "1:Del:T:5" for ch in ID83], dtype=float)
        # both transforms are linear, so they apply to the deltas and their bootstrap draws
        variants = (("ID83 delta (per bp)", lambda k, v: v),
                    ("ID83 delta (context-adjusted)", lambda k, v: v / factors[k]),
                    ("ID83 delta (per bp, excl. 1:Del:T:5)", lambda k, v: v * keep),
                    ("ID7 delta (per bp)", lambda k, v: to_id7(v)))
        rows = []
        for label, tf in variants:
            rows += cosine_table({k: tf(k, v) for k, v in id_point.items()},
                                 {k: tf(k, v) for k, v in id_draws.items()}, label)
        write(res / "id83_delta_cosine.tsv", rows)

    summary = []
    for k, d in data.items():
        arms = d.get("sbs96") or d["sbs6"]
        summary.append(dict(contrast=k, **meta[k], study=d["cfg"]["study"],
                            n_ko=len(arms["ko"].samples), n_wt=len(arms["wt"].samples),
                            snv_ko=int(arms["ko"].counts.sum()), snv_wt=int(arms["wt"].counts.sum()),
                            indel_ko=int(d["id83"]["ko"].counts.sum()) if "id83" in d else "",
                            indel_wt=int(d["id83"]["wt"].counts.sum()) if "id83" in d else ""))
    write(res / "contrasts.tsv", summary)
    print(f"wrote results to {res}/")


if __name__ == "__main__":
    main()
