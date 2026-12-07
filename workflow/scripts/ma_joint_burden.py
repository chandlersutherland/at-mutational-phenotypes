"""MA-line burden from the joint genotyping (rule ma_joint_burden, workflow/rules/ma_lines.smk).

Mutation (Weng et al. 2019): site QD / AN already filtered and multiallelics split upstream; the allele is homozygous
(1/1) in exactly one line, carried (any GT with allele 1) by no other line, and that line's DP > min_dp_variant.
SNVs / indels are counted only inside the DupCaller SNV / indel callable BED (same region as the per-line callable
counts). Burden = n / callable_bp / generation with exact Poisson 95% CIs, in the column layout of
results/ma_lines/*_burden_dupcaller_dp3.tsv (trinucleotide-corrected columns NA) plus indel_callable_bp.
Test without snakemake: import the module and call main() with a mock object (input/output/params/log).
"""
import bisect
import gzip
import re

import numpy as np
import pandas as pd
from scipy.stats import chi2


def load_bed(path):
    iv = {}
    with open(path) as f:
        for line in f:
            c, s, e = line.split('\t')[:3]
            iv.setdefault(c, []).append((int(s), int(e)))
    out = {}
    for c, lst in iv.items():
        lst.sort()
        out[c] = (np.array([s for s, _ in lst]), np.array([e for _, e in lst]))
    return out


def in_bed(bed, chrom, pos1):
    if chrom not in bed:
        return False
    starts, ends = bed[chrom]
    i = bisect.bisect_right(starts, pos1 - 1) - 1  # 0-based position pos1-1 in [start, end)
    return i >= 0 and pos1 - 1 < ends[i]


def read_variants(path):
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n').lstrip('#').strip().split('\t')
        # bcftools -H names: '[1]CHROM', ..., '[7]SRRxxx:GT', ...
        names = [re.sub(r'^\[\d+\]', '', h) for h in header]
        samples = [n.split(':')[0] for n in names[6:]]
        for line in f:
            yield samples, line.rstrip('\n').split('\t')


def pois(n, bp, gen):
    n = np.asarray(n, float)
    lower = np.where(n == 0, 0.0, chi2.ppf(0.025, 2 * n) / 2) / bp / gen
    upper = (chi2.ppf(0.975, 2 * (n + 1)) / 2) / bp / gen
    return n / bp / gen, lower, upper


def main(sm):
    log = open(sm.log[0], 'w')
    accs = list(sm.params.accessions)
    min_dp = sm.params.min_dp_variant
    snv_bed, indel_bed = load_bed(sm.input.snv_bed), load_bed(sm.input.indel_bed)

    muts = []
    n_sites = 0
    for path in sm.input.variants:
        for samples, fld in read_variants(path):
            n_sites += 1
            chrom, pos, ref, alt = fld[0], int(fld[1]), fld[2], fld[3]
            carriers, homs = [], []
            for s, gd in zip(samples, fld[6:]):
                gt, _, dp = gd.partition(':')
                alleles = re.split(r'[/|]', gt)
                if '1' in alleles:
                    carriers.append(s)
                    if alleles == ['1', '1']:
                        homs.append((s, dp))
            if len(carriers) != 1 or len(homs) != 1:
                continue
            s, dp = homs[0]
            if dp in ('', '.') or int(dp) <= min_dp:
                continue
            kind = 'snv' if len(ref) == 1 and len(alt) == 1 else 'indel'
            if not in_bed(snv_bed if kind == 'snv' else indel_bed, chrom, pos):
                continue
            muts.append(dict(sra_accession=s, chrom=chrom, pos=pos, ref=ref, alt=alt, kind=kind, DP=int(dp),
                             QD=fld[4], AN=fld[5]))
    muts = pd.DataFrame(muts, columns=['sra_accession', 'chrom', 'pos', 'ref', 'alt', 'kind', 'DP', 'QD', 'AN'])
    muts.to_csv(sm.output.mutations, sep='\t', index=False)

    cal = pd.concat([pd.read_csv(p, sep='\t') for p in sm.input.callable])
    cal = cal.groupby(['kind', 'sra_accession'], as_index=False)['callable_bp'].sum()
    cal = cal.pivot(index='sra_accession', columns='kind', values='callable_bp')

    meta = pd.read_csv(sm.input.ma_lines, dtype=str).set_index('sra_accession')
    counts = (muts.groupby(['sra_accession', 'kind']).size().unstack(fill_value=0)
              .reindex(index=accs, columns=['snv', 'indel'], fill_value=0))
    rows = []
    for a in accs:
        gen = float(meta.loc[a, 'generation'])
        rows.append(dict(sra_accession=a, replicate=meta.loc[a, 'replicate'], generation=int(gen),
                         n_snvs=int(counts.loc[a, 'snv']),
                         callable_bp=int(cal.loc[a, 'snv']),
                         n_indels=int(counts.loc[a, 'indel']),
                         indel_callable_bp=int(cal.loc[a, 'indel'])))
    d = pd.DataFrame(rows)
    sb, sl, su = pois(d.n_snvs, d.callable_bp, d.generation)
    ib, il, iu = pois(d.n_indels, d.indel_callable_bp, d.generation)
    d = d.assign(snv_burden_uncorrected=sb, snv_lower_uncorrected=sl, snv_upper_uncorrected=su,
                 snv_mut_corrected=np.nan, snv_ref_total=d.callable_bp.astype(float),
                 snv_burden_corrected=np.nan, snv_lower_corrected=np.nan, snv_upper_corrected=np.nan,
                 indel_burden_uncorrected=ib, indel_lower_uncorrected=il, indel_upper_uncorrected=iu)
    cols = ['sra_accession', 'replicate', 'generation', 'n_snvs', 'callable_bp', 'snv_burden_uncorrected',
            'snv_lower_uncorrected', 'snv_upper_uncorrected', 'snv_mut_corrected', 'snv_ref_total',
            'snv_burden_corrected', 'snv_lower_corrected', 'snv_upper_corrected', 'n_indels',
            'indel_burden_uncorrected', 'indel_lower_uncorrected', 'indel_upper_uncorrected', 'indel_callable_bp']
    d[cols].to_csv(sm.output.burden, sep='\t', index=False)

    ge40 = d.callable_bp >= 40e6
    snv_rate = d.n_snvs[ge40].sum() / (d.callable_bp[ge40] * d.generation[ge40]).sum()
    indel_rate = d.n_indels[ge40].sum() / (d.indel_callable_bp[ge40] * d.generation[ge40]).sum()
    print(f'variant sites after QD/AN: {n_sites}; mutations: {len(muts)} '
          f'({(muts.kind == "snv").sum()} SNV, {(muts.kind == "indel").sum()} indel)', file=log)
    print(f'lines >= 40 Mb SNV-callable: {ge40.sum()} of {len(d)} | SNV {snv_rate:.3g} | indel {indel_rate:.3g} '
          f'(Weng 2019: SNV 6.95e-9, indel 1.30e-9)', file=log)
    print(f'all lines: SNV {d.n_snvs.sum() / (d.callable_bp * d.generation).sum():.3g} | '
          f'indel {d.n_indels.sum() / (d.indel_callable_bp * d.generation).sum():.3g}', file=log)
    log.close()


if 'snakemake' in globals():
    main(snakemake)  # noqa: F821
