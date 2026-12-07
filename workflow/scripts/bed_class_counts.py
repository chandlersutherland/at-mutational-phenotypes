"""Per-library SNV counts and duplex bases inside each region BED (e.g. the expression-class BEDs).

For every library and BED:
  n_molecules   PASS rows of {sid}_snv.vcf inside the BED (one row per duplex molecule)
  n_unique      unique PASS positions of {sid}_snv_pass.vcf inside the BED
  duplex_bases  DupCaller SNV duplex coverage summed over the union of the BED's intervals (each base once)
Coverage: the strategy's covcache ({sid}.npz, arrays snv_<chrom>), nuclear chromosomes only.

Snakemake inputs:  snv (list), snv_pass (list), covcache (list of npz, same order), beds (list), fai
           params: sids (list, same order as the VCF lists), bed_names (list, same order as beds), chroms (list)
           output: tsv (sample_id, bed_name, n_molecules, n_unique, duplex_bases)
"""
import numpy as np

sm = snakemake  # noqa: F821
CHROMS = list(sm.params.chroms)
clen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(sm.input.fai)}


def bed_mask(path):
    m = {c: np.zeros(clen[c], bool) for c in CHROMS}
    for line in open(path):
        f = line.split('\t')
        if f[0] in m:
            m[f[0]][int(f[1]):int(f[2])] = True
    return m


def pass_sites(path, unique):
    out = []
    for line in open(path):
        if line[0] != '#':
            x = line.split('\t', 7)
            if x[6] == 'PASS' and x[0] in CHROMS:
                out.append((x[0], int(x[1]) - 1))
    return sorted(set(out)) if unique else out


masks = {name: bed_mask(path) for name, path in zip(sm.params.bed_names, sm.input.beds)}
with open(sm.output.tsv, 'w') as out, open(sm.log[0], 'w') as log:
    out.write('sample_id\tbed_name\tn_molecules\tn_unique\tduplex_bases\n')
    for sid, snv, snv_pass, cc in zip(sm.params.sids, sm.input.snv, sm.input.snv_pass, sm.input.covcache):
        z = np.load(cc)
        cov = {c: z['snv_' + c] for c in CHROMS}
        mol, uni = pass_sites(snv, False), pass_sites(snv_pass, True)
        for name, m in masks.items():
            out.write(f'{sid}\t{name}\t{sum(m[c][p] for c, p in mol)}\t{sum(m[c][p] for c, p in uni)}\t'
                      f'{sum(int(cov[c][m[c]].sum(dtype=np.int64)) for c in CHROMS)}\n')
        print(sid, file=log, flush=True)
