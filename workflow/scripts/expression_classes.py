"""Gene expression classes over a set of atlas tissues -> one BED per class (rates are computed over these BEDs).

Expression: WT atlas (Mergner et al. 2020; long table with columns Gene, tissue, TPM). TPM is first averaged over the
replicate samples of each tissue.
  <set>_not        genes with tissue-mean TPM < threshold in EVERY tissue of the set (not expressed)
  <set>_q1..q4     every other gene, split into quartiles of its mean TPM across the set's tissues (q1 lowest)
Genes: atlas genes with an Araport11 'gene' row on the requested chromosomes. The span is that row's coordinates.

Snakemake inputs:  atlas (csv), gtf
           params: tissues (list of atlas 'tissue' strings), threshold (float), chroms (list), name (class prefix)
           output: tsv (one row per gene), not_bed, q1..q4 (BED6, 0-based half-open, name = gene_id)
"""
import csv
import gzip
import sys
from collections import defaultdict

import numpy as np

sm = snakemake  # noqa: F821  (injected by the snakemake script directive)
TISSUES = list(sm.params.tissues)
THRESH = float(sm.params.threshold)
CHROMS = list(sm.params.chroms)
NAME = sm.params.name
CLASSES = [f'{NAME}_not'] + [f'{NAME}_q{i}' for i in range(1, 5)]
log = open(sm.log[0], 'w')

acc = defaultdict(lambda: defaultdict(list))  # gene -> tissue -> [TPM per replicate sample]
with (gzip.open(sm.input.atlas, 'rt') if sm.input.atlas.endswith('.gz') else open(sm.input.atlas)) as fh:
    for r in csv.DictReader(fh):
        acc[r['Gene']][r['tissue']].append(float(r['TPM']))
atlas_tissues = {t for d in acc.values() for t in d}
missing = [t for t in TISSUES if t not in atlas_tissues]
if missing:
    sys.exit(f'tissues not in the atlas: {missing}')

spans = {}
with open(sm.input.gtf) as fh:
    for line in fh:
        f = line.rstrip('\n').split('\t')
        if len(f) == 9 and f[2] == 'gene' and f[0] in CHROMS:
            gid = f[8].split('gene_id "')[1].split('"')[0]
            spans[gid] = (f[0], int(f[3]), int(f[4]), f[6])

rows = []
for gid, d in acc.items():
    if gid not in spans:
        continue
    tmean = np.array([np.mean(d[t]) for t in TISSUES])  # every atlas gene has every tissue (checked below)
    assert len(tmean) == len(TISSUES), gid
    rows.append(dict(gene_id=gid, chrom=spans[gid][0], start=spans[gid][1], end=spans[gid][2], strand=spans[gid][3],
                     mean_tpm=float(tmean.mean()), max_tpm=float(tmean.max()),
                     expressed=bool((tmean >= THRESH).any())))

expr = np.array([r['mean_tpm'] for r in rows if r['expressed']])
cuts = np.quantile(expr, [0.25, 0.5, 0.75])
for r in rows:
    r['class'] = (f'{NAME}_not' if not r['expressed'] else
                  f'{NAME}_q{1 + int(np.searchsorted(cuts, r["mean_tpm"], side="right"))}')
rows.sort(key=lambda r: (r['chrom'], r['start'], r['gene_id']))

n = {k: sum(r['class'] == k for r in rows) for k in CLASSES}
print(f'{NAME}: {len(TISSUES)} tissues, threshold TPM {THRESH}; {len(rows)} genes '
      f'({len(acc) - len(rows)} atlas genes without a {"/".join(CHROMS)} gene row dropped)', file=log)
print(f'mean-TPM quartile cuts (expressed genes): {np.round(cuts, 3).tolist()}', file=log)
print('genes per class: ' + ', '.join(f'{k} {v}' for k, v in n.items()), file=log)

with open(sm.output.tsv, 'w') as fh:
    fh.write('gene_id\tchrom\tstart\tend\tstrand\tclass\tmean_tpm\tmax_tpm\n')
    for r in rows:
        fh.write(f'{r["gene_id"]}\t{r["chrom"]}\t{r["start"]}\t{r["end"]}\t{r["strand"]}\t{r["class"]}\t'
                 f'{r["mean_tpm"]:.4f}\t{r["max_tpm"]:.4f}\n')
BED_OUT = dict(zip(CLASSES, [sm.output.not_bed, sm.output.q1, sm.output.q2, sm.output.q3, sm.output.q4]))
for k in CLASSES:
    with open(BED_OUT[k], 'w') as fh:
        for r in rows:
            if r['class'] == k:   # GTF 1-based inclusive -> BED 0-based half-open
                fh.write(f'{r["chrom"]}\t{r["start"] - 1}\t{r["end"]}\t{r["gene_id"]}\t0\t{r["strand"]}\n')
