"""Tissue-matched expression classes for the WT per-tissue SNV-rate analysis.

Same rule as workflow/scripts/leaf_expr_quantile_classes.py (Fig 3G leaf classes), per sequenced tissue, using the
matching WT atlas samples (rule expression_atlas_table, Mergner et al. 2020):
  leaf    14 adult rosette-leaf samples ('adult, rosette leaf, ...'; identical to the leaf_* classes)
  root    'adult, root, not applicable' (1 sample; seedling root tips and root cell culture not used)
  pollen  'flower stage 15, pollen, not applicable' (1 sample)
  seed    embryo stages 6-10 + dry seed (6 samples: seed development to maturity; imbibed seed and whole
          siliques not used)
  <t>_not      TPM < 1 in every matched sample
  <t>_q1..q4   other genes split into quartiles of mean matched TPM (q1 lowest)
Gene set and spans from the shoot expression-class table (rule expression_classes).
Output (tab): gene_id, chrom, start, end, class (placeholder), <t>_mean_tpm, <t>_max_tpm, and TRUE/FALSE columns
<t>_not, <t>_q1..q4 for every tissue (read by strategy_gene_class_counts.py via GC_CLASSES_TSV + GC_CLASSES).
Usage: python workflow/scripts/tissue_matched_expr_classes.py <out.tsv> <spans.tsv> <atlas.csv(.gz)>
"""
import csv
import gzip
import sys
from collections import defaultdict

import numpy as np

OUT = sys.argv[1]
# gene set + spans (gene_id/chrom/start/end): the shoot expression-class table (rule expression_classes)
SPANS = sys.argv[2] if len(sys.argv) > 2 else 'output/figures/inputs/fig4_constitutive_expr_classes.tsv'
# atlas: Mergner 2020 E-MTAB-7978 long table (rule expression_atlas_table), gzip or plain
ATLAS = sys.argv[3] if len(sys.argv) > 3 else 'data/all_gene_multi_tissue_tpm.csv'
THRESH = 1.0
SETS = {
    'leaf': lambda t: t.startswith('adult, rosette leaf,'),
    'root': lambda t: t == 'adult, root, not applicable',
    'pollen': lambda t: t == 'flower stage 15, pollen, not applicable',
    'seed': lambda t: t.startswith('embryo stage ') or t == 'dry seed stage, seed, not applicable',
}
N_EXPECT = {'leaf': 14, 'root': 1, 'pollen': 1, 'seed': 6}

tpm = {k: defaultdict(dict) for k in SETS}  # tissue -> gene -> sample -> TPM
labels = {k: set() for k in SETS}
with (gzip.open(ATLAS, 'rt') if ATLAS.endswith('.gz') else open(ATLAS)) as fh:
    for r in csv.DictReader(fh):
        for k, f in SETS.items():
            if f(r['tissue']):
                tpm[k][r['Gene']][r['sample']] = float(r['TPM'])
                labels[k].add(r['tissue'])
samples = {k: sorted({s for d in tpm[k].values() for s in d}) for k in SETS}
for k in SETS:
    assert len(samples[k]) == N_EXPECT[k], (k, samples[k])
    print(f'{k}: {len(samples[k])} samples; {sorted(labels[k])}', file=sys.stderr)

rows = [dict(gene_id=g['gene_id'], chrom=g['chrom'], start=g['start'], end=g['end'], **{'class': 'see_columns'})
        for g in csv.DictReader(open(SPANS), delimiter='\t')]
cols = []
for k in SETS:
    for r in rows:
        v = np.array([tpm[k][r['gene_id']].get(s, np.nan) for s in samples[k]])
        assert not np.isnan(v).any(), (k, r['gene_id'])
        r[f'{k}_mean_tpm'], r[f'{k}_max_tpm'] = float(v.mean()), float(v.max())
    expr = np.array([r[f'{k}_mean_tpm'] for r in rows if r[f'{k}_max_tpm'] >= THRESH])
    cuts = np.quantile(expr, [0.25, 0.5, 0.75])
    cls = [f'{k}_not'] + [f'{k}_q{i}' for i in range(1, 5)]
    for r in rows:
        c = cls[0] if r[f'{k}_max_tpm'] < THRESH else f'{k}_q{1 + int(np.searchsorted(cuts, r[f"{k}_mean_tpm"], side="right"))}'
        for x in cls:
            r[x] = 'TRUE' if x == c else 'FALSE'
    print(f'{k}: not expressed {sum(r[cls[0]] == "TRUE" for r in rows)}; quartile cuts {np.round(cuts, 2).tolist()}; '
          + ', '.join(f'{x} {sum(r[x] == "TRUE" for r in rows)}' for x in cls[1:]), file=sys.stderr)
    cols += [f'{k}_mean_tpm', f'{k}_max_tpm'] + cls

with open(OUT, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['gene_id', 'chrom', 'start', 'end', 'class'] + cols, delimiter='\t')
    w.writeheader()
    w.writerows(rows)
