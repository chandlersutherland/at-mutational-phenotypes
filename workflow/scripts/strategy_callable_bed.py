"""DupCaller-callable region of one strategy (rule strategy_callable_bed_<name>, workflow/rules/calling.smk),
for the MA-line reference band (ma_joint snv_callable_bed / indel_callable_bed).

Same idea as the old rule callable_bp_nanoseq (production nn_vcf_mask coverage, >= half of the Col-0 leaf libraries),
but from the strategy's own duplex coverage (coverage cache .npz: snv_<chrom> = (A+T+C+G)/3, indel_<chrom> = sum of the
16 indel columns; positions masked at call time, e.g. pon2, already have 0) and counted per PLANT:
a plant covers a position when any of its libraries has coverage > 0 there; a position is callable when
>= min_plants plants cover it (min_plants = int(n_plants * 0.5 + 0.5), the old rule's rounding). Positions of the
strategy's post-hoc recurrence mask (SNV mask for SNV, indel mask for indel) are removed, as from the burden
denominators. Output: merged 0-based BEDs + a summary (plants, libraries, threshold, callable bp per contig).

Local test: python strategy_callable_bed.py <params.json> (keys: libraries [{sample_id, plant, covcache}], contigs,
recur_snv, recur_indel, out_snv, out_indel, summary)
"""
import json
import sys
from collections import defaultdict

import numpy as np

if 'snakemake' in globals():
    P = dict(snakemake.params.items())
    P.update(out_snv=snakemake.output.snv, out_indel=snakemake.output.indel, summary=snakemake.output.summary)
    sys.stderr = open(snakemake.log[0], 'w')
else:
    P = json.load(open(sys.argv[1]))

libs = P['libraries']
contigs = P['contigs']
plants = defaultdict(list)
for lib in libs:
    plants[lib['plant']].append(lib['covcache'])
n_plants = len(plants)
min_plants = int(n_plants * 0.5 + 0.5)


def read_mask(path):
    m = defaultdict(list)
    if path:
        with open(path) as f:
            for line in f:
                c, s, e = line.split('\t')[:3]
                m[c].append((int(s), int(e)))
    return m


masks = {'snv': read_mask(P.get('recur_snv')), 'indel': read_mask(P.get('recur_indel'))}
caches = {p: [np.load(f) for f in files] for p, files in plants.items()}


def runs(keep):
    """0-based half-open intervals of True runs"""
    d = np.diff(np.concatenate(([0], keep.astype(np.int8), [0])))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


summary = []
outs = {'snv': open(P['out_snv'], 'w'), 'indel': open(P['out_indel'], 'w')}
for c in contigs:
    for kind in ('snv', 'indel'):
        count = None
        for p, zs in caches.items():
            cov = None
            for z in zs:
                a = z[f'{kind}_{c}'] > 0
                cov = a if cov is None else (cov | a)
            count = cov.astype(np.int16) if count is None else count + cov
        keep = count >= min_plants
        before = int(keep.sum())
        for s, e in masks[kind].get(c, []):
            keep[s:e] = False
        starts, ends = runs(keep)
        for s, e in zip(starts, ends):
            outs[kind].write(f'{c}\t{s}\t{e}\n')
        summary.append((c, kind, before, before - int(keep.sum()), int(keep.sum())))
for fh in outs.values():
    fh.close()

with open(P['summary'], 'w') as fh:
    fh.write(f'# plants {n_plants} (libraries {len(libs)}), callable = covered in >= {min_plants} plants\n')
    fh.write('# ' + '; '.join(f'{p}: {len(f)}' for p, f in sorted(plants.items())) + '\n')
    fh.write('contig\tkind\tcovered_bp\trecurrence_masked_bp\tcallable_bp\n')
    for r in summary:
        fh.write('\t'.join(map(str, r)) + '\n')
    for kind in ('snv', 'indel'):
        fh.write(f'total\t{kind}\t' + '\t'.join(str(sum(r[i] for r in summary if r[1] == kind)) for i in (2, 3, 4)) + '\n')
print(open(P['summary']).read(), file=sys.stderr)
