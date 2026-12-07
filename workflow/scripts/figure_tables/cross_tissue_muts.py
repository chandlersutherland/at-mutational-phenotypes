"""Cross-tissue shared-mutation tables of a strategy (one per Col-0 LD 15 plant).

Reads results/dupcaller/{seq_id}/<strat>/nuclear/{sid}/{sid}_{snv,indel}.vcf of the Col-0 LD 15-x tissue libraries
(leaf/pollen/root/seed). A site is called in a tissue if it has a row with FILTER PASS or plant_dup (plant_dup = the
per-plant unique filter kept the site in another tissue of the same plant; it is still a call in this tissue).
Recurrent (>= 2 plants) and PoN-masked rows are not calls. AC/DP = FORMAT of the first such row (identical across a
site's rows). Keeps sites called in >= 2 tissues of one plant.
Writes <out_dir>/cross_tissue_<strat>_<individual>.tsv (one per plant).
Usage: python workflow/scripts/figure_tables/cross_tissue_muts.py <strat> <out_dir>
"""
import csv
import glob
import os
import sys
from collections import defaultdict

strat = sys.argv[1]
OUT_DIR = sys.argv[2]   # results/strategy_tables
# env CALLED_FILTERS (comma list) adds FILTER values that count as calls, e.g. vaf_rescue (pon2r shared strat)
CALLED = {'PASS', 'plant_dup'} | set(filter(None, os.environ.get('CALLED_FILTERS', '').split(',')))
meta = [r for r in csv.DictReader(open('config/sample_file.csv'))
        if 'Col-0 LD 15' in r['individual'] and r['genotype'].strip() == 'Col-0 26' and r['day_length'] == 'LD'
        and r['tissue'] in ('leaf', 'pollen', 'root', 'seed') and r['seq_id'] != '20240809_Col_0_pilot']
by_ind = defaultdict(list)
for r in meta:
    ind = r['individual'].replace(' ', '_')
    for t in ('snv', 'indel'):
        path = glob.glob(f'results/dupcaller/{r["seq_id"]}/{strat}/nuclear/{r["sample_id"]}/{r["sample_id"]}_{t}.vcf')
        assert len(path) == 1, (r['sample_id'], t)
        seen = set()
        for l in open(path[0]):
            if l[0] == '#':
                continue
            x = l.rstrip('\n').split('\t')
            k = (x[0], int(x[1]), x[3], x[4])
            if x[6] not in CALLED or k in seen:
                continue
            seen.add(k)
            fmt = dict(zip(x[8].split(':'), x[9].split(':')))
            ac, dp = int(fmt['AC']), int(fmt['DP'])
            by_ind[ind].append(dict(chrom=k[0], pos=k[1], ref=k[2], alt=k[3], type=t, tissue=r['tissue'],
                                    ac=ac, dp=dp, vaf=ac / dp if dp > 0 else 0.0, sample_id=r['sample_id']))
cols = ['chrom', 'pos', 'ref', 'alt', 'type', 'tissue', 'ac', 'dp', 'vaf', 'n_tissues', 'tissues', 'individual']
for ind, rows in sorted(by_ind.items()):
    tis = defaultdict(set)
    for r in rows:
        tis[(r['chrom'], r['pos'], r['ref'], r['alt'], r['type'])].add(r['tissue'])
    out = []
    for r in rows:
        s = tis[(r['chrom'], r['pos'], r['ref'], r['alt'], r['type'])]
        if len(s) >= 2:
            out.append(dict(r, n_tissues=len(s), tissues=','.join(sorted(s)), individual=ind))
    out.sort(key=lambda r: (r['chrom'], r['pos'], r['ref'], r['alt'], r['type'], r['tissue']))
    fn = f'{OUT_DIR}/cross_tissue_{strat}_{ind}.tsv'
    with open(fn, 'w') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(out)
    n_sites = len({(r['chrom'], r['pos'], r['ref'], r['alt'], r['type']) for r in out})
    print(ind, 'calls', len(rows), 'shared sites (>=2 tissues)', n_sites, '->', fn)
