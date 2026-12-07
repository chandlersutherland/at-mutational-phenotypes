"""Per-region SNV burden files of a strategy (Fig 2C / Fig 3F fold change input).

For each library in results/dupcaller/{seq_id}/<strat>/nuclear/{sid}/ and region in genic/intergenic/TE
(<REGION_DIR>/<region>.bed.gz), writes {sid}_sbs_burden_re_estimate_<region>.txt with the keys the
production dup_re_estimate_bed rule writes (Uncorrected burden / 95% bounds / mutation number = PASS
molecules in the region, duplex bases = summed SNV coverage over the region from the coverage cache
$COVCACHE/{sid}.npz). The post-hoc PoN mask covers ~0.06% of SNV
bases and is not subtracted from region denominators.
Also writes $COUNTS_OUT (sample_id, bed_name, n_unique): unique PASS SNV sites per region, for use_unique_sites()
in fig3_rate_helpers.R. Env: COVCACHE, REGIONS, REGION_DIR, UNIQUE, RECUR_BED, COUNTS_OUT.
Usage: python workflow/scripts/strategy_region_burden.py <strat> [sid ...]
"""
import csv
import glob
import gzip
import os
import sys

import numpy as np
from scipy.stats import chi2

STRAT = sys.argv[1]
SIDS = set(sys.argv[2:])
# optional env REGIONS (Fig 3): comma-separated <REGION_DIR>/<name>.bed.gz names
REGIONS = os.environ.get('REGIONS', 'genic,intergenic,TE').split(',')
CHROMS = [f'Chr{i}' for i in range(1, 6)]
masks = {}  # region -> chrom -> (starts, ends) of merged 0-based half-open intervals
for r in REGIONS:
    iv = {c: [] for c in CHROMS}
    with gzip.open(f"{os.environ['REGION_DIR']}/{r}.bed.gz", 'rt') as fh:
        for line in fh:
            c, s, e = line.split('\t')[:3]
            if c in iv:
                iv[c].append((int(s), int(e)))
    m = {}
    for c, v in iv.items():
        st, en = [], []
        for a, b in sorted(v):
            if st and a <= en[-1]:
                en[-1] = max(en[-1], b)
            else:
                st.append(a); en.append(b)
        m[c] = (np.array(st, np.int64), np.array(en, np.int64))
    masks[r] = m


def in_region(m, c, p0):
    st, en = m[c]
    i = np.searchsorted(st, p0, 'right') - 1
    return i >= 0 and p0 < en[i]


def load_recmask(strat):
    """recurrence position mask (v5_posthoc_to_strat.py 'recurmask'): {chrom: int array of 0-based SNV-mask positions}"""
    f = os.environ.get('RECUR_BED', '')   # post-hoc recurrence SNV mask BED of the strategy ('' = none)
    if not f or not os.path.exists(f):
        return {}
    d = {}
    for line in open(f):
        c, s, _ = line.split('\t')
        d.setdefault(c, []).append(int(s))
    return {c: np.array(v) for c, v in d.items()}

RECMASK = load_recmask(STRAT)  # drop coverage at recurrence-mask positions
rows = []
for d in sorted(glob.glob(f'results/dupcaller/*/{STRAT}/nuclear/KVKCS*')):
    sid = os.path.basename(d)
    if SIDS and sid not in SIDS:
        continue
    z = dict(np.load(os.environ.get('COVCACHE', 'results/dupcaller_v5/e20_nomask/masks/covcache') + f'/{sid}.npz'))
    for c, pos in RECMASK.items():
        z['snv_' + c] = z['snv_' + c].copy()
        z['snv_' + c][pos] = 0
    mol = []
    for line in open(f'{d}/{sid}_snv.vcf'):
        if line[0] != '#':
            x = line.split('\t')
            if x[6] == 'PASS' and x[0] in CHROMS:
                mol.append((x[0], int(x[1]) - 1, x[3], x[4]))
    cs = {c: np.concatenate(([0.0], np.cumsum(z['snv_' + c], dtype=np.float64))) for c in CHROMS}
    for r in REGIONS:
        m = masks[r]
        bases = sum(float((cs[c][np.minimum(m[c][1], len(cs[c]) - 1)] - cs[c][np.minimum(m[c][0], len(cs[c]) - 1)]).sum())
                    for c in CHROMS)
        inr = [k for k in mol if in_region(m, k[0], k[1])]
        if os.environ.get('UNIQUE') == '1':  # count each site once per library
            inr = list(set(inr))
        n = len(inr)
        lo = chi2.ppf(0.025, 2 * n) / 2 / bases if n else 0.0
        hi = chi2.ppf(0.975, 2 * (n + 1)) / 2 / bases
        with open(f'{d}/{sid}_sbs_burden_re_estimate_{r}.txt', 'w') as fh:
            fh.write(f'Uncorrected burden\t{n / bases:.7g}\nUncorrected burden 95% lower\t{lo:.7g}\n'
                     f'Uncorrected burden 95% upper\t{hi:.7g}\nUncorrected mutation number\t{n}\n'
                     f'duplex bases\t{bases:.0f}\n')
        rows.append((sid, r, len(set(inr))))
    print(sid, file=sys.stderr, flush=True)
with open(os.environ['COUNTS_OUT'], 'w') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['sample_id', 'bed_name', 'n_unique'])
    w.writerows(rows)
