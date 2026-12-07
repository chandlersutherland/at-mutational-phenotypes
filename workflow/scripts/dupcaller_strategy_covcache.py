"""Coverage cache for one library of the final call-time run (results/dupcaller_v5_ponmask_own), same format as
v5_mask_compare_covcache.py (npz arrays snv_<chrom> = (A+T+C+G)/3, indel_<chrom> = sum of 16 indel columns, TAIR10
chromosome lengths). Optional 4th arg = chain (TAIR10 -> reference B, Chr1 only) for uni-1D/+ libraries called on B:
Chr1 rows are lifted B -> TAIR10, rows in B-only sequence are dropped (their coverage is reported).
Usage: python v5_ponown_covcache.py <coverage.bed.gz> <TAIR10.fa.fai> <out.npz> [chain]
"""
import os
import sys

import numpy as np
import pandas as pd

bed, fai, out = sys.argv[1:4]
chain = sys.argv[4] if len(sys.argv) > 4 else None
clen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
blk = None
if chain:
    t = q = 0
    rows = []
    for l in open(chain).read().split('\n')[1:]:
        f = l.split()
        if not f:
            continue
        s = int(f[0])
        rows.append((t, q, s))
        if len(f) == 3:
            t += s + int(f[1]); q += s + int(f[2])
    blk = np.array(rows, dtype=np.int64)  # sorted by q


def lift(pos):  # 0-based B -> 0-based TAIR10, -1 if in a gap
    i = np.searchsorted(blk[:, 1], pos, side='right') - 1
    ok = (i >= 0) & (pos < blk[np.maximum(i, 0), 1] + blk[np.maximum(i, 0), 2])
    j = np.maximum(i, 0)
    return np.where(ok, blk[j, 0] + (pos - blk[j, 1]), -1)


arr = {}
for c in clen:
    arr['snv_' + c] = np.zeros(clen[c], np.float32)
    arr['indel_' + c] = np.zeros(clen[c], np.float32)
dt = {0: str, 1: np.int64, 2: np.int64}
dt.update({i: np.float32 for i in range(3, 23)})
dropped = 0.0
for ch in pd.read_csv(bed, sep='\t', header=None, usecols=list(range(23)), dtype=dt, chunksize=4_000_000):
    for c, g in ch.groupby(0, sort=False):
        if c not in clen:
            continue
        pos = g[1].to_numpy()
        v = g.iloc[:, 3:].to_numpy(np.float32)
        snv, ind = v[:, :4].sum(1) / 3, v[:, 4:].sum(1)
        if blk is not None and c == 'Chr1':
            pos = lift(pos)
            keep = pos >= 0
            dropped += float(snv[~keep].sum(dtype=np.float64))
            pos, snv, ind = pos[keep], snv[keep], ind[keep]
        arr['snv_' + c][pos] = snv
        arr['indel_' + c][pos] = ind
tmp = out + '.tmp.npz'
np.savez_compressed(tmp, **arr)
os.replace(tmp, out)
tot = sum(float(arr['snv_' + c].sum(dtype=np.float64)) for c in clen)
print(f'{os.path.basename(out)} snv_total {tot:.6g} dropped_unliftable_snv {dropped:.6g}')
