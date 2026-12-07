"""Duplex depth over one gene in fixed bins, from a strategy's coverage cache (Supp Fig 5 UNI coverage panel).

uni-1D/+ libraries are called on reference B; their covcache is already lifted to TAIR10 (rule strategy_covcache).
Gene bases with no TAIR10 -> B chain block (B-only / Col-only sequence) are left out of their bins.
WT libraries: TAIR10 covcache as is. Depth = SNV duplex depth ((A+T+C+G)/3); per bin = mean over its bases.

Snakemake inputs:  uni (list of npz), wt (list of npz), chain (UCSC chain TAIR10 -> B)
           params: uni_ids, wt_ids (same order as the npz lists), chrom, start (1-based), end (inclusive), bin
           output: tsv (sample_id, track, bin_start, bin_mid, depth); track = 'uni-1D/+' or 'WT total'
"""
import numpy as np

sm = snakemake  # noqa: F821
CHROM, BIN = sm.params.chrom, int(sm.params.bin)
G0, G1 = int(sm.params.start) - 1, int(sm.params.end)  # 0-based half-open
L = G1 - G0

# TAIR10 bases inside a chain alignment block (the chain's target side is TAIR10)
in_b = np.zeros(L, bool)
t_pos = None
with open(sm.input.chain) as fh:
    for line in fh:
        f = line.split()
        if not f:
            continue
        if f[0] == 'chain':
            t_pos = int(f[5]) if f[2] == CHROM else None
            continue
        if t_pos is None:
            continue
        size = int(f[0])
        a, b = max(t_pos, G0), min(t_pos + size, G1)
        if a < b:
            in_b[a - G0:b - G0] = True
        t_pos += size + (int(f[1]) if len(f) > 1 else 0)


def binned(sid, track, arr, valid=None):
    out = []
    for b in range(0, L, BIN):
        seg = arr[b:b + BIN]
        if valid is not None:
            v = valid[b:b + BIN]
            if not v.any():
                continue
            seg = seg[v]
        out.append((sid, track, G0 + b, G0 + b + min(BIN, L - b) / 2, float(seg.mean())))
    return out


rows = []
for sid, npz in zip(sm.params.uni_ids, sm.input.uni):
    rows += binned(sid, 'uni-1D/+', np.load(npz)['snv_' + CHROM][G0:G1].astype(float), in_b)
for sid, npz in zip(sm.params.wt_ids, sm.input.wt):
    rows += binned(sid, 'WT total', np.load(npz)['snv_' + CHROM][G0:G1].astype(float))

with open(sm.output.tsv, 'w') as fh:
    fh.write('sample_id\ttrack\tbin_start\tbin_mid\tdepth\n')
    for r in rows:
        fh.write('%s\t%s\t%d\t%.1f\t%.4f\n' % r)
with open(sm.log[0], 'w') as fh:
    print(f'{CHROM}:{G0 + 1}-{G1}: {int(in_b.sum())} of {L} bases on reference B; {len(rows)} bin rows', file=fh)
