"""Observed / expected SNVs per region (genic, intergenic, TE), expected from trinucleotide composition.

Per library: callable_c(R) = summed v5 SNV duplex coverage (covcache snv = (A+T+C+G)/3 per base, nuclear Chr1-5)
over positions in region R whose pyrimidine-folded reference trinucleotide is c (32 contexts; positions with
N skipped). Genome-wide rate_c = (unique PASS SNV sites at context c, whole nuclear genome) / callable_c(genome).
expected(R) = sum_c rate_c x callable_c(R); observed(R) = unique PASS SNV sites in R.
So O/E > 1 = region more mutated than its sequence composition (and coverage) predicts, at the library's own
context-specific rates. Sites/positions in overlapping region BEDs count in each. Post-hoc PoN mask (~0.06% of
SNV bases) not subtracted from callable counts.
Inputs: results/dupcaller/{seq_id}/<strat>/nuclear/{sid}/{sid}_snv_pass.vcf, coverage caches $COVCACHE/{sid}.npz,
$REGION_DIR/{genic,intergenic,TE}.bed.gz, optional post-hoc recurrence mask $RECUR_BED.
Output: $OE_OUT (sample_id, region, observed, expected, oe, callable_bp).
Usage: python workflow/scripts/strategy_region_oe.py <strat> sid ...
"""
import glob
import gzip
import os
import sys

import numpy as np

STRATS = sys.argv[1].split(',')
SIDS = sys.argv[2:]
REGIONS = ['genic', 'intergenic', 'TE']
CHROMS = [f'Chr{i}' for i in range(1, 6)]

# reference -> per-position pyrimidine context index (0-31, -1 = undefined)
code = np.full(256, 4, np.int8)
for i, b in enumerate('ACGT'):
    code[ord(b)] = i
    code[ord(b.lower())] = i
seq = {}
name, buf = None, []
for line in open('data/Athaliana_447_TAIR10.fa'):
    if line[0] == '>':
        if name in CHROMS:
            seq[name] = code[np.frombuffer(''.join(buf).encode(), np.uint8)]
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name in CHROMS:
    seq[name] = code[np.frombuffer(''.join(buf).encode(), np.uint8)]
B = 'ACGT'
COMP = str.maketrans('ACGT', 'TGCA')
CTX = sorted({(t if t[1] in 'CT' else t.translate(COMP)[::-1]) for t in
              (a + b + c for a in B for b in B for c in B)})
lut = np.full(125, -1, np.int16)
for l in range(4):
    for m in range(4):
        for r in range(4):
            t = B[l] + B[m] + B[r]
            p = t if t[1] in 'CT' else t.translate(COMP)[::-1]
            lut[l * 25 + m * 5 + r] = CTX.index(p)
ctx = {}
for c, s in seq.items():
    k = np.full(len(s), -1, np.int16)
    k[1:-1] = lut[s[:-2].astype(np.int16) * 25 + s[1:-1] * 5 + s[2:]]
    k[1:-1][(s[:-2] == 4) | (s[1:-1] == 4) | (s[2:] == 4)] = -1
    ctx[c] = k
masks = {}
for r in REGIONS:
    m = {c: np.zeros(len(seq[c]), bool) for c in CHROMS}
    with gzip.open(f"{os.environ['REGION_DIR']}/{r}.bed.gz", 'rt') as fh:
        for line in fh:
            c, s, e = line.split('\t')[:3]
            if c in m:
                m[c][int(s):int(e)] = True
    masks[r] = m
print('reference + regions loaded', file=sys.stderr, flush=True)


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

RECMASK = {st: load_recmask(st) for st in STRATS}  # per-strat coverage removal
out = {st: [] for st in STRATS}
for sid in SIDS:
    z = np.load(os.environ.get('COVCACHE', 'results/dupcaller_v5/e20_nomask/masks/covcache') + f'/{sid}.npz')
    call_g = np.zeros(32)
    call_r = {r: np.zeros(32) for r in REGIONS}
    for c in CHROMS:
        cov, k = z['snv_' + c].astype(np.float64), ctx[c]
        ok = k >= 0
        call_g += np.bincount(k[ok], weights=cov[ok], minlength=32)
        for r in REGIONS:
            sel = ok & masks[r][c]
            call_r[r] += np.bincount(k[sel], weights=cov[sel], minlength=32)
    for st in STRATS:
        # callable counts minus coverage at this strat's recurrence-mask positions, by context
        cg, cr = call_g.copy(), {r: v.copy() for r, v in call_r.items()}
        for c, pos in RECMASK[st].items():
            k, cov = ctx[c][pos], z['snv_' + c][pos].astype(np.float64)
            ok = k >= 0
            cg -= np.bincount(k[ok], weights=cov[ok], minlength=32)
            for r in REGIONS:
                sel = ok & masks[r][c][pos]
                cr[r] -= np.bincount(k[sel], weights=cov[sel], minlength=32)
        vcf = glob.glob(f'results/dupcaller/*/{st}/nuclear/{sid}/{sid}_snv_pass.vcf')
        assert len(vcf) == 1, (st, sid)
        sites = []
        for line in open(vcf[0]):
            if line[0] != '#':
                x = line.split('\t')
                if x[6] == 'PASS' and x[0] in CHROMS:
                    p = int(x[1]) - 1
                    if ctx[x[0]][p] >= 0:
                        sites.append((x[0], p, int(ctx[x[0]][p])))
        obs_g = np.bincount([s[2] for s in sites], minlength=32)
        rate = np.divide(obs_g, cg, out=np.zeros(32), where=cg > 0)
        for r in REGIONS:
            o = sum(masks[r][s[0]][s[1]] for s in sites)
            e = float((rate * cr[r]).sum())
            out[st].append((sid, r, int(o), e, o / e if e > 0 else float('nan'), cr[r].sum()))
    print(sid, file=sys.stderr, flush=True)
for st in STRATS:
    with open(os.environ['OE_OUT'], 'w') as fh:
        fh.write('sample_id\tregion\tobserved\texpected\toe\tcallable_bp\n')
        for row in out[st]:
            fh.write('%s\t%s\t%d\t%.6g\t%.4g\t%.6g\n' % row)
