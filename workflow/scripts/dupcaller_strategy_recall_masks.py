"""Recall masks for a strategy with recurrence: recall (rule strategy_recall_masks_<name>).

Recurrent allele = (chrom, pos, ref, alt) PASS on Chr1-5 in >= 2 plants of the recurrence_from strategy's DupCaller
calls (libraries of one plant count once; uni-1D/+ reference-B rows lifted to TAIR10 first, unliftable rows dropped),
the same set the post-hoc 'posthoc' recurrence uses. Positions (0-based): SNV mask = recurrent SNV positions;
indel mask = recurrent SNV positions + every base of recurrent indels' REF span. Each plant's mask = its base
-m / -id BED (strategy snv_mask / indel_mask) + these positions; uni plants' masks are in reference-B coordinates,
so the positions are lifted TAIR10 -> B (positions in chain gaps dropped). Output: {out_dir}/[uniWs4/]{plant}_{snv,indel}.bed.gz
(+ .tbi), base BED lines kept as they are (incl. zero-length per-contig placeholders), plus recurrent_alleles.tsv.
"""
import gzip
import os
import subprocess
import sys
from collections import defaultdict

P = snakemake.params
sys.stderr = open(snakemake.log[0], 'w')
NUCLEAR = {f'Chr{i}' for i in range(1, 6)}

blk = []
if P.chain:
    t = q = 0
    for l in open(P.chain).read().split('\n')[1:]:
        f = l.split()
        if not f:
            continue
        s = int(f[0])
        blk.append((t, q, s))
        if len(f) == 3:
            t += s + int(f[1]); q += s + int(f[2])


def b_to_t(p0):
    for t0, q0, sz in blk:
        if q0 <= p0 < q0 + sz:
            return t0 + p0 - q0
    return None


def t_to_b(p0):
    for t0, q0, sz in blk:
        if t0 <= p0 < t0 + sz:
            return q0 + p0 - t0
    return None


plants, libs = defaultdict(set), defaultdict(set)
for lib in P.libraries:
    sid = lib['sample_id']
    for vcf in (f"{lib['src_dir']}/SBS/{sid}_sbs.vcf", f"{lib['src_dir']}/INDEL/{sid}_indel.vcf"):
        for line in open(vcf):
            if line[0] == '#':
                continue
            x = line.split('\t', 8)
            if x[6] != 'PASS' or x[0] not in NUCLEAR:
                continue
            pos = x[1]
            if lib['lift'] and x[0] == 'Chr1':
                p0 = b_to_t(int(pos) - 1)
                if p0 is None:
                    continue
                pos = str(p0 + 1)
            k = (x[0], pos, x[3], x[4])
            plants[k].add(lib['plant'])
            libs[k].add(sid)
recurrent = sorted((k for k, v in plants.items() if len(v) >= 2), key=lambda k: (k[0], int(k[1])))
with open(snakemake.output.alleles, 'w') as fh:
    fh.write('chrom\tpos\tref\talt\tn_plants\tplants\tlibraries\n')
    for k in recurrent:
        fh.write('\t'.join(k) + f'\t{len(plants[k])}\t{",".join(sorted(plants[k]))}\t{",".join(sorted(libs[k]))}\n')
add = {'snv': defaultdict(set), 'indel': defaultdict(set)}
for c, p, ref, alt in recurrent:
    p0 = int(p) - 1
    if len(ref) == 1 and len(alt) == 1:
        add['snv'][c].add(p0)
        add['indel'][c].add(p0)
    else:
        add['indel'][c].update(range(p0, p0 + len(ref)))
print(len(recurrent), 'recurrent alleles;', sum(map(len, add['snv'].values())), 'SNV bp,',
      sum(map(len, add['indel'].values())), 'indel bp', file=sys.stderr)

for key, base in P.base_masks.items():
    plant_path, kind = key.split('|')
    uni = plant_path.startswith('uniWs4/')
    rows = [l.rstrip('\n').split('\t')[:3] for l in gzip.open(base, 'rt') if l.strip()]
    n_new = 0
    for c, ps in add[kind].items():
        for p0 in ps:
            q = t_to_b(p0) if (uni and c == 'Chr1') else p0
            if q is None:
                continue
            rows.append([c, str(q), str(q + 1)])
            n_new += 1
    rows = sorted({tuple(r) for r in rows}, key=lambda r: (r[0], int(r[1]), int(r[2])))
    out = f'{P.out_dir}/{plant_path}_{kind}.bed'
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, 'w') as fh:
        fh.writelines('\t'.join(r) + '\n' for r in rows)
    subprocess.run(['bgzip', '-f', out], check=True)
    subprocess.run(['tabix', '-f', '-p', 'bed', out + '.gz'], check=True)
    print(f'{plant_path} {kind}: base {base}, +{n_new} recurrent positions', file=sys.stderr)
