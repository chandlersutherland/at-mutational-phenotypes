"""Shared-across-tissue strat for Fig 2 from a strategy's --rescue calls.

For each Col-0 LD 15-x tissue library (leaf/pollen/root/seed) writes
results/dupcaller/{seq_id}/<out_strat>/nuclear/{sid}/{sid}_{snv,indel}.vcf =
  the main strat's rows (PASS / plant_dup), plus
  rescued rows where the allele-fraction filter was the only reason for failing, FILTER set to 'vaf_rescue', plus
 rows blocked only by the pon2 mask (DupCaller FILTER 'masked': LR and VAF checks passed),
  FILTER set to 'mask_rescue'.

A rescued row (FILTER duplex_vaf or masked in DupCaller's *_fail.vcf) is kept when
  - SNPM=0 (not in the Col-0 cohort germline VCF passed as -g), and
  - NOISEM=0, or the position is in the pon2 mask only because of this plant's own libraries
    (pon2 votes per library, so a mutation in several tissues of one plant masks itself, so own-plant votes are
    ignored). Votes come from results/dupcaller_v5_pon2_scan/merged.tsv.gz (SNV: position; indel: REF span).
Sites called in >= 2 plants are not removed here; fig2_E_read_vaf.R drops them (cross_individual_recurrent).
{sid}_coverage.bed.gz(.tbi) are symlinked from the coverage source (argument 5; the workflow passes the strategy's own
call unless shared_tissue.coverage_from is set). A masked call's coverage BED has no rows at masked positions, so a rescued site inside an own-plant PoN mask reads 0
duplex coverage and is dropped by fig2_E_read_vaf.R's coverage floor.

Usage: python shared_tissue_strat.py <main_strat> <out_strat> <calls_dir> <pon_votes|-> <coverage_calls_dir>
"""
import collections
import csv
import gzip
import os
import sys

# args 3-5 = DupCaller calls dir (with *_fail.vcf), PoN vote table ('-' = none: only NOISEM=0 rows rescued),
# coverage source calls dir
MAIN, OUT = sys.argv[1], sys.argv[2]
SRC = sys.argv[3] if len(sys.argv) > 3 else 'results/dupcaller_v5_pon2r'
VOTES = sys.argv[4] if len(sys.argv) > 4 else 'results/dupcaller_v5_pon2_scan/merged.tsv.gz'
COV_SRC = sys.argv[5] if len(sys.argv) > 5 else SRC
meta = [r for r in csv.DictReader(open('config/sample_file.csv'))
        if 'Col-0 LD 15' in r['individual'] and r['genotype'].strip() == 'Col-0 26' and r['day_length'] == 'LD'
        and r['tissue'] in ('leaf', 'pollen', 'root', 'seed') and r['seq_id'] != '20240809_Col_0_pilot']
TYPES = (('snv', 'SBS', 'sbs'), ('indel', 'INDEL', 'indel'))
RESCUE = {'duplex_vaf': 'vaf_rescue', 'masked': 'mask_rescue'}  # DupCaller FILTER -> label written here

# rescued candidate rows per library
cand = collections.defaultdict(list)  # (sid, type) -> rows
query = collections.defaultdict(set)  # (chrom, type) -> positions
for r in meta:
    sid = r['sample_id']
    for t, K, k in TYPES:
        for l in open(f"{SRC}/{r['seq_id']}/{sid}/{K}/{sid}_{k}_fail.vcf"):
            if l[0] == '#':
                continue
            x = l.rstrip('\n').split('\t')
            if x[6] not in RESCUE or 'SNPM=1' in x[7]:
                continue
            cand[(sid, t)].append(x)
            query[(x[0], t)].add(int(x[1]))

votes = collections.defaultdict(set)  # (chrom, type, pos) -> plants voting in pon2
with (gzip.open(VOTES, 'rt') if VOTES != '-' else open(os.devnull)) as fh:
    next(fh, None)
    for l in fh:
        c, p, ref, alt, kind, _, pl = l.rstrip('\n').split('\t')
        S = query.get((c, kind))
        if not S:
            continue
        p = int(p)
        for x in (range(p, p + 1) if kind == 'snv' else range(p, p + len(ref))):
            if x in S:
                votes[(c, kind, x)] |= {e.split('|')[0] for e in pl.split(';')}

summary = []
for r in meta:
    sid, plant = r['sample_id'], r['individual'].replace(' ', '_')
    out = f"results/dupcaller/{r['seq_id']}/{OUT}/nuclear/{sid}"
    os.makedirs(out, exist_ok=True)
    for t, K, k in TYPES:
        main = f"results/dupcaller/{r['seq_id']}/{MAIN}/nuclear/{sid}/{sid}_{t}.vcf"
        head, body = [], []
        for l in open(main):
            (head if l[0] == '#' else body).append(l)
        n_main = len(body)
        kept = set()
        for x in cand[(sid, t)]:
            v = votes.get((x[0], t, int(x[1])), set())
            if 'NOISEM=0' in x[7] or (v and v <= {plant}):
                x[6] = RESCUE[x[6]]
                body.append('\t'.join(x) + '\n')
                kept.add((x[0], x[1], x[3], x[4]))
        hi = next(i for i, l in enumerate(head) if l.startswith('#CHROM'))
        head.insert(hi, '##FILTER=<ID=vaf_rescue,Description="DupCaller --rescue row failing only the -maf allele-fraction '
                        'filter (duplex_vaf, SNPM=0, NOISEM=0 or pon2 mask voted only by this plant\'s libraries)">\n')
        head.insert(hi, '##FILTER=<ID=mask_rescue,Description="DupCaller --rescue row blocked only by the pon2 mask '
                        '(masked: LR and VAF checks passed, SNPM=0), mask voted only by this plant\'s libraries">\n')
        body.sort(key=lambda l: (l.split('\t', 2)[0], int(l.split('\t', 2)[1])))
        with open(f'{out}/{sid}_{t}.vcf', 'w') as fh:
            fh.writelines(head + body)
        summary.append((sid, r['tissue'], plant, t, n_main, len(body) - n_main, len(kept)))
    for ext in ('', '.tbi'):
        dst = f'{out}/{sid}_coverage.bed.gz{ext}'
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(os.path.abspath(f"{COV_SRC}/{r['seq_id']}/{sid}/{sid}_coverage.bed.gz{ext}"), dst)

print('sample_id\ttissue\tplant\ttype\tmain_rows\trescue_rows\trescue_sites')
for s in summary:
    print(*s, sep='\t')
