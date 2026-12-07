"""Merge the per-plant genome-wide PoN scans (rule dupcaller_v5_pon_scan_merge).

Each input table (rule dupcaller_v5_pon_scan) lists every non-reference allele with >= 2 alt molecules in one panel
plant: chrom, pos, ref, alt, alt molecules, depth (non-duplicate reads, BQ >= scan_min_bq, MAPQ >= min_mapq). A plant
passes an allele when alt >= scan_min_alt and alt >= scan_min_frac * depth. Output: one row per allele passed by at
least one plant, with the passing plants, so per-sample masks can leave the sample's own plant out:
chrom, pos, ref, alt, kind (snv/indel), n_plants, plants (plant=alt/depth, ';'-joined).

With params.member_plants (pon2: one table per library), each table is a library of the plant at the same index: an
entry is 'plant|library=alt/depth', and n_plants counts distinct plants, not passing libraries.
"""
import collections
import gzip
import sys

sys.stderr = open(snakemake.log[0], 'w')
PON = snakemake.params.pon
MEMBERS = list(snakemake.params.plants)
MEMBER_PLANTS = list(snakemake.params.get('member_plants', None) or MEMBERS)
LABELS = MEMBERS if MEMBER_PLANTS == MEMBERS else [f'{p}|{m}' for p, m in zip(MEMBER_PLANTS, MEMBERS)]

passing = collections.defaultdict(list)
for plant, path in zip(LABELS, snakemake.input.tables):
    n = 0
    with gzip.open(path, 'rt') as f:
        for line in f:
            chrom, pos, ref, alt, a, d = line.rstrip('\n').split('\t')
            a, d = int(a), int(d)
            if a >= PON['scan_min_alt'] and a >= PON['scan_min_frac'] * d:
                passing[(chrom, int(pos), ref, alt)].append(f'{plant}={a}/{d}')
                n += 1
    print(f'{plant}: {n} passing alleles', file=sys.stderr)

with gzip.open(snakemake.output.sites, 'wt') as out:
    out.write('chrom\tpos\tref\talt\tkind\tn_plants\tplants\n')
    for (chrom, pos, ref, alt), plants in sorted(passing.items()):
        kind = 'snv' if len(ref) == 1 and len(alt) == 1 else 'indel'
        n_plants = len({e.split('=', 1)[0].split('|', 1)[0] for e in plants})
        out.write(f'{chrom}\t{pos}\t{ref}\t{alt}\t{kind}\t{n_plants}\t{";".join(plants)}\n')
print(f'alleles passed by >= 1 plant: {len(passing)}', file=sys.stderr)
