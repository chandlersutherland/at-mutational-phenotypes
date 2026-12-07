"""Per-plant genome-wide PoN masks for DupCaller v5 -m / -id (rule dupcaller_v5_pon_mask).

A position is masked for a plant when >= scan_min_plants panel plants OTHER than that plant pass an allele there
(params.include_own, masks: pon_own: >= scan_min_plants panel plants including that plant, so every plant gets the
same mask) (merged.tsv.gz from dupcaller_v5_pon_scan_merge; pon: each plant's libraries pooled into one entry; pon2: one
'plant|library' entry per library, so scan_min_plants counts libraries). Every library of the
plant uses the same masks. SNV mask: the position, whatever the alt. Indel mask: the REF span of the indel allele, as
in the production not-private masks (make_not_private_bed.py). Both are bgzipped and tabix-indexed BEDs.

Every reference contig gets an entry: a contig with no masked position gets a zero-length placeholder (chrom 0 0),
which masks nothing. DupCaller fetches every -r contig from the -m/-id index and crashes on one the index lacks
("could not create iterator for region"), e.g. ChrC when no organelle site is masked.
"""
import collections
import gzip
import subprocess
import sys

sys.stderr = open(snakemake.log[0], 'w')
OWN = snakemake.wildcards.plant
MIN_PLANTS = snakemake.params.pon['scan_min_plants']
INCLUDE_OWN = snakemake.params.include_own
CONTIGS = [line.split('\t', 1)[0] for line in open(snakemake.input.fai)]

masked = {'snv': collections.defaultdict(set), 'indel': collections.defaultdict(set)}
with gzip.open(snakemake.input.sites, 'rt') as f:
    next(f)
    for line in f:
        chrom, pos, ref, alt, kind, _, plants = line.rstrip('\n').split('\t')
        # one vote per entry (plant, or library 'plant|library' in pon2); own = entries of this plant
        n = sum(INCLUDE_OWN or p.split('=', 1)[0].split('|', 1)[0] != OWN for p in plants.split(';'))
        if n >= MIN_PLANTS:
            start = int(pos) - 1
            masked[kind][chrom].update(range(start, start + (1 if kind == 'snv' else len(ref))))


def write_bed(kind, path):
    tmp = path[:-3]
    with open(tmp, 'w') as out:
        for chrom in sorted(set(CONTIGS) | set(masked[kind])):
            pos = sorted(masked[kind].get(chrom, ()))
            if not pos:
                out.write(f'{chrom}\t0\t0\n')
            for s in pos:
                out.write(f'{chrom}\t{s}\t{s + 1}\n')
    subprocess.run(['bgzip', '-f', tmp], check=True)
    subprocess.run(['tabix', '-f', '-p', 'bed', path], check=True)
    empty = [c for c in CONTIGS if not masked[kind].get(c)]
    print(f'{OWN} {kind}: {sum(map(len, masked[kind].values()))} masked bp; placeholder only: {empty}',
          file=sys.stderr)


write_bed('snv', snakemake.output.snv)
write_bed('indel', snakemake.output.indel)
