"""uni-1D/+ masks on reference B (TAIR10 with the Chr1 UNI block replaced by Ws-4) for DupCaller v5 -m / -id
(rule dupcaller_v5_uniws_mask).

1. The plant's genome-wide PoN masks (TAIR10 coordinates) are lifted to B through the TAIR10 -> B chain; positions
   in TAIR10 sequence with no B counterpart are dropped. Contigs not in the chain are identical in both references.
2. Alleles from the B-block PoN scan (uni plants' B BAMs, block only; uniWs4/merged.tsv.gz) passed by >=
   scan_min_plants plants (own plant counted with masks: pon_own, else left out) are added in B coordinates: SNV =
   the position, indel = the REF span, as in dupcaller_v5_pon_mask.py.
3. dupcaller_v5.uni_ws.exclude_regions (non-Col fragments outside the haplotype-split Chr1 block, B coordinates,
   0-based half-open) are added to BOTH the SNV and the indel mask, so nothing is called there.

Every contig of B gets an entry (zero-length placeholder when empty), as in dupcaller_v5_pon_mask.py.
"""
import bisect
import collections
import gzip
import subprocess
import sys

sys.stderr = open(snakemake.log[0], 'w')
CONTIGS = [line.split('\t', 1)[0] for line in open(snakemake.input.fai)]


def load_chain(path):
    """chrom -> (sorted target block starts, [(t_start, q_start, size)]); single + strand chain per chrom."""
    chains, cur = {}, None
    for line in open(path):
        f = line.split()
        if not f:
            continue
        if f[0] == 'chain':
            assert f[4] == '+' and f[9] == '+', 'only + strand chains supported'
            assert f[2] == f[7] and f[2] not in chains, 'one chain per chrom, same name in both references'
            cur, t, q = [], int(f[5]), int(f[10])
            chains[f[2]] = cur
            continue
        size = int(f[0])
        cur.append((t, q, size))
        if len(f) == 3:
            t, q = t + size + int(f[1]), q + size + int(f[2])
    return {c: ([b[0] for b in bl], bl) for c, bl in chains.items()}


CHAIN = load_chain(snakemake.input.chain)


def lift(chrom, p0):
    """0-based TAIR10 position -> 0-based B position, or None if it falls in a chain gap."""
    if chrom not in CHAIN:
        return p0
    starts, blocks = CHAIN[chrom]
    i = bisect.bisect_right(starts, p0) - 1
    if i < 0:
        return None
    t, q, size = blocks[i]
    return q + p0 - t if p0 < t + size else None


EXCLUDE = collections.defaultdict(list)
for r in snakemake.params.exclude_regions:
    chrom, span = r.split(':')
    s, e = (int(x.replace(',', '')) for x in span.split('-'))
    EXCLUDE[chrom].append((s, e))


def in_exclude(chrom, p):
    return any(s <= p < e for s, e in EXCLUDE.get(chrom, ()))


OWN = snakemake.wildcards.plant
B_SITES = {'snv': collections.defaultdict(set), 'indel': collections.defaultdict(set)}
with gzip.open(snakemake.input.b_sites, 'rt') as f:
    next(f)
    for line in f:
        chrom, p1, ref, alt, kind, _, plants = line.rstrip('\n').split('\t')
        n = sum(snakemake.params.include_own or p.split('=', 1)[0] != OWN for p in plants.split(';'))
        if n >= snakemake.params.pon['scan_min_plants']:
            start = int(p1) - 1
            B_SITES[kind][chrom].update(range(start, start + (1 if kind == 'snv' else len(ref))))


def build(kind, src, path):
    pos, n_in, n_gap = collections.defaultdict(set), 0, 0
    with gzip.open(src, 'rt') as f:
        for line in f:
            chrom, s, e = line.split('\t')[:3]
            for p in range(int(s), int(e)):
                n_in += 1
                b = lift(chrom, p)
                if b is None:
                    n_gap += 1
                elif not in_exclude(chrom, b):
                    pos[chrom].add(b)
    n_lift = sum(map(len, pos.values()))
    n_b = 0
    for chrom, ps in B_SITES[kind].items():
        new = {p for p in ps if not in_exclude(chrom, p)} - pos[chrom]
        n_b += len(new)
        pos[chrom] |= new
    tmp = path[:-3]
    with open(tmp, 'w') as out:
        for chrom in CONTIGS:
            rows = [(s, e) for s, e in EXCLUDE.get(chrom, ())] + [(p, p + 1) for p in pos.get(chrom, ())]
            if not rows:
                out.write(f'{chrom}\t0\t0\n')
            for s, e in sorted(rows):
                out.write(f'{chrom}\t{s}\t{e}\n')
    subprocess.run(['bgzip', '-f', tmp], check=True)
    subprocess.run(['tabix', '-f', '-p', 'bed', path], check=True)
    excl = sum(e - s for v in EXCLUDE.values() for s, e in v)
    print(f'{snakemake.wildcards.plant} {kind}: {n_in} PoN bp in, {n_gap} in chain gaps (dropped), '
          f'{n_lift} lifted outside exclude regions; + {n_b} new bp from the B-block scan; + {excl} bp exclude regions',
          file=sys.stderr)


build('snv', snakemake.input.snv, snakemake.output.snv)
build('indel', snakemake.input.indel, snakemake.output.indel)
