"""Genic / TE / intergenic region BEDs from Araport11 (rule region_beds).
  genic       every GTF 'gene' row, BED6 (0-based; name = gene_id, score '.'), sorted by chrom / start / end
  TE          every 'transposable_element' row, BED6, in GTF order
  intergenic  the complement of genes + TEs over every chromosome of the .fai, BED3
"""
import re

sm = snakemake  # noqa: F821
clen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(sm.input.fai)}
genes, tes = [], []
for line in open(sm.input.gtf):
    f = line.rstrip('\n').split('\t')
    if len(f) != 9 or f[2] not in ('gene', 'transposable_element'):
        continue
    row = (f[0], int(f[3]) - 1, int(f[4]), re.search(r'gene_id "([^"]+)"', f[8]).group(1), '.', f[6])
    (genes if f[2] == 'gene' else tes).append(row)


def write(path, rows):
    with open(path, 'w') as fh:
        for r in rows:
            fh.write('\t'.join(map(str, r)) + '\n')


write(sm.output.genic, sorted(genes))
write(sm.output.te, tes)
inter = []
for c in clen:
    pos = 0
    for _, s, e, *_ in sorted(r for r in genes + tes if r[0] == c):
        if s > pos:
            inter.append((c, pos, s))
        pos = max(pos, e)
    if pos < clen[c]:
        inter.append((c, pos, clen[c]))
write(sm.output.intergenic, inter)
