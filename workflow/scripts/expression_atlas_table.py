"""WT Col-0 expression atlas (Mergner et al. 2020, ArrayExpress E-MTAB-7978) as a long table for the expression-class
rules (rule expression_atlas_table).
Inputs:  abundance = RNAseq.gene.abundance.txt (gene TPM, rows AGI, one column per sample, e.g. AP-1)
         sdrf      = E-MTAB-7978.sdrf.txt (sample sheet; a sample's FASTQ names start with its column name)
Output:  csv.gz with columns sample, Gene, tissue, TPM; tissue = '<developmental stage>, <organism part>, <sampling site>'
         (e.g. 'adult, rosette leaf, rosette leaf 7'), the labels config expression_classes lists.
"""
import csv
import gzip

sm = snakemake  # noqa: F821
tissue = {}
with open(sm.input.sdrf) as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        sample = r['Scan Name'].split('_R')[0]
        t = ', '.join(r[f'Characteristics[{k}]'] for k in ('developmental stage', 'organism part', 'sampling site'))
        assert tissue.setdefault(sample, t) == t, sample
with open(sm.input.abundance) as fh, gzip.open(sm.output.table, 'wt') as out:
    rd = csv.reader(fh, delimiter='\t')
    samples = next(rd)[1:]
    missing = [s for s in samples if s not in tissue]
    assert not missing, f'samples without an SDRF row: {missing}'
    w = csv.writer(out, lineterminator='\n')
    w.writerow(['sample', 'Gene', 'tissue', 'TPM'])
    for row in rd:
        for s, v in zip(samples, row[1:]):
            w.writerow([s, row[0], tissue[s], v])
print(f'{len(samples)} samples, {len(set(tissue.values()))} tissues', file=open(sm.log[0], 'w'))
