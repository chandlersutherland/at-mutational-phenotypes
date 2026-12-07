"""Per-library SNV counts and duplex bases in gene-expression classes of a strategy (Supp Fig 3E input).

  n_molecules        PASS rows of {sid}_snv.vcf inside the class (union of its genes)
  n_unique           unique PASS sites of {sid}_snv_pass.vcf inside the class
  duplex_bases       summed v5 SNV coverage x number of class genes covering each base (overlapping genes count
                     once each, as in production)
  duplex_bases_union summed v5 SNV coverage over the union of the class's genes
Coverage = $COVCACHE/{sid}.npz (snv_<chrom>, nuclear Chr1-5). Classes: $GC_CLASSES_TSV, a class column and / or
logical class columns. Output: $GC_OUT.
Usage: python workflow/scripts/strategy_gene_class_counts.py <strat> sid ...

Optional env
  DEFENSE_SETS  gene_id/set table (defense_pathway_mutations_<strat>_gene_sets.tsv); defense = union of every set
                (NLR, PRR, PR genes, 7 GO defense/immune/response terms). Adds three non-overlapping classes:
                  never_shoot_nodef   never_shoot minus defense genes
                  defense             defense genes (any atlas class; spans from the classes table, else
                                      $GENES_BED)
                  constitutive_nodef  constitutive minus defense genes
  GC_CLASSES    comma list of classes to count (default: the six above, without the defense classes)
  GC_CLASSES_TSV  class table
  GC_OUT        output path (one strategy only)
"""
import csv
import glob
import os
import sys

import numpy as np

STRATS = sys.argv[1].split(',')
SIDS = sys.argv[2:]
CHROMS = [f'Chr{i}' for i in range(1, 6)]
CLS = ['never_all54', 'never_shoot', 'variable', 'leaf', 'constitutive', 'constitutive_ge5']  # leaf: TPM >= 1 in all 14 rosette leaves, not constitutive
clen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open('data/Athaliana_447_TAIR10.fa.fai')}

CLS = os.environ['GC_CLASSES'].split(',') if os.environ.get('GC_CLASSES') else CLS

# GC_CLASSES_TSV (Fig 3G leaf-expression quartiles): another class table with the same gene_id/chrom/
# start/end columns; any class given in GC_CLASSES that is a TRUE/FALSE column of it is read from that column
CLASSES_TSV = os.environ.get('GC_CLASSES_TSV', 'output/figures/inputs/fig4_constitutive_expr_classes.tsv')
genes = list(csv.DictReader(open(CLASSES_TSV), delimiter='\t'))
defense = set()
if os.environ.get('DEFENSE_SETS'):
    keep = os.environ.get('DEFENSE_KEEP')  # comma list of set names to use ('NLR,PR gene'); default all
    keep = set(keep.split(',')) if keep else None
    defense = {r['gene_id'] for r in csv.DictReader(open(os.environ['DEFENSE_SETS']), delimiter='\t')
               if keep is None or r['set'] in keep}
    in_atlas = {g['gene_id'] for g in genes}
    for f in csv.reader(open(os.environ['GENES_BED']), delimiter='\t'):   # protein-coding gene BED (rule gene_annotation)
        if f[3] in defense and f[3] not in in_atlas:   # defense genes missing from the atlas table
            genes.append({'gene_id': f[3], 'class': 'not_in_atlas', 'chrom': f[0], 'start': str(int(f[1]) + 1),
                          'end': f[2], 'never_all54': 'FALSE', 'constitutive_ge5': 'FALSE', 'leaf': 'FALSE'})
    print(f'defense genes: {len(defense)} ({sum(g["gene_id"] in defense for g in genes)} with spans)', file=sys.stderr)


def in_class(g, k):
    if k == 'defense':
        return g['gene_id'] in defense
    if k.endswith('_nodef'):
        assert defense, 'DEFENSE_SETS required for ' + k
        return g['class'] == k[:-len('_nodef')] and g['gene_id'] not in defense
    if k in g and g[k] in ('TRUE', 'FALSE'):  # logical class column (never_all54, constitutive_ge5, leaf, leaf_q1, ...)
        return g[k] == 'TRUE'
    return g['class'] == k


mult = {}
for k in CLS:
    m = {c: np.zeros(clen[c] + 1, np.int32) for c in CHROMS}
    for g in genes:
        sel = in_class(g, k)
        if sel and g['chrom'] in m:
            m[g['chrom']][int(g['start']) - 1] += 1   # 0-based start, inclusive end -> [start-1, end)
            m[g['chrom']][int(g['end'])] -= 1
    mult[k] = {c: np.cumsum(v)[:-1] for c, v in m.items()}


def sites(path, collapse):
    out = []
    for line in open(path):
        if line[0] != '#':
            x = line.split('\t')
            if x[6] == 'PASS' and x[0] in CHROMS:
                out.append((x[0], int(x[1]) - 1))
    return sorted(set(out)) if collapse else out


rows = {st: [] for st in STRATS}
for sid in SIDS:
    z = np.load(os.environ.get('COVCACHE', 'results/dupcaller_v5/e20_nomask/masks/covcache') + f'/{sid}.npz')
    cov = {c: z['snv_' + c].astype(np.float64) for c in CHROMS}
    for st in STRATS:
        d = glob.glob(f'results/dupcaller/*/{st}/nuclear/{sid}')
        assert len(d) == 1, (st, sid)
        mol = sites(f'{d[0]}/{sid}_snv.vcf', False)
        uni = sites(f'{d[0]}/{sid}_snv_pass.vcf', True)
        for k in CLS:
            mk = mult[k]
            rows[st].append((sid, k, sum(mk[c][p] > 0 for c, p in mol), sum(mk[c][p] > 0 for c, p in uni),
                             sum(float((cov[c] * mk[c]).sum()) for c in CHROMS),
                             sum(float(cov[c][mk[c] > 0].sum()) for c in CHROMS)))
    print(sid, file=sys.stderr, flush=True)
for st in STRATS:
    tag = os.environ.get('GC_TAG')  # per sample-set tables (strategy figure helpers)
    out = os.environ.get('GC_OUT') or f'output/reports/v5_posthoc_gene_class_counts_{st}' + (f'_{tag}' if tag else '') + '.tsv'
    assert not os.environ.get('GC_OUT') or len(STRATS) == 1
    with open(out, 'w') as fh:
        fh.write('sample_id\tbed_name\tn_molecules\tn_unique\tduplex_bases\tduplex_bases_union\n')
        for r in rows[st]:
            fh.write('%s\t%s\t%d\t%d\t%.0f\t%.0f\n' % r)
