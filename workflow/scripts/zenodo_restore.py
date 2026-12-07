"""Unpack the Zenodo record into the paths the figure and table rules read, so `snakemake final_figures` rebuilds the
paper's figures and tables without the raw reads, alignments or DupCaller runs.

Run from the repository root, after the two reference files are in data/ (README.md, "From intermediate files"):
    python workflow/scripts/zenodo_restore.py <unzipped record dir>

Writes (S = config final_strategy, CALLS = its DupCaller calls directory):
  results/dupcaller/{seq}/S/nuclear/{sid}/          per-library calls, PASS calls, SBS96 counts, burden files
  results/dupcaller/{seq}/S_shared/nuclear/{sid}/   calls of the shared-across-tissue set (Col-0 LD 15 tissue libraries)
  results/CALLS/{seq}/{sid}/{sid}_stats.txt         DupCaller statistics
  results/dupcaller/{seq}/{sid}.mkdp_metrics.dup.txt, results/qc/read_pairs/{seq}/{sid}.txt   Table S1 inputs
  results/dupcaller_strategies/S/, results/strategy_tables/, results/annotation/, results/cross_species/,
  results/ma_lines/, results/figure_inputs/, output/figures/S/   summary tables the figure rules read
The NLR annotation, drawings and plant photographs are in the repository (resources/).

Snakemake reruns a rule when an input is newer than its output, so the restored files get modification times in
dependency order (per-library files oldest, the tables derived from them later). Snakemake then runs the figure and
table rules only: the rules upstream of the restored files need BAMs or DupCaller output that is not in the record.
Files at the restored paths are overwritten, so run it in a fresh clone.
"""
import csv
import glob
import os
import shutil
import subprocess
import sys
import time
from collections import defaultdict

import yaml

PILOT = '20240809_Col_0_pilot'
REFS = ('data/Athaliana_447_TAIR10.fa', 'data/Araport11_GTF_genes_transposons.current.gtf')


def final_strategy(config='config/config.yaml'):
    """config final_strategy and its DupCaller calls directory (as rules/calling.smk resolves calls_from)"""
    cfg = yaml.safe_load(open(config))
    strategies = cfg['dupcaller_strategies']['strategies']

    def calls_dir(name):
        s = strategies[name]
        if s.get('calls_from'):
            return calls_dir(s['calls_from'])
        return s.get('calls_dir') or f'dupcaller_strategies/{name}'
    name = cfg['final_strategy']
    return name, 'results/' + calls_dir(name)


if len(sys.argv) != 2:
    sys.exit(__doc__)
Z = sys.argv[1]
if not os.path.isfile(os.path.join(Z, 'calls', 'mutation_calls.vcf')):
    sys.exit(f'{Z}: no calls/mutation_calls.vcf, not the unzipped record')
if not os.path.isfile('workflow/Snakefile'):
    sys.exit('run from the repository root')
S, CALLS_DIR = final_strategy()
T = f'output/figures/{S}/tables'
P = f'output/figures/{S}/panels'
ST = 'results/strategy_tables'
FIG_IN = 'results/figure_inputs'
EXPR = 'results/annotation/expression_classes/shoot'

written = defaultdict(list)  # tier -> files


def out(path, tier):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    written[tier].append(path)
    return path


def copy(src, dst, tier):
    shutil.copyfile(os.path.join(Z, src), out(dst, tier))


def zrows(name):
    return list(csv.DictReader(open(os.path.join(Z, name)), delimiter='\t'))


def lib_dir(seq, sid, strat=S):
    return f'results/dupcaller/{seq}/{strat}/nuclear/{sid}/'


# ---- per-library burden files (also gives the library -> seq_id map) -----------------------------------------------
seq_of = {}
for r in zrows('calls/burden_estimates.tsv'):
    sid, seq = r['sample_id'], r['seq_id']
    seq_of[sid] = seq
    d = lib_dir(seq, sid)
    if r['mut_type'] == 'SNV':
        name = f'{sid}_sbs_burden.txt' if r['region'] == 'genome' else f'{sid}_sbs_burden_re_estimate_{r["region"]}.txt'
        lines = [('Uncorrected burden', r['burden']), ('Uncorrected burden 95% lower', r['burden_95_lower']),
                 ('Uncorrected burden 95% upper', r['burden_95_upper']),
                 ('Uncorrected mutation number', r['mutations']),
                 ('Duplex coverage' if r['region'] == 'genome' else 'duplex bases', r['duplex_bases'])]
    else:
        name = f'{sid}_indel_burden.txt'
        lines = [('Indel burden', r['burden']), ('Indel burden 95% lower', r['burden_95_lower']),
                 ('Indel burden 95% upper', r['burden_95_upper']), ('Indel number', r['mutations']),
                 ('Duplex coverage', r['duplex_bases'])]
    with open(out(d + name, 0), 'w') as fh:
        fh.writelines(f'{k}\t{v}\n' for k, v in lines)
assert len(seq_of) == 43, len(seq_of)

# ---- SBS96 counts -----------------------------------------------------------------------------------------------------
tri = defaultdict(list)
for r in zrows('calls/sbs96_counts.tsv'):
    sid = r.pop('sample_id')
    tri[sid].append({**r, 'sample': sid})  # original column order: sample last
for sid, rows in tri.items():
    with open(out(lib_dir(seq_of[sid], sid) + 'trinuc_mut_counts.csv', 0), 'w', newline='') as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
assert set(tri) == set(seq_of)


# ---- VCFs -------------------------------------------------------------------------------------------------------------
def split_vcf(path):
    """combined VCF -> (header lines minus the record's own, #CHROM line, {(sid, kind): [(row, is_pass)]})"""
    head, cols, by = [], None, defaultdict(list)
    for line in open(path):
        if line.startswith('##'):
            if not line.startswith(('##source=e20 DupCaller', '##source=DupCaller v5 (patched) calls',
                                    '##INFO=<ID=LIB,', '##INFO=<ID=MUT,', '##INFO=<ID=SITE_PASS,')):
                head.append(line)
            continue
        if line.startswith('#CHROM'):
            cols = line
            continue
        f = line.rstrip('\n').split('\t')
        tags = f[7].split(';')
        assert tags[0].startswith('LIB=') and tags[1].startswith('MUT='), f[:8]
        sid, kind = tags[0][4:], tags[1][4:].lower()
        is_pass = len(tags) > 2 and tags[2] == 'SITE_PASS=1'
        f[7] = ';'.join(tags[3 if is_pass else 2:])
        by[(sid, kind)].append(('\t'.join(f) + '\n', is_pass))
    return head, cols, by


def write_vcf(path, head, cols, rows, tier):
    with open(out(path, tier), 'w') as fh:
        fh.writelines(head)
        fh.write(cols)
        fh.writelines(rows)


head, cols, by = split_vcf(os.path.join(Z, 'calls', 'mutation_calls.vcf'))
n_pass = 0
for sid, seq in seq_of.items():
    for kind in ('snv', 'indel'):
        rows = by.get((sid, kind), [])
        write_vcf(lib_dir(seq, sid) + f'{sid}_{kind}.vcf', head, cols, [r for r, _ in rows], 0)
        p = [r for r, ok in rows if ok]
        n_pass += len(p)
        write_vcf(lib_dir(seq, sid) + f'{sid}_{kind}_pass.vcf', head, cols, p, 0)
print(f'{len(seq_of)} libraries: {sum(len(v) for v in by.values())} call rows, {n_pass} PASS rows')

head, cols, by = split_vcf(os.path.join(Z, 'calls', 'shared_tissue_calls.vcf'))
shared_sids = sorted({sid for sid, _ in by})
for sid in shared_sids:
    for kind in ('snv', 'indel'):
        write_vcf(lib_dir(seq_of[sid], sid, S + '_shared') + f'{sid}_{kind}.vcf', head, cols,
                  [r for r, _ in by.get((sid, kind), [])], 1)
print(f'shared-tissue set: {len(shared_sids)} libraries')

# duplex depth at the shared sites (the shared-site panels look it up with tabix): one small bgzipped, tabix-indexed
# BED per tissue library, next to its shared-set VCFs
covrows = defaultdict(list)
for line in open(os.path.join(Z, 'calls', 'duplex_depth', 'shared_site_coverage.tsv')).read().splitlines()[1:]:
    sid, rest = line.split('\t', 1)
    covrows[sid].append(rest)
for sid in shared_sids:
    bed = lib_dir(seq_of[sid], sid, S + '_shared') + f'{sid}_coverage.bed'
    rows = sorted(covrows[sid], key=lambda r: (r.split('\t')[0], int(r.split('\t')[1])))
    with open(bed, 'w') as fh:
        fh.writelines(r + '\n' for r in rows)
    for f in (bed + '.gz', bed + '.gz.tbi'):
        if os.path.exists(f):
            os.remove(f)
    subprocess.run(['bgzip', bed], check=True)
    subprocess.run(['tabix', '-p', 'bed', bed + '.gz'], check=True)
    written[1] += [bed + '.gz', bed + '.gz.tbi']

# sites shared across tissues, one file per plant (every plant of the shared set, header-only if none)
ct = zrows('calls/cross_tissue_shared_sites.tsv')
ct_cols = [c for c in ct[0] if c != 'plant']
sheet = {r['sample_id']: r for r in csv.DictReader(open('config/sample_file.csv'))}
plants = sorted({sheet[s]['individual'].strip().replace(' ', '_') for s in shared_sids} | {r['plant'] for r in ct})
for p in plants:
    with open(out(f'{ST}/cross_tissue_{S}_shared_{p}.tsv', 2), 'w', newline='') as fh:
        w = csv.DictWriter(fh, ct_cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(r for r in ct if r['plant'] == p)

# ---- library QC: DupCaller stats, Picard MarkDuplicates, read pairs ----------------------------------------------------
PICARD_HEAD = ['## htsjdk.samtools.metrics.StringHeader\n', '# MarkDuplicates (restored from the Zenodo record)\n',
               '## htsjdk.samtools.metrics.StringHeader\n', '# Started on: NA\n', '\n',
               '## METRICS CLASS\tpicard.sam.DuplicationMetrics\n']  # Supp Fig 2 reads it with skip = 6
for r in zrows('calls/library_qc.tsv'):
    sid, seq = r['sample_id'], r['seq_id']
    with open(out(f'{CALLS_DIR}/{seq}/{sid}/{sid}_stats.txt', 0), 'w') as fh:
        for k, v in r.items():
            if k.startswith('dupcaller_'):
                k = k[len('dupcaller_'):]
                fh.write(f'{k + " " if k == "Per Read Family Coverage" else k}\t{v}\n')  # DupCaller's trailing space
    pic = [(k[len('picard_'):], v) for k, v in r.items() if k.startswith('picard_') and v not in ('', 'NA')]
    if pic:
        with open(out(f'results/dupcaller/{seq}/{sid}.mkdp_metrics.dup.txt', 0), 'w') as fh:
            fh.writelines(PICARD_HEAD)
            fh.write('\t'.join(['LIBRARY'] + [k for k, _ in pic]) + '\n')
            fh.write('\t'.join(['Unknown Library'] + [v for _, v in pic]) + '\n\n')
for f in sorted(glob.glob(os.path.join(Z, 'sequencing_reports/batch1_pilot_picard/*.mkdp_metrics.dup.txt'))):
    copy(os.path.relpath(f, Z), f'results/dupcaller/{PILOT}/{os.path.basename(f)}', 0)
# read pairs per library (rule fastq_read_pairs counts them from the FASTQs): from the published Table S1
s1 = {r['Library ID']: r['Read pairs sequenced'] for r in zrows('paper/supplementary_tables/TableS1_libraries.tsv')}
assert set(s1) == set(sheet), sorted(set(s1) ^ set(sheet))
for sid, row in sheet.items():
    with open(out(f'results/qc/read_pairs/{row["seq_id"]}/{sid}.txt', 0), 'w') as fh:
        fh.write(f'{int(float(s1[sid]))}\n')

# ---- tables -------------------------------------------------------------------------------------------------------------
for src, dst, tier in [
        ('figure_inputs/tables/library_call_summary.tsv', f'results/dupcaller_strategies/{S}/finalize_summary.tsv', 0),
        ('figure_inputs/tables/ma_lines_weng2019_burden.tsv',
         'results/ma_lines/Col-0_LD_control_weng_2019_burden_dupcaller_joint.tsv', 0),
        ('figure_inputs/tables/uni_gene_duplex_coverage_bins.tsv', f'{T}/sfig5_uni_gene_duplex_coverage_bins_{S}.tsv', 2),
        ('figure_inputs/tables/cross_species_sbs96_delta.tsv', 'results/cross_species/sbs96_delta.tsv', 0),
        ('figure_inputs/tables/cross_species_contrasts.tsv', 'results/cross_species/contrasts.tsv', 0),
        ('figure_inputs/tables/cross_species_sbs96_delta_cosine.tsv', 'results/cross_species/sbs96_delta_cosine.tsv', 0),
        ('figure_inputs/tables/unique_site_counts.tsv', f'{ST}/unique_site_counts_{S}.tsv', 1),
        ('figure_inputs/tables/region_oe_tissues.tsv', f'{ST}/region_oe_{S}.tsv', 1),
        ('figure_inputs/tables/region_oe_repair.tsv', f'{ST}/region_oe_{S}_repair.tsv', 1),
        ('figure_inputs/tables/region_oe_autoimmune.tsv', f'{ST}/region_oe_{S}_autoimmune.tsv', 1),
        ('figure_inputs/tables/msh2_cross_species_cosine.tsv', f'{ST}/msh2_cross_species_cosine_{S}.tsv', 1),
        ('figure_inputs/tables/shared_tissue_set_summary.tsv', f'{T}/shared_strat_summary_{S}.tsv', 1),
        ]:
    copy(src, dst, tier)

# expression-class counts: one combined table -> Fig 3G, Fig 4F and the four Supp Fig 3E (per-tissue) count files
counts = defaultdict(list)
for r in zrows('figure_inputs/tables/expr_quartile_counts.tsv'):
    fig = r.pop('figure')
    key = {'Fig3G': f'{T}/fig4G_shoot_expr_quartile_counts_{S}.tsv',
           'Fig4F': f'{T}/fig5F_shoot_expr_quartile_counts_{S}.tsv'}.get(fig) or \
        f'{T}/sfig3E_tissue_expr_counts_{r["bed_name"].split("_")[0]}_{S}.tsv'
    counts[key].append(r)
assert len(counts) == 6, sorted(counts)
for path, rows in counts.items():
    with open(out(path, 2), 'w', newline='') as fh:   # columns this figure's rows fill (the combined table is a union)
        w = csv.DictWriter(fh, [k for k in rows[0] if any(r[k] != '' for r in rows)], delimiter='\t',
                           lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)

# ---- annotation ---------------------------------------------------------------------------------------------------------
for src, dst, tier in [
        ('figure_inputs/annotation/pc_genes_nuclear_sorted.bed', 'results/annotation/genes/pc_genes_nuclear_sorted.bed', 0),
        ('figure_inputs/annotation/rep_tx_features.rds', 'results/annotation/genes/rep_tx_features.rds', 0),
        ('figure_inputs/annotation/genome_trinuc_freq.csv', 'results/annotation/genome_trinuc_freq.csv', 0),
        ('figure_inputs/annotation/genic.bed', 'results/annotation/regions/genic.bed', 0),
        ('figure_inputs/annotation/intergenic.bed', 'results/annotation/regions/intergenic.bed', 0),
        ('figure_inputs/annotation/TE.bed', 'results/annotation/regions/TE.bed', 0),
        ('figure_inputs/annotation/expr_quartile_classes_shoot_fig3G_4F.tsv', f'{EXPR}/shoot_classes.tsv', 1),
        ('figure_inputs/annotation/expr_quartile_classes_tissue_figS3E.tsv',
         f'{FIG_IN}/sfig3E_tissue_matched_expr_classes.tsv', 1),
        ('figure_inputs/annotation/defense_gene_sets.tsv', f'{ST}/defense_pathway_mutations_{S}_gene_sets.tsv', 1),
        ]:
    copy(src, dst, tier)
for f in sorted(glob.glob(os.path.join(Z, 'figure_inputs/annotation/expr_quartile_classes_shoot_fig3G_4F_beds/*.bed'))):
    copy(os.path.relpath(f, Z), f'{EXPR}/{os.path.basename(f)}', 1)

# ---- Supp Fig 1A / 1B: finished panels (their rules read the ~300 MB KVKCS002A per-base coverage BED, not uploaded) ----
for e in ('rds', 'png', 'pdf'):
    copy(f'figure_inputs/images/figS1A_genome_coverage.{e}', f'{P}/sfig1A_genome_coverage_{S}.{e}', 3)
    copy(f'figure_inputs/images/figS1B_duplex_coverage_by_chromosome.{e}', f'{P}/fig1_genome_coverage_violin_{S}.{e}', 3)

# ---- modification times in dependency order ---------------------------------------------------------------------------
t0 = time.time() + 1  # after the references already in data/ (at most seconds into the future)
for tier in sorted(written):
    for f in written[tier]:
        os.utime(f, (t0 + tier,) * 2)
print(f'restored {sum(len(v) for v in written.values())} files')

missing = [f for f in REFS if not os.path.exists(f)]
if missing:
    print('add the references to data/ BEFORE running this script, then run it again: ' + ', '.join(missing))
