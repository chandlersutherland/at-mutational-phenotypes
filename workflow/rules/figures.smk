# Paper figures (Fig 1-5, Supp Fig 1-6, Tables S1-S2) for any DupCaller strategy (workflow/rules/calling.smk).
# Every rule takes the strategy as wildcard and reads its finalized strat files
# results/dupcaller/{seq_id}/{strategy}/nuclear/{sid}/ plus the strategy's helper tables (config figure_helpers):
#   output/figures/{strategy}/panels/<panel>_{strategy}.{png,pdf,rds,tsv}     panels (stems as in the old runners)
#   output/figures/{strategy}/<composite>_{strategy}.{png,pdf}                 composites
#   output/figures/{strategy}/tables/                                          Tables S1/S2
# Panel scripts = workflow/scripts/figure_generation/*.R. Strategy-free inputs: results/figure_inputs/ (made by rules)
# and resources/figure_graphics/ (drawings, plant photos). Target: final_figures (config final_strategy ->
# output/figures/final_figures/ with the paper's file names).
#
# Things derived from the strategy itself:
#   - shared-across-tissue sites (Fig 2E line / 2G, Supp Fig 3C): {strategy}_shared strat from the strategy's own
#     --rescue rows (strategy key shared_tissue); strategies without --rescue get Fig 2 / Supp Fig 3 without them
#   - uni-1D/+: the strategy's own reference-B calls (lifted to TAIR10 at finalize)
#   - Supp Fig 2 / 5 / 6, Tables S1 / S2: from the strategy's calls / strat files
# Strategy-free: plant photos, Fig 1A / 2A graphics, Supp Fig 1A coverage panel, cross-species MSH2/ATM deltas,
# MA-line band.


FIGURE_STRATEGIES = list(config.get('figure_strategies') or [])

FINAL_STRATEGY = config.get('final_strategy')

FIG_STRATS = sorted(set(FIGURE_STRATEGIES) | ({FINAL_STRATEGY} if FINAL_STRATEGY else set()))

for _s in FIG_STRATS:
    if _s not in STRATEGIES:
        raise ValueError(f'figure strategy {_s} is not in dupcaller_strategies')

FIG_IN = OUTDIR + '/figure_inputs'        # strategy-free tables / panels made by rules
GRAPHICS = 'resources/figure_graphics'    # hand-made drawings + plant photos (README there)

FIG_DIR = 'output/figures/{strategy}'

PAN = FIG_DIR + '/panels'

TAB = FIG_DIR + '/tables'

META = 'config/sample_file.csv'



NLR_DOMAINS = 'resources/nlr/col0_nlr_domains.bed'  # fixed resource, provenance in resources/nlr/README.md

CROSS_SPECIES = 'results/cross_species'  # rule cs_analyze (workflow/rules/cross_species.smk)

MA_BAND = 'results/ma_lines/Col-0_LD_control_weng_2019_burden_dupcaller_joint.tsv'  # joint genotyping, no QD filter (was _dp3)



def P(stem, ext):
    """panel file of the current strategy"""
    return f'{PAN}/{stem}_{{strategy}}.{ext}'



def PX(stem, *exts, **extra):
    """dict ext -> panel file (+ extra named files), for output: **PX(...)"""
    return {**{e: P(stem, e) for e in exts}, **extra}



def C(stem, ext):
    return f'{FIG_DIR}/{stem}_{{strategy}}.{ext}'



# ---- sample sets (pilot run excluded; same definitions as the local runners) -------------------------------------
_FST = sample_table[sample_table['seq_id'] != '20240809_Col_0_pilot'].copy()

_FST['g'] = _FST['genotype'].str.strip()

FIG_WT13 = _FST[(_FST['genotype'] == 'Col-0 26') & (_FST['tissue'] == 'leaf') & _FST['day_length'].isin(['SD', 'LD'])]

FIG_TIS12 = _FST[(_FST['g'] == 'Col-0 26') & (_FST['day_length'] == 'LD') &
                 _FST['individual'].str.contains('Col-0 LD 15') & _FST['tissue'].isin(['leaf', 'root', 'pollen', 'seed'])]

# KVKCS005A out of RATE sets only (FIG_TIS11); kept in shared/cross-tissue calling (FIG_TIS12): KVKCS005A (Col-0 LD 15-1 pollen) is a significant within-group outlier,
# 6.0-fold SNV / 11-fold indel burden vs the other pollen libraries (Grubbs P = 0.03 / 0.008; NB leave-one-out
# Bonferroni P = 0.007 / 0.005).
FIG_TIS11 = FIG_TIS12[FIG_TIS12['sample_id'] != 'KVKCS005A']

FIG_TIS_PLANTS = sorted(FIG_TIS12['individual'].str.replace(' ', '_').unique())

FIG_REP18 = _FST[(_FST['tissue'] == 'leaf') & (_FST['day_length'] == 'SD') &
                 _FST['g'].isin(['Col-0 26', 'atm', 'csa', 'msh2'])]

FIG_MSH2_WT = FIG_REP18[FIG_REP18['g'].isin(['Col-0 26', 'msh2'])]

FIG_AI_IDS = ['KVKCS001A', 'KVKCS001B', 'KVKCS001C', 'KVKCS001D', 'KVKCS001E', 'KVKCS001F', 'KVKCS001G',
              'KVKCS002A', 'KVKCS002B', 'KVKCS002C', 'KVKCS003D', 'KVKCS003E', 'KVKCS003F', 'KVKCS003A', 'KVKCS003B',
              'KVKCS003C', 'KVKCS004D', 'KVKCS003G', 'KVKCS003H', 'KVKCS003I', 'KVKCS002G', 'KVKCS002H', 'KVKCS002I']

FIG_AI = _FST.set_index('sample_id').loc[FIG_AI_IDS].reset_index()

FIG5_ORDER = ['snc2-1d', 'uni-1D/+', 'snc1-1', 'dnd1']

FIG5_LABELS = {'dnd1': 'italic("dnd1")', 'snc1-1': 'italic("snc1-1")', 'snc2-1d': 'italic("snc2-1d")',
               'uni-1D/+': 'italic("uni-1D")*"/+"'}

FIG5_GENOS = ['Col-0 26'] + FIG5_ORDER

# serial dilution series only; KVKCS001G (0.19 fmol) is not part of the dilution, so it is off the calibration curve
# (still in the col_0_1-8 main-figure pool)
FIG_CALIB_FMOL = {'KVKCS001A': 2, 'KVKCS001B': 1, 'KVKCS001C': 0.5, 'KVKCS001D': 0.25, 'KVKCS001E': 0.125,
                  'KVKCS001F': 0.0625}



def RATE_DISP(wildcards):
    """params: the strategy's figure rate-test dispersion (config dupcaller_strategies rate_dispersion; shared |
    group | moderated) for scripts using workflow/scripts/figure_generation/qp_rate_helpers.R"""
    return STRATEGIES[wildcards.strategy]['rate_dispersion']



def S(rows, suffix, strat_suffix=''):
    """input function: per-library strat files of the current strategy; suffix after '{sid}' (or a plain file name
    when it has no leading '_', e.g. 'trinuc_mut_counts.csv')"""
    def f(wildcards):
        st = wildcards.strategy + strat_suffix
        return [f'{OUTDIR}/dupcaller/{r.seq_id}/{st}/nuclear/{r.sample_id}/' +
                (f'{r.sample_id}{suffix}' if suffix.startswith('_') else suffix) for r in rows.itertuples()]
    return f



def RE(rows, beds):
    """region re-estimate burden files; '{tissue}' in a bed name is replaced by the library's tissue"""
    def f(wildcards):
        return [f'{OUTDIR}/dupcaller/{r.seq_id}/{wildcards.strategy}/nuclear/{r.sample_id}/{r.sample_id}'
                f'_sbs_burden_re_estimate_{b.replace("{tissue}", r.tissue)}.txt'
                for r in rows.itertuples() for b in beds]
    return f



UNIQ = STRAT_TABLES + '/unique_site_counts_{strategy}.tsv'

OE = lambda tag: STRAT_TABLES + '/region_oe_{strategy}' + (f'_{tag}' if tag else '') + '.tsv'



def has_shared(wildcards):
    return bool(STRATEGIES[wildcards.strategy].get('shared_tissue'))



def CROSS_TISSUE(wildcards):
    return [f'{STRAT_TABLES}/cross_tissue_{wildcards.strategy}_shared_{p}.tsv' for p in FIG_TIS_PLANTS]



def _strategy_covcache_dir(wildcards):
    return f"{OUTDIR}/{STRATEGIES[wildcards.strategy]['calls_dir']}/covcache"



# gene expression classes (rule expression_classes below; config expression_classes)



def EXPR_BEDS(class_set):
    """per-class BEDs of one expression class set: {<set>_not, <set>_q1..q4: path}"""
    return {k: f'{EXPR_CLASS_DIR}/{class_set}/{k}.bed'
            for k in [f'{class_set}_not'] + [f'{class_set}_q{i}' for i in range(1, 5)]}



def COVCACHE(rows):
    """input function: the strategy's DupCaller SNV coverage cache (rule strategy_covcache) of each library"""
    return lambda wildcards: [f'{_strategy_covcache_dir(wildcards)}/{sid}.npz' for sid in rows['sample_id']]



wildcard_constraints:
    strategy='|'.join(re.escape(s) for s in sorted(STRATEGIES, key=len, reverse=True)) or 'NO_STRATEGY',



# ---- strategy-free inputs ----------------------------------------------------------------------------------------
rule fig_meta_wt13:
    # sample sheet rows of the Fig 1 / Supp Fig 1 WT set (the runners passed this subset as sample_meta)
    input:
        META,
    output:
        FIG_IN + '/sample_meta_wt13.csv',
    localrule: True
    run:
        FIG_WT13.drop(columns='g').to_csv(output[0], index=False)



rule fig_plant_pictures_repair:
    # Fig 4A rosette photos with genotype glyphs (make_panel_images.py output in inputs/plant_pictures, made by hand)
    input:
        panel_tsv=GRAPHICS + '/plant_pictures/panel_images.tsv',
    output:
        rds=FIG_IN + '/fig4A_plant_pictures.rds',
        png=FIG_IN + '/fig4A_plant_pictures.png',
    params:
        genotypes=['Col-0 26', 'atm', 'csa', 'msh2'],
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/plant_pictures_panel.R'



rule fig_plant_pictures_autoimmune:
    # Fig 5A photos, Fig 5 genotype order; glyph dots next to the names, as Fig 3 (repair) A
    input:
        panel_tsv=GRAPHICS + '/plant_pictures/panel_images.tsv',
    output:
        rds=FIG_IN + '/fig5A_plant_pictures.rds',
        png=FIG_IN + '/fig5A_plant_pictures.png',
    params:
        genotypes=FIG5_GENOS,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/plant_pictures_panel.R'



rule fig_s4c_cross_species:
    # Supp Fig 4C: MSH2 yeast / human / chicken + ATM human KO - WT SBS96 deltas (other species' data only)
    input:
        delta=CROSS_SPECIES + '/sbs96_delta.tsv',
        contrasts=CROSS_SPECIES + '/contrasts.tsv',
    output:
        png=FIG_IN + '/sfig4C_cross_species_sbs96_delta.png',
        pdf=FIG_IN + '/sfig4C_cross_species_sbs96_delta.pdf',
        rds=FIG_IN + '/sfig4C_cross_species_sbs96_delta.rds',
    params:
        contrasts=['msh2_yeast', 'msh2_human', 'msh2_chicken', 'atm_human'],
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_msh2_cross_species_sbs96_delta.R'



# ---- strategy-level tables ---------------------------------------------------------------------------------------
rule fig_table_msh2_cosine:
    # Fig 4H input: Arabidopsis msh2 - WT SBS96 delta (pooled rates) vs other species' MSH2 deltas
    input:
        tri=S(FIG_MSH2_WT, 'trinuc_mut_counts.csv'),
        delta=CROSS_SPECIES + '/sbs96_delta.tsv',
        cosine=CROSS_SPECIES + '/sbs96_delta_cosine.tsv',
    output:
        STRAT_TABLES + '/msh2_cross_species_cosine_{strategy}.tsv',
    log:
        'output/figures/{strategy}/logs/msh2_cosine.log',
    localrule: True
    conda:
        R_ENV,
    shell:
        'Rscript workflow/scripts/figure_tables/msh2_cross_species_cosine.R {wildcards.strategy} {output} {input.delta} {input.cosine} > {log} 2>&1'



rule shared_site_coverage_beds:
    # duplex depth at the Fig 2 / Supp Fig 3 shared-tissue sites, one bgzipped, tabix-indexed BED per Col-0 LD 15 tissue
    # library, from resources/shared_site_coverage/shared_site_coverage.tsv. The table holds the paper's depths from a
    # DupCaller v5 call without germline or PoN masks; the final call has no coverage rows at masked positions, and the
    # pon2 mask covers most sites shared across tissues of one plant (per-library votes include the plant's own
    # libraries). Used when a strategy's shared_tissue.coverage_from is shared_site_coverage.
    input:
        'resources/shared_site_coverage/shared_site_coverage.tsv',
    output:
        bed=[f'{OUTDIR}/shared_site_coverage/{r.seq_id}/{r.sample_id}/{r.sample_id}_coverage.bed.gz'
             for r in FIG_TIS12.itertuples()],
        tbi=[f'{OUTDIR}/shared_site_coverage/{r.seq_id}/{r.sample_id}/{r.sample_id}_coverage.bed.gz.tbi'
             for r in FIG_TIS12.itertuples()],
    log:
        f'{OUTDIR}/shared_site_coverage/shared_site_coverage_beds.log',
    localrule: True
    conda:
        '../envs/dupcaller_v5.yml'
    shell:
        """
        set -euo pipefail
        for bed in {output.bed}; do
            sid=$(basename "$bed" _coverage.bed.gz)
            awk -v s="$sid" 'BEGIN{{FS=OFS="\t"}} NR > 1 && $1 == s {{$1 = ""; sub(/^\t/, ""); print}}' {input} \
                | sort -k1,1 -k2,2n | bgzip -c > "$bed"
            tabix -f -p bed "$bed"
        done > {log} 2>&1
        """


def _shared_inputs(wildcards):
    s = STRATEGIES[wildcards.strategy]
    sh = s.get('shared_tissue') or {}
    d = dict(main=S(FIG_TIS12, '_snv.vcf')(wildcards) + S(FIG_TIS12, '_indel.vcf')(wildcards),
             fail=[f"{OUTDIR}/{s['calls_dir']}/{r.seq_id}/{r.sample_id}/{k}/{r.sample_id}_{x}_fail.vcf"
                   for r in FIG_TIS12.itertuples() for k, x in (('SBS', 'sbs'), ('INDEL', 'indel'))])
    if sh.get('pon_votes'):
        d['votes'] = sh['pon_votes']
    cov = sh.get('coverage_from') or s['calls_dir']   # default: the strategy's own call (coverage BEDs symlinked)
    d['coverage'] = [f"{OUTDIR}/{cov}/{r.seq_id}/{r.sample_id}/{r.sample_id}_coverage.bed.gz" for r in FIG_TIS12.itertuples()]
    if sh.get('coverage_from'):
        d['coverage_tbi'] = [f + '.tbi' for f in d['coverage']]
    return d



def _shared_args(wildcards):
    s = STRATEGIES[wildcards.strategy]
    sh = s.get('shared_tissue') or {}
    return ' '.join([f"{OUTDIR}/{s['calls_dir']}", sh.get('pon_votes') or '-',
                     f"{OUTDIR}/{sh.get('coverage_from') or s['calls_dir']}"])



rule fig_shared_strat:
    # {strategy}_shared: the strategy's rows + --rescue rows failing only the allele-fraction filter (vaf_rescue) or
    # blocked only by a PoN mask voted by this plant's own libraries (mask_rescue), Col-0 LD 15 tissue libraries
    input:
        unpack(_shared_inputs),
    output:
        vcf=[f'{OUTDIR}/dupcaller/{r.seq_id}/{{strategy}}_shared/nuclear/{r.sample_id}/{r.sample_id}_{t}.vcf'
             for r in FIG_TIS12.itertuples() for t in ('snv', 'indel')],
        summary='output/figures/{strategy}/tables/shared_strat_summary_{strategy}.tsv',
    params:
        args=_shared_args,
    localrule: True
    conda:
        '../envs/py_tables.yml'
    shell:
        'python workflow/scripts/figure_tables/shared_tissue_strat.py {wildcards.strategy} {wildcards.strategy}_shared '
        '{params.args} > {output.summary}'



rule fig_cross_tissue:
    # sites called in >= 2 tissues of one Col-0 LD 15 plant (PASS / plant_dup / rescue labels count as calls)
    input:
        rules.fig_shared_strat.output.vcf,
    output:
        [f'{STRAT_TABLES}/cross_tissue_{{strategy}}_shared_{p}.tsv' for p in FIG_TIS_PLANTS],
    localrule: True
    conda:
        '../envs/py_tables.yml'
    shell:
        'CALLED_FILTERS=vaf_rescue,mask_rescue python workflow/scripts/figure_tables/cross_tissue_muts.py '
        '{wildcards.strategy}_shared ' + STRAT_TABLES + ' > /dev/null'



# ---- Figure 1 + Supp Fig 1 (WT leaf SD vs LD) ----------------------------------------------------------------------
rule fig1_coverage:
    input:
        coverage=OUTDIR + '/dupcaller/20250625_genotype_test/{strategy}/nuclear/KVKCS002A/KVKCS002A_coverage.bed.gz',
        ref_fai='data/Athaliana_447_TAIR10.fa.fai',
    output:
        **PX('fig1_genome_coverage_violin', 'png', 'pdf', 'rds'),
    params:
        bin_size=100000,
    resources:
        mem_mb=16000,  # 1000 MB default OOM-killed on ~48M-line coverage bed
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig1_genome_coverage_violin.R'



# Supp Fig 1A organelle panels: the organelle strategies' calls of the same library (v5 + organelle pon2, learned -E)
FIG_S1A_ORGANELLE = {'ChrC': 'v5_pon2_chloroplast', 'ChrM': 'v5_pon2_mitochondria'}



def _s1a_organelle_coverage(wildcards):
    return [f"{OUTDIR}/{STRATEGIES[s]['calls_dir']}/20250625_genotype_test/KVKCS002A/KVKCS002A_coverage.bed.gz{x}"
            for s in FIG_S1A_ORGANELLE.values() for x in ('', '.tbi')]



rule figS1_genome_coverage:
    # Supp Fig 1A: duplex coverage along Chr1-5 + ChrC + ChrM (100 kb or chrom/30 bins), KVKCS002A: nuclear from the
    # final strategy (same BED as S1B, fig1_coverage), ChrC / ChrM from the organelle strategies' DupCaller coverage.
    # replaces a hand-saved rds (DupCaller 1.2.12 nn_vcf_mask).
    input:
        coverage=OUTDIR + '/dupcaller/20250625_genotype_test/{strategy}/nuclear/KVKCS002A/KVKCS002A_coverage.bed.gz',
        coverage_tbi=OUTDIR + '/dupcaller/20250625_genotype_test/{strategy}/nuclear/KVKCS002A/KVKCS002A_coverage.bed.gz.tbi',
        coverage_organelle=lambda wildcards: [f for f in _s1a_organelle_coverage(wildcards) if not f.endswith('.tbi')],
        coverage_organelle_tbi=lambda wildcards: [f for f in _s1a_organelle_coverage(wildcards) if f.endswith('.tbi')],
        ref_fai='data/Athaliana_447_TAIR10.fa.fai',
    output:
        **PX('sfig1A_genome_coverage', 'png', 'pdf', 'rds'),
    params:
        bin_size=100000,
        chroms=[f'Chr{i}' for i in range(1, 6)] + list(FIG_S1A_ORGANELLE),
    resources:
        mem_mb=16000,
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig1_genome_coverage.R'



rule fig1_duplex_ac:
    input:
        snv=S(FIG_WT13, '_snv_pass.vcf'),
        indel=S(FIG_WT13, '_indel_pass.vcf'),
        snv_all=S(FIG_WT13, '_snv.vcf'),
        indel_all=S(FIG_WT13, '_indel.vcf'),
        sample_meta=FIG_IN + '/sample_meta_wt13.csv',
    output:
        **PX('col0_leaf_sd_vs_ld_duplex_ac_cdf', 'png', 'pdf', 'rds',
             tsv=P('col0_leaf_sd_vs_ld_duplex_ac_cdf_tests', 'tsv')),
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/col0_leaf_sd_vs_ld_duplex_ac_cdf.R'



rule fig1_burden:
    input:
        sbs=S(FIG_WT13, '_sbs_burden.txt'),
        indel=S(FIG_WT13, '_indel_burden.txt'),
        sample_meta=FIG_IN + '/sample_meta_wt13.csv',
    output:
        **PX('fig1_burden_by_chromosome', 'png', 'pdf', 'rds'),
    params:
        rate_dispersion=RATE_DISP,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig1_burden_by_chromosome.R'



rule fig1_sbs96:
    input:
        tri=S(FIG_WT13, 'trinuc_mut_counts.csv'),
        sample_meta=FIG_IN + '/sample_meta_wt13.csv',
    output:
        **PX('col0_leaf_sd_vs_ld_sbs96', 'png', 'pdf', 'rds'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/col0_leaf_sd_vs_ld_sbs96.R'



rule fig1_indel_class:
    input:
        indel=S(FIG_WT13, '_indel_pass.vcf'),
        sample_meta=FIG_IN + '/sample_meta_wt13.csv',
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('col0_leaf_sd_vs_ld_indel_class', 'png', 'pdf', 'rds', 'tsv'),
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/col0_leaf_sd_vs_ld_indel_class.R'



rule fig1_composite:
    input:
        panel_a=GRAPHICS + '/fig1A_library_prep_new.png',
        panel_b_rds=P('fig1_genome_coverage_violin', 'rds'),
        panel_d_rds=P('col0_leaf_sd_vs_ld_duplex_ac_cdf', 'rds'),
        panel_e_rds=P('col0_leaf_sd_vs_ld_sbs96', 'rds'),
        panel_f_rds=P('col0_leaf_sd_vs_ld_indel_class', 'rds'),
        panel_burden_rds=P('fig1_burden_by_chromosome', 'rds'),
    output:
        png=C('figure1_composite_v2', 'png'),
        pdf=C('figure1_composite_v2', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/figure1_composite_v2.R'



rule figS1_id83:
    input:
        indel=S(FIG_WT13, '_indel_pass.vcf'),
        indel_burden=S(FIG_WT13, '_indel_burden.txt'),
        sample_meta=FIG_IN + '/sample_meta_wt13.csv',
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('sfig1B_id83_sd_ld', 'png', 'pdf', 'rds', 'tsv'),
    params:
        # one ID83 script (repair_id83.R / id83_helpers.R); every library of each plant pooled
        # (was one library per plant, col_0_1-8 -> KVKCS001D)
        group_col='day_length',
        groups=['SD', 'LD'],
        group_labels={'SD': '"SD"', 'LD': '"LD"'},
        row_colors='day_length',
        cosine_note=True,
        shared_y=True,
        height=3.8,
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_id83.R'



rule figS1_composite:
    input:
        panel_a_rds=P('sfig1A_genome_coverage', 'rds'),  # rule figS1_genome_coverage (was hand-saved rds)
        panel_b_rds=P('sfig1B_id83_sd_ld', 'rds'),
        panel_violin_rds=P('fig1_genome_coverage_violin', 'rds'),
    output:
        png=C('sfig1_composite', 'png'),
        pdf=C('sfig1_composite', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sfig1_composite.R'



# ---- Figure 2 + Supp Fig 3 (WT tissues) ----------------------------------------------------------------------------
rule fig2_shared:
    input:
        cross_tissue=CROSS_TISSUE,
        shared_vcf=rules.fig_shared_strat.output.vcf,
        sample_meta=META,
    output:
        png=P('fig2_E_read_vaf', 'png'),
        rds=P('fig2_E_read_vaf', 'rds'),
        tsv=P('fig2_E_read_vaf_tiles', 'tsv'),
        tsv_all=P('fig2_E_read_vaf_tiles_all', 'tsv'),
    params:
        dupcaller_root=OUTDIR + '/dupcaller',
        vcf_subdir=lambda wildcards: f'{wildcards.strategy}_shared/nuclear',
        called_filters=['PASS', 'plant_dup', 'vaf_rescue', 'mask_rescue'],
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig2_E_read_vaf.R'



rule fig2_burden:
    input:
        sbs_burden=S(FIG_TIS11, '_sbs_burden.txt'),
        indel_burden=S(FIG_TIS11, '_indel_burden.txt'),
        sample_meta=META,
        ma_burden=MA_BAND,
    output:
        ma_tsv=P('fig2BC_tissue_vs_ma_rate', 'tsv'),
        rds_snv=P('fig2B_snv_burden_tissue', 'rds'),
        rds_indel=P('fig2C_indel_burden_tissue', 'rds'),
        png_snv=P('fig2B_snv_burden_tissue', 'png'),
        png_indel=P('fig2C_indel_burden_tissue', 'png'),
    params:
        rate_dispersion=RATE_DISP,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig2_tissue_burden.R'



rule fig2_region:
    input:
        burden_files=RE(FIG_TIS11, ['genic', 'intergenic', 'TE']),
        unique_counts=UNIQ,
        oe_table=OE(''),
        sample_meta=META,  # tissue per library from the sample sheet
    output:
        **PX('fig2C_genic_intergenic_te_foldchange', 'png', 'pdf', 'rds', 'tsv'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/genic_intergenic_te_burden_wt_tissue_foldchange.R'



def _fig2_sbs6_inputs(wildcards):
    d = dict(tri=S(FIG_TIS11, 'trinuc_mut_counts.csv')(wildcards), sample_meta=META)
    if has_shared(wildcards):
        d['shared_tiles'] = P('fig2_E_read_vaf_tiles_all', 'tsv').format(strategy=wildcards.strategy)
    return d



rule fig2_sbs6:
    input:
        unpack(_fig2_sbs6_inputs),
    output:
        png_d=P('fig2_sbs6_D_tissue_facet', 'png'),
        rds_d=P('fig2_sbs6_D', 'rds'),
        png_e=P('fig2_sbs6_E_cosine_triangle', 'png'),
        rds_e=P('fig2_sbs6_E', 'rds'),
        csv=P('fig2_sbs6_E_stats', 'csv'),
        png_prop=P('fig2_sbs6_prop_heatmap', 'png'),
        rds_prop=P('fig2_sbs6_prop_heatmap', 'rds'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig2_tissue_sbs6.R'



def _fig2_duplex_ac_inputs(wildcards):
    sh = has_shared(wildcards)
    b = FIG_TIS12 if sh else FIG_TIS11
    d = dict(snv_vcf=S(FIG_TIS11, '_snv_pass.vcf')(wildcards), indel_vcf=S(FIG_TIS11, '_indel_pass.vcf')(wildcards),
             snv_vcf_all=S(FIG_TIS11, '_snv.vcf')(wildcards), indel_vcf_all=S(FIG_TIS11, '_indel.vcf')(wildcards),
             sbs_burden=S(b, '_sbs_burden.txt')(wildcards), indel_burden=S(b, '_indel_burden.txt')(wildcards),
             sample_meta=META)
    if sh:
        d['cross_tissue'] = CROSS_TISSUE(wildcards)
        d['read_vaf_tiles'] = P('fig2_E_read_vaf_tiles_all', 'tsv').format(strategy=wildcards.strategy)
    return d



rule fig2_duplex_ac:
    input:
        unpack(_fig2_duplex_ac_inputs),
    output:
        **PX('fig2_tissue_read_vaf_cdf', 'png', 'pdf', 'rds'),
        tsv=P('fig2_tissue_read_vaf_cdf_calls', 'tsv'),
        png_w=P('fig2_tissue_read_vaf_cdf_burden', 'png'),
        pdf_w=P('fig2_tissue_read_vaf_cdf_burden', 'pdf'),
        rds_w=P('fig2_tissue_read_vaf_cdf_burden', 'rds'),
        png_ac=P('fig2_tissue_duplex_ac_burden', 'png'),
        pdf_ac=P('fig2_tissue_duplex_ac_burden', 'pdf'),
        rds_ac=P('fig2_tissue_duplex_ac_burden', 'rds'),
        png_ac_cdf=P('fig2_tissue_duplex_ac_cdf', 'png'),
        pdf_ac_cdf=P('fig2_tissue_duplex_ac_cdf', 'pdf'),
        rds_ac_cdf=P('fig2_tissue_duplex_ac_cdf', 'rds'),
        stats_ac_cdf=P('fig2_tissue_duplex_ac_cdf_stats', 'tsv'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig2_tissue_read_vaf_cdf.R'



def _fig2_composite_inputs(wildcards):
    p = lambda stem: P(stem, 'rds').format(strategy=wildcards.strategy)
    d = dict(panel_a=GRAPHICS + '/fig2A_graphic.png', panel_b_rds=p('fig2B_snv_burden_tissue'),
             panel_c_rds=p('fig2C_genic_intergenic_te_foldchange'), panel_d_rds=p('fig2_sbs6_D'),
             panel_e_rds=p('fig2_tissue_duplex_ac_cdf'))
    if has_shared(wildcards):
        d.update(panel_f_rds=p('fig2_E_read_vaf'), panel_indel_rds=p('fig2C_indel_burden_tissue'))
    return d



rule fig2_composite:
    input:
        unpack(_fig2_composite_inputs),
    output:
        png=C('figure2_composite_v4', 'png'),
        pdf=C('figure2_composite_v4', 'pdf'),
    params:
        row2_height=lambda wildcards: 3.6 if has_shared(wildcards) else 2.9,
        c_ylab='Observed / expected SNVs',
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/figure2_composite_v4.R'



rule figS3_sbs96:
    input:
        tri=S(FIG_TIS11, 'trinuc_mut_counts.csv'),
        sample_meta=META,
    output:
        **PX('sfig3A_sbs96_tissue', 'png', 'pdf', 'rds'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sfig3_sbs96_tissue.R'



rule figS3_id83:
    input:
        indel_vcf=S(FIG_TIS11, '_indel_pass.vcf'),
        indel_burden=S(FIG_TIS11, '_indel_burden.txt'),
        sample_meta=META,
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('sfig3B_id83_tissue', 'png', 'pdf', 'rds', 'tsv'),
    params:
        group_col='tissue',
        groups=['seed', 'pollen', 'leaf', 'root'],
        group_labels={'seed': '"seed"', 'pollen': '"pollen"', 'leaf': '"leaf"', 'root': '"root"'},
        row_colors='tissue',
        shared_y=True,
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_id83.R'



rule figS3_indel_class:
    # relative indel contribution per tissue, Fig 1D style + per-class quasibinomial tissue test
    input:
        indel=S(FIG_TIS11, '_indel_pass.vcf'),
        sample_meta=META,
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('sfig3_indel_class_tissue', 'png', 'pdf', 'rds', 'tsv'),
        pairwise_tsv=P('sfig3_indel_class_tissue_pairwise', 'tsv'),
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig2_tissue_indel_class.R'



rule figS3_shared:
    input:
        cross_tissue=CROSS_TISSUE,
        shared_vcf=rules.fig_shared_strat.output.vcf,
        sample_meta=META,
    output:
        png=P('sfig3C_shared_read_vaf_all', 'png'),
        rds=P('sfig3C_shared_read_vaf_all', 'rds'),
        tsv=P('sfig3C_shared_read_vaf_all_tiles', 'tsv'),
        tsv_all=P('sfig3C_shared_read_vaf_all_tiles_called', 'tsv'),
    params:
        dupcaller_root=OUTDIR + '/dupcaller',
        keep_low_coverage=True,
        vcf_subdir=lambda wildcards: f'{wildcards.strategy}_shared/nuclear',
        called_filters=['PASS', 'plant_dup', 'vaf_rescue', 'mask_rescue'],
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/fig2_E_read_vaf.R'



# ---- Supp Fig 3E: WT SNV rate per tissue-matched expression quartile, right of the heatmap ----
# counts per tissue in separate jobs (all 20
# classes in one counter run OOMs silently)
SFIG3E_TISSUES = ['seed', 'pollen', 'leaf', 'root']



rule figS3_tissue_expr_classes:
    input:
        atlas=ATLAS,
        spans=EXPR_CLASS_DIR + '/shoot/shoot_classes.tsv',  # gene set + spans (GTF)
    output:
        FIG_IN + '/sfig3E_tissue_matched_expr_classes.tsv',
    log:
        FIG_IN + '/sfig3E_tissue_matched_expr_classes.log',
    localrule: True
    conda:
        '../envs/py_tables.yml'
    shell:
        'python workflow/scripts/tissue_matched_expr_classes.py {output} {input.spans} {input.atlas} 2> {log}'



rule figS3_tissue_expr_counts:
    # unique PASS SNV sites + duplex bases per class, each Fig 2 rate-set library on its own tissue's 5 classes
    input:
        classes=FIG_IN + '/sfig3E_tissue_matched_expr_classes.tsv',
        snv=lambda wc: S(FIG_TIS11[FIG_TIS11['tissue'] == wc.tissue], '_snv.vcf')(wc),
        snv_pass=lambda wc: S(FIG_TIS11[FIG_TIS11['tissue'] == wc.tissue], '_snv_pass.vcf')(wc),
    output:
        TAB + '/sfig3E_tissue_expr_counts_{tissue}_{strategy}.tsv',
    log:
        TAB + '/sfig3E_tissue_expr_counts_{tissue}_{strategy}.log',
    wildcard_constraints:
        tissue='|'.join(SFIG3E_TISSUES),
    params:
        sids=lambda wc: ' '.join(FIG_TIS11.loc[FIG_TIS11['tissue'] == wc.tissue, 'sample_id']),
        classes=lambda wc: ','.join(f'{wc.tissue}_{c}' for c in ['not', 'q1', 'q2', 'q3', 'q4']),
        covcache=lambda wildcards: f"{OUTDIR}/{STRATEGIES[wildcards.strategy]['calls_dir']}/covcache",
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        '../envs/py_tables.yml'
    shell:
        'COVCACHE={params.covcache} GC_CLASSES_TSV={input.classes} GC_CLASSES={params.classes} '
        'GC_OUT={output} python workflow/scripts/strategy_gene_class_counts.py {wildcards.strategy} {params.sids} '
        '> {log} 2>&1'



rule figS3_tissue_expr_quartile:
    input:
        class_counts=lambda wc: [(TAB + f'/sfig3E_tissue_expr_counts_{t}_{{strategy}}.tsv').format(strategy=wc.strategy)
                                 for t in SFIG3E_TISSUES],
        sample_meta=META,
    output:
        **PX('sfig3E_tissue_expr_quartile_rate', 'png', 'pdf', 'rds', 'tsv'),
    params:
        tissues=SFIG3E_TISSUES,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/tissue_expr_quartile_rate.R'



def _figS3_composite_inputs(wildcards):
    d = dict(panel_a=P('sfig3A_sbs96_tissue', 'rds').format(strategy=wildcards.strategy),
             panel_id83=P('sfig3B_id83_tissue', 'rds').format(strategy=wildcards.strategy),
             panel_indel_class=P('sfig3_indel_class_tissue', 'rds').format(strategy=wildcards.strategy),
             panel_expr=P('sfig3E_tissue_expr_quartile_rate', 'rds').format(strategy=wildcards.strategy))
    if has_shared(wildcards):
        d['panel_c'] = P('sfig3C_shared_read_vaf_all', 'rds').format(strategy=wildcards.strategy)
    return d



rule figS3_composite:
    input:
        unpack(_figS3_composite_inputs),
    output:
        png=C('sfig3_composite', 'png'),
        pdf=C('sfig3_composite', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sfig3_composite.R'



# ---- Figure 4 + Supp Fig 4 (DNA repair mutants) -------------------------------------------------------------------
rule fig4_stats:
    input:
        sbs_burden=S(FIG_REP18, '_sbs_burden.txt'),
        indel_burden=S(FIG_REP18, '_indel_burden.txt'),
        sample_meta=META,
    output:
        rds=P('fig4AD_nuclear_burden', 'rds'),
        stats_tsv=P('fig4AD_nuclear_burden_vs_wt', 'tsv'),
        png_snv_main=P('fig4A_nuclear_burden', 'png'),
        png_snv_msh2=P('fig4B_nuclear_burden', 'png'),
        png_indel_main=P('fig4C_nuclear_burden', 'png'),
        png_indel_msh2=P('fig4D_nuclear_burden', 'png'),
    params:
        rate_dispersion=RATE_DISP,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_nuclear_burden.R'



rule fig4_snv:
    input:
        burden=S(FIG_REP18, '_sbs_burden.txt'),
        burden_other=S(FIG_REP18, '_indel_burden.txt'),
        stats_tsv=P('fig4AD_nuclear_burden_vs_wt', 'tsv'),
        sample_meta=META,
    output:
        **PX('fig4A_snv_burden_log10', 'png', 'pdf', 'rds'),
    params:
        type='SNV',
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_burden_log10.R'



rule fig4_indel:
    input:
        burden=S(FIG_REP18, '_indel_burden.txt'),
        burden_other=S(FIG_REP18, '_sbs_burden.txt'),
        stats_tsv=P('fig4AD_nuclear_burden_vs_wt', 'tsv'),
        sample_meta=META,
    output:
        **PX('fig4C_indel_burden_log10', 'png', 'pdf', 'rds'),
    params:
        type='Indel',
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_burden_log10.R'



rule fig4_indel_class:
    input:
        indel_vcf=S(FIG_REP18, '_indel_pass.vcf'),
        indel_burden=S(FIG_REP18, '_indel_burden.txt'),
        sample_meta=META,
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('fig4_indel_excess_by_class', 'png', 'pdf', 'rds', 'tsv'),
        plant_tsv=P('fig4_indel_excess_by_class_plants', 'tsv'),  # per-plant class counts + bp (standard rate test)
    params:
        plot_mutants='msh2',
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_indel_excess_by_class.R'



rule fig4_indel_fc:
    input:
        tsv=P('fig4_indel_excess_by_class', 'tsv'),
        plant_tsv=P('fig4_indel_excess_by_class_plants', 'tsv'),
    output:
        **PX('fig4_indel_class_foldchange', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        plot_mutants='msh2',
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_indel_class_foldchange.R'



rule fig4_sbs96_delta:
    input:
        tri=S(FIG_REP18, 'trinuc_mut_counts.csv'),
        sample_meta=META,
    output:
        **PX('fig4E_sbs96_delta', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        control='Col-0 26',
        mutants=['atm', 'csa', 'msh2'],
        own_y='msh2',
        labels={'atm': 'italic("atm")', 'csa': 'italic("csa1")', 'msh2': 'italic("msh2")'},
        # peak labels drawn by the panel (were added in figure4_composite.R): atm/csa1 channels
        # with mutant - WT > 10e-8; msh2 named peaks discussed in the text
        peak_cutoff={'atm': 10, 'csa': 10},
        named_peaks=['msh2|C>A|CCT', 'msh2|T>A|ATT'],
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sbs96_delta_vs_wt.R'



rule fig4_oe:
    input:
        oe_table=OE('repair'),
        sample_meta=META,
    output:
        **PX('fig4F_genic_intergenic_te_oe', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        star_test='vs_one',  # O/E vs 1, not mutant vs WT
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_genic_intergenic_te_foldchange.R'



rule fig4_shoot_expr_counts:
    # Fig 3G: unique PASS SNV sites + duplex bases per library inside each shoot-class BED
    input:
        fai='data/Athaliana_447_TAIR10.fa.fai',
        beds=list(EXPR_BEDS('shoot').values()),
        snv=S(FIG_REP18, '_snv.vcf'),
        snv_pass=S(FIG_REP18, '_snv_pass.vcf'),
        covcache=COVCACHE(FIG_REP18),
    output:
        tsv=TAB + '/fig4G_shoot_expr_quartile_counts_{strategy}.tsv',
    log:
        TAB + '/fig4G_shoot_expr_quartile_counts_{strategy}.log',
    params:
        sids=list(FIG_REP18['sample_id']),
        bed_names=list(EXPR_BEDS('shoot')),
        chroms=[f'Chr{i}' for i in range(1, 6)],
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/bed_class_counts.py'



rule fig4_shoot_expr_quartile:
    input:
        class_counts=TAB + '/fig4G_shoot_expr_quartile_counts_{strategy}.tsv',
        sample_meta=META,
    output:
        **PX('fig4G_shoot_expr_quartile_rate', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        class_prefix='shoot',
        trend_lines=False,  # as Fig 4F -- no cross-quartile lines,
        vs_control=True,    # each mutant vs WT within each class (BH across class x mutant), stars if significant
        dodge_width=0.55,   # same dot spacing as Fig 4F
        stagger={'q2': {'atm': -0.2, 'csa': 0.2}},  # spread the overlapping Q2 atm / csa1 dots + stars
        centred_x_title=True,  # x title centred under Q1-Q4 (was set in the composite)
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_leaf_expr_quartile_rate.R'



rule fig4_cosine:
    input:
        cosine_tsv=STRAT_TABLES + '/msh2_cross_species_cosine_{strategy}.tsv',
    output:
        **PX('fig4H_msh2_cross_species_cosine', 'png', 'pdf', 'rds', 'tsv'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_msh2_cross_species_cosine.R'



rule fig4_composite:
    input:
        plants_rds=FIG_IN + '/fig4A_plant_pictures.rds',
        snv_rds=P('fig4A_snv_burden_log10', 'rds'),
        indel_rds=P('fig4C_indel_burden_log10', 'rds'),
        foldchange_rds=P('fig4_indel_class_foldchange', 'rds'),
        sbs96_rds=P('fig4E_sbs96_delta', 'rds'),
        oe_rds=P('fig4F_genic_intergenic_te_oe', 'rds'),
        expr_rds=P('fig4G_shoot_expr_quartile_rate', 'rds'),  # atlas classes (11-22 leaf quartiles; before: fig4F_constitutive_expr_foldchange)
        cosine_rds=P('fig4H_msh2_cross_species_cosine', 'rds'),
    output:
        png=C('figure4_repair_composite', 'png'),
        pdf=C('figure4_repair_composite', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/figure4_composite.R'



rule figS4_id83:
    input:
        indel_vcf=S(FIG_REP18[FIG_REP18['g'] == 'msh2'], '_indel_pass.vcf'),
        indel_burden=S(FIG_REP18[FIG_REP18['g'] == 'msh2'], '_indel_burden.txt'),
        sample_meta=META,
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('sfig4A_id83_rate', 'png', 'pdf', 'rds', 'tsv'),
    params:
        groups=['msh2'],  # msh2 row only (the composite showed only msh2)
        shared_y=True,
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_id83.R'



rule figS4_composite:
    input:
        panel_a=P('sfig4A_id83_rate', 'rds'),
        panel_c=FIG_IN + '/sfig4C_cross_species_sbs96_delta.rds',  # strand bias (old B) removed -> shown as B
    output:
        png=C('sfig4_composite', 'png'),
        pdf=C('sfig4_composite', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sfig4_composite.R'



# ---- Figure 5 + Supp Fig 5 (autoimmune mutants) -------------------------------------------------------------------
rule fig5_burden:
    input:
        sbs_burden=S(FIG_AI, '_sbs_burden.txt'),
        indel_burden=S(FIG_AI, '_indel_burden.txt'),
        sample_meta=META,
    output:
        rds=P('fig5AB_nuclear_burden', 'rds'),
        stats_tsv=P('fig5AB_nuclear_burden_vs_wt', 'tsv'),
        png_snv=P('fig5A_nuclear_burden', 'png'),
        png_indel=P('fig5B_nuclear_burden', 'png'),
    params:
        rate_dispersion=RATE_DISP,
        genotype_order=FIG5_ORDER,
        shared_y=True,  # C on B's y axis
        indel_y_max=1,  # C on its own 0-1 axis (was 0-2)
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/autoimmune_nuclear_burden.R'



rule fig5_sbs96_delta:
    input:
        tri=S(FIG_AI, 'trinuc_mut_counts.csv'),
        sample_meta=META,
    output:
        **PX('fig5E_sbs96_delta', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        control='Col-0 26',
        mutants=FIG5_ORDER,
        labels=FIG5_LABELS,  # Supp Fig 5C: no peak labels
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sbs96_delta_vs_wt.R'



rule fig5_sbs6_rate:
    # paper Fig 4E: SNV rate per substitution class, WT + mutants, Fig 2D style, stars vs WT
    input:
        tri=S(FIG_AI, 'trinuc_mut_counts.csv'),
        sample_meta=META,
    output:
        **PX('fig5E_sbs6_rate', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        control='Col-0 26',
        mutants=FIG5_ORDER,
        labels=FIG5_LABELS,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/autoimmune_sbs6_rate.R'



rule fig5_oe:
    input:
        oe_table=OE('autoimmune'),
        sample_meta=META,
    output:
        **PX('fig5_genic_intergenic_te_oe', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        genotypes=FIG5_ORDER,
        label_expr=FIG5_LABELS,
        star_test='vs_one',  # Supp Fig 5A: O/E vs 1, not mutant vs WT (as Fig 3F)
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_genic_intergenic_te_foldchange.R'



_UNI_COV_IDS = ['KVKCS002G', 'KVKCS002H', 'KVKCS002I']   # uni-1D/+ (reference B)

_WT_COV_IDS = ['KVKCS002A', 'KVKCS002B', 'KVKCS002C']    # WT, same sequencing batch



rule fig5_uni_cov_bins:
    # Supp Fig 5 input: duplex depth over UNI (AT1G61180) in 20 bp bins from the strategy's covcache
    input:
        uni=lambda wildcards: [f'{_strategy_covcache_dir(wildcards)}/{s}.npz' for s in _UNI_COV_IDS],
        wt=lambda wildcards: [f'{_strategy_covcache_dir(wildcards)}/{s}.npz' for s in _WT_COV_IDS],
        chain=config['dupcaller_v5']['uni_ws']['chain'],
    output:
        tsv=TAB + '/sfig5_uni_gene_duplex_coverage_bins_{strategy}.tsv',
    log:
        TAB + '/sfig5_uni_gene_duplex_coverage_bins_{strategy}.log',
    params:
        uni_ids=_UNI_COV_IDS,
        wt_ids=_WT_COV_IDS,
        chrom='Chr1',
        start=22551271,
        end=22554684,
        bin=20,
    localrule: True
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/figure_tables/uni_gene_duplex_coverage_bins.py'



rule fig5_uni_cov:
    # duplex depth over the UNI gene: uni-1D/+ plants (reference B, lifted) vs WT mean, final strategy coverage
    input:
        bins=TAB + '/sfig5_uni_gene_duplex_coverage_bins_{strategy}.tsv',
        sample_meta=META,
        gtf=GTF,
        domains_bed=NLR_DOMAINS,
    output:
        **PX('sfig5_uni_block_duplex_coverage', 'png', 'pdf', 'rds'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/uni_gene_duplex_coverage.R'



rule fig5_nlr:
    input:
        nlr_tsv=P('fig5F_nlr_mutations', 'tsv'),
        domains_bed=NLR_DOMAINS,
        gtf=GTF,
        sample_meta=META,
    output:
        **PX('fig5F_nlr_domain_map', 'png', 'pdf', 'rds'),
    params:
        genotype='uni-1D/+',
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/autoimmune_nlr_domain_map.R'



rule fig5_cdf:
    input:
        snv_vcf_all=S(FIG_AI, '_snv.vcf'),
        indel_vcf_all=S(FIG_AI, '_indel.vcf'),
        sample_meta=META,
    output:
        **PX('fig5_duplex_molecule_cdf', 'png', 'pdf', 'rds'),
        rds_snv=P('fig5D_duplex_molecule_cdf_snv', 'rds'),  # SNV in Fig 5D, Indel in Supp Fig 5
        png_snv=P('fig5D_duplex_molecule_cdf_snv', 'png'),
        pdf_snv=P('fig5D_duplex_molecule_cdf_snv', 'pdf'),
        rds_indel=P('sfig5_duplex_molecule_cdf_indel', 'rds'),
        png_indel=P('sfig5_duplex_molecule_cdf_indel', 'png'),
        pdf_indel=P('sfig5_duplex_molecule_cdf_indel', 'pdf'),
        tsv=P('fig5_duplex_molecule_cdf_sites', 'tsv'),
        stats_tsv=P('fig5_duplex_molecule_cdf_vs_wt', 'tsv'),
    params:
        # were set in figure5_composite.R: genotype key in the Indel facet only; Indel stars next
        # to their lines (uni-1D/+ below its 1-molecule plateau, snc2-1d just under its plateau)
        key_type='Indel',
        star_pos=['Indel|uni-1D/+|1.45|0.60', 'Indel|snc2-1d|1.45|0.745'],
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/autoimmune_duplex_molecule_cdf.R'



rule fig5_shoot_expr_counts:
    # Fig 4F (autoimmune): same shoot-class BEDs and counting as Fig 3G (fig4_shoot_expr_counts)
    input:
        fai='data/Athaliana_447_TAIR10.fa.fai',
        beds=list(EXPR_BEDS('shoot').values()),
        snv=S(FIG_AI, '_snv.vcf'),
        snv_pass=S(FIG_AI, '_snv_pass.vcf'),
        covcache=COVCACHE(FIG_AI),
    output:
        tsv=TAB + '/fig5F_shoot_expr_quartile_counts_{strategy}.tsv',
    log:
        TAB + '/fig5F_shoot_expr_quartile_counts_{strategy}.log',
    params:
        sids=list(FIG_AI['sample_id']),
        bed_names=list(EXPR_BEDS('shoot')),
        chroms=[f'Chr{i}' for i in range(1, 6)],
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/bed_class_counts.py'



rule fig5_shoot_expr_quartile:
    input:
        class_counts=TAB + '/fig5F_shoot_expr_quartile_counts_{strategy}.tsv',
        sample_meta=META,
    output:
        **PX('fig5F_shoot_expr_quartile_rate', 'png', 'pdf', 'rds', 'tsv'),
    params:
        rate_dispersion=RATE_DISP,
        class_prefix='shoot',
        genotypes=FIG5_GENOS,
        genotype_labels=['"WT"'] + [FIG5_LABELS[g] for g in FIG5_ORDER],
        trend_lines=False,  # no cross-quartile lines
        dodge_width=0.55,   # dots closer together
        vs_control=True,    # each mutant vs WT per class, BH, stars if significant
        y_scale='linear',   # linear y (Fig 3G stays log)
        centred_x_title=True,  # x title centred under Q1-Q4 (was set in the composite)
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_leaf_expr_quartile_rate.R'



rule fig5_composite:
    input:
        plants_rds=FIG_IN + '/fig5A_plant_pictures.rds',
        burden_rds=P('fig5AB_nuclear_burden', 'rds'),
        sbs6_rds=P('fig5E_sbs6_rate', 'rds'),  # E = SBS6 rate (row 2, right of D); SBS96 -> Supp Fig 5
        cdf_rds=P('fig5_duplex_molecule_cdf', 'rds'),  # SNV | Indel again (was _snv only)
        expr_rds=P('fig5F_shoot_expr_quartile_rate', 'rds'),  # F = atlas expression quartiles (Fig 3G style); was fig5F_defense_class_rate
        nlr_rds=P('fig5F_nlr_domain_map', 'rds'),
    output:
        png=C('figure5_autoimmune_composite', 'png'),
        pdf=C('figure5_autoimmune_composite', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/figure5_composite.R'



rule figS5_id83:
    # Supp Fig 5D -- ID83 indel rate per genotype, WT + autoimmune mutants (Fig 5 sample set)
    input:
        indel_vcf=S(FIG_AI, '_indel_pass.vcf'),
        indel_burden=S(FIG_AI, '_indel_burden.txt'),
        sample_meta=META,
        bsgenome_lib=BSGENOME_PKG,
    output:
        **PX('sfig5D_id83_rate', 'png', 'pdf', 'rds', 'tsv'),
    params:
        groups=FIG5_GENOS,
        group_labels={'Col-0 26': '"WT"', **FIG5_LABELS},
        shared_y=True,
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/repair_id83.R'



rule figS5_composite:
    # strand bias, indel CDF and defense gene-set panels removed; A O/E | B UNI coverage,
    # C SBS96 mutant - WT (no peak labels), D ID83
    input:
        foldchange_rds=P('fig5_genic_intergenic_te_oe', 'rds'),
        uni_cov_rds=P('sfig5_uni_block_duplex_coverage', 'rds'),
        sbs96_rds=P('fig5E_sbs96_delta', 'rds'),  # moved from Fig 4E
        id83_rds=P('sfig5D_id83_rate', 'rds'),
    output:
        png=C('sfig5_composite', 'png'),
        pdf=C('sfig5_composite', 'pdf'),
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/sfig5_composite.R'



# ---- Supp Fig 2 (calibration) ---------------------------------------------------------------------------------------
def _figS2_inputs(wildcards):
    s = STRATEGIES[wildcards.strategy]
    cal = _FST.set_index('sample_id').loc[list(FIG_CALIB_FMOL)].reset_index()
    other = [sid for sid in s['sample_map'] if sid not in FIG_CALIB_FMOL]
    st = lambda sid: f"{OUTDIR}/{s['calls_dir']}/{V5_SAMPLES[sid]}/{sid}/{sid}_stats.txt"
    return dict(snv_vcf=S(cal, '_snv.vcf')(wildcards), indel_vcf=S(cal, '_indel.vcf')(wildcards),
                sbs_burden=S(cal, '_sbs_burden.txt')(wildcards), indel_burden=S(cal, '_indel_burden.txt')(wildcards),
                mkdp=[f'{OUTDIR}/dupcaller/{r.seq_id}/{r.sample_id}.mkdp_metrics.dup.txt' for r in cal.itertuples()],
                stats=[st(sid) for sid in FIG_CALIB_FMOL], stats_other=[st(sid) for sid in other])



rule figS2_calibration:
    input:
        unpack(_figS2_inputs),
    output:
        png=C('sfig2_calibration_burden_vs_fmol', 'png'),
        pdf=C('sfig2_calibration_burden_vs_fmol', 'pdf'),
        rds=P('sfig2_calibration_burden_vs_fmol', 'rds'),
        tsv=P('sfig2_calibration_burden_vs_fmol', 'tsv'),
        trend_tsv=P('sfig2_calibration_burden_vs_fmol_trend', 'tsv'),
        libsize_tsv=P('sfig2_calibration_library_size', 'tsv'),
        eff_tsv=P('sfig2_calibration_dup_rate_efficiency', 'tsv'),
        eff_other_tsv=P('sfig2_calibration_dup_rate_efficiency_other_libs', 'tsv'),
    params:
        fmol=FIG_CALIB_FMOL,
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/figure_generation/supp_calibration_strategy.R'



# ---- targets -------------------------------------------------------------------------------------------------------
# old Figure 3 (genomic features) removed; repair = Figure 3, autoimmune = Figure 4 (rules and
# panel files keep their fig4/fig5 names). final figure name -> (source template with {s} = strategy, extensions); composites + panels (copy_final_figures.sh)
FINAL_FIGURE_MAP = [
    # Supp Fig 6 (genic effects) not in the manuscript -> removed from the final set (rules kept)
    ('Figure1_wt_leaf_duplex_sequencing_overview', '{d}/figure1_composite_v2_{s}', ('png', 'pdf')),
    ('Figure2_tissue_mutation_rates', '{d}/figure2_composite_v4_{s}', ('png', 'pdf')),
    ('Figure3_dna_repair_mutants', '{d}/figure4_repair_composite_{s}', ('png', 'pdf')),
    ('Figure4_autoimmune_mutants', '{d}/figure5_autoimmune_composite_{s}', ('png', 'pdf')),
    ('FigureS1_coverage_and_id83_sd_vs_ld', '{d}/sfig1_composite_{s}', ('png', 'pdf')),
    ('FigureS2_calibration_burden_vs_dna_input', '{d}/sfig2_calibration_burden_vs_fmol_{s}', ('png', 'pdf')),
    ('FigureS3_tissue_spectra', '{d}/sfig3_composite_{s}', ('png', 'pdf')),
    ('FigureS4_dna_repair_id83_and_cross_species', '{d}/sfig4_composite_{s}', ('png', 'pdf')),  # strand bias panel removed
    ('FigureS5_autoimmune_regions_uni_coverage', '{d}/sfig5_composite_{s}', ('png', 'pdf')),
    ('panels/Figure1B_duplex_bundles_per_mutation_cdf', '{p}/col0_leaf_sd_vs_ld_duplex_ac_cdf_{s}', ('png', 'pdf')),
    ('panels/Figure1C_sd_vs_ld_burden', '{p}/fig1_burden_by_chromosome_{s}', ('png', 'pdf')),
    ('panels/Figure1D_sd_vs_ld_indel_classes', '{p}/col0_leaf_sd_vs_ld_indel_class_{s}', ('png', 'pdf')),
    ('panels/Figure1E_sd_vs_ld_sbs96_rate', '{p}/col0_leaf_sd_vs_ld_sbs96_{s}', ('png', 'pdf')),
    ('panels/FigureS1B_duplex_coverage_by_chromosome', '{p}/fig1_genome_coverage_violin_{s}', ('png', 'pdf')),
    ('panels/Figure2B_snv_rate_by_tissue', '{p}/fig2B_snv_burden_tissue_{s}', ('png',)),
    ('panels/Figure2C_indel_rate_by_tissue', '{p}/fig2C_indel_burden_tissue_{s}', ('png',)),
    ('panels/Figure2D_sbs6_proportion_by_tissue', '{p}/fig2_sbs6_D_tissue_facet_{s}', ('png',)),
    ('panels/Figure2E_duplex_bundles_per_mutation_cdf', '{p}/fig2_tissue_duplex_ac_cdf_{s}', ('png', 'pdf')),
    ('panels/Figure2F_genic_intergenic_te_observed_vs_expected', '{p}/fig2C_genic_intergenic_te_foldchange_{s}', ('png', 'pdf')),
    ('panels/Figure2G_shared_across_tissues_read_vaf', '{p}/fig2_E_read_vaf_{s}', ('png',), 'shared'),
    ('panels/Figure3B_snv_rate_by_genotype', '{p}/fig4A_snv_burden_log10_{s}', ('png', 'pdf')),
    ('panels/Figure3C_indel_rate_by_genotype', '{p}/fig4C_indel_burden_log10_{s}', ('png', 'pdf')),
    ('panels/Figure3D_indel_class_fold_change', '{p}/fig4_indel_class_foldchange_{s}', ('png', 'pdf')),
    ('panels/Figure3E_sbs96_delta_vs_wt', '{p}/fig4E_sbs96_delta_{s}', ('png', 'pdf')),
    ('panels/Figure3F_genic_intergenic_te_observed_vs_expected', '{p}/fig4F_genic_intergenic_te_oe_{s}', ('png', 'pdf')),
    ('panels/Figure3G_snv_rate_by_expression_quartile', '{p}/fig4G_shoot_expr_quartile_rate_{s}', ('png', 'pdf')),
    ('panels/Figure3H_msh2_cross_species_cosine', '{p}/fig4H_msh2_cross_species_cosine_{s}', ('png', 'pdf')),
    ('panels/Figure4B_snv_rate_by_genotype', '{p}/fig5A_nuclear_burden_{s}', ('png',)),
    ('panels/Figure4C_indel_rate_by_genotype', '{p}/fig5B_nuclear_burden_{s}', ('png',)),
    ('panels/Figure4D_duplex_molecules_per_snv_cdf', '{p}/fig5D_duplex_molecule_cdf_snv_{s}', ('png', 'pdf')),
    ('panels/Figure4E_sbs6_rate_by_genotype', '{p}/fig5E_sbs6_rate_{s}', ('png', 'pdf')),
    ('panels/Figure4F_snv_rate_by_expression_quartile', '{p}/fig5F_shoot_expr_quartile_rate_{s}', ('png', 'pdf')),  # was defense classes
    ('panels/Figure4G_nlr_domains_uni1d_mutations', '{p}/fig5F_nlr_domain_map_{s}', ('png', 'pdf')),
    ('panels/FigureS4A_msh2_id83_rate', '{p}/sfig4A_id83_rate_{s}', ('png', 'pdf')),
    ('panels/FigureS4B_cross_species_msh2_atm_sbs96_delta', FIG_IN + '/sfig4C_cross_species_sbs96_delta', ('png', 'pdf')),  # old S4B strand bias removed
    # old S5C strand bias / S5D indel CDF / S5E defense sets removed; SBS96 = S5C, ID83 = S5D
    ('panels/FigureS5C_sbs96_delta_vs_wt', '{p}/fig5E_sbs96_delta_{s}', ('png', 'pdf')),  # was Figure4E
    ('panels/FigureS5D_id83_rate_by_genotype', '{p}/sfig5D_id83_rate_{s}', ('png', 'pdf')),
    ('panels/FigureS3E_snv_rate_by_tissue_expression_quartile', '{p}/sfig3E_tissue_expr_quartile_rate_{s}', ('png', 'pdf')),
    ('TableS1_libraries', '{t}/TableS1_libraries_{s}', ('tsv', 'xlsx')),
    ('TableS2_genic_mutations', '{t}/TableS2_genic_mutations_{s}', ('tsv', 'xlsx')),
]



def figure_files(strategy):
    """(final name stem, source file) pairs for one strategy; shared-only entries dropped when it has no shared set"""
    d, p, t = (x.format(strategy=strategy) for x in (FIG_DIR, PAN, TAB))
    sh = bool(STRATEGIES[strategy].get('shared_tissue'))
    out = []
    for entry in FINAL_FIGURE_MAP:
        name, src, exts = entry[:3]
        if len(entry) > 3 and entry[3] == 'shared' and not sh:
            continue
        out += [(f'{name}.{e}', src.format(d=d, p=p, t=t, s=strategy) + f'.{e}') for e in exts]
    return out



if FINAL_STRATEGY:

    rule final_figures:
        # the paper set: final_strategy's figures copied to output/figures/final_figures/ with the paper's file names
        input:
            [src for _, src in figure_files(FINAL_STRATEGY)],
        output:
            [f'output/figures/final_figures/{dst}' for dst, _ in figure_files(FINAL_STRATEGY)],
        params:
            pairs=figure_files(FINAL_STRATEGY),
        localrule: True
        run:
            import shutil
            for dst, src in params.pairs:
                os.makedirs(os.path.dirname(f'output/figures/final_figures/{dst}'), exist_ok=True)
                shutil.copyfile(src, f'output/figures/final_figures/{dst}')

