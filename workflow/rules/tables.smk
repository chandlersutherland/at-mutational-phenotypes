# Supplementary tables (Table S1 libraries, Table S2 genic mutations) and the gene-set tables behind Fig 5 / Supp Fig 5.

NLR_BED = 'resources/nlr/all_NLR.bed'  # Col-0 NLR genes (provenance: resources/nlr/README.md)


def _strategy_vcfs(suffix):
    def f(wildcards):
        s = STRATEGIES[wildcards.strategy]
        return [f'{OUTDIR}/dupcaller/{seq}/{wildcards.strategy}/nuclear/{sid}/{sid}_{suffix}.vcf'
                for sid, seq in sorted(s['sample_map'].items())]
    return f




rule fig_table_nlr_scan:
    # Fig 5G input: PASS calls in NLR gene spans, all libraries of the strategy
    input:
        OUTDIR + '/dupcaller_strategies/{strategy}/finalize_summary.tsv',   # = all of the strategy's VCFs exist
        genes_bed=GENE_ANN + '/pc_genes_nuclear_sorted.bed',
        nlr_bed=NLR_BED,
    output:
        P('fig5F_nlr_mutations', 'tsv'),
    localrule: True
    shell:
        'STRAT={wildcards.strategy} NLR_BED={input.nlr_bed} GENES_BED={input.genes_bed} bash workflow/scripts/figure_tables/scan_nlr_mutations.sh > {output}'



rule fig_table_defense_sets:
    # Supp Fig 5E + Table S2 input: defense / immune / NLR gene-set membership and mutations of the strategy
    input:
        OUTDIR + '/dupcaller_strategies/{strategy}/finalize_summary.tsv',
        genes_bed=GENE_ANN + '/pc_genes_nuclear_sorted.bed',
        features=GENE_ANN + '/rep_tx_features.rds',
        nlr_bed=NLR_BED,
        nlr_class='resources/nlr/col0_nlr_class.tsv',
        fasta='data/Athaliana_447_TAIR10.fa',
    output:
        lst=STRAT_TABLES + '/defense_pathway_mutations_{strategy}_list.tsv',
        sets=STRAT_TABLES + '/defense_pathway_mutations_{strategy}_gene_sets.tsv',
        counts=STRAT_TABLES + '/defense_pathway_mutations_{strategy}_counts.tsv',
    log:
        'output/figures/{strategy}/logs/defense_sets.log',
    localrule: True
    conda:
        R_ENV,
    shell:
        'STRAT={wildcards.strategy} PRE=' + STRAT_TABLES + '/defense_pathway_mutations_{wildcards.strategy} '
        'GENES_BED={input.genes_bed} FEATURES={input.features} NLR_BED={input.nlr_bed} NLR_CLASS={input.nlr_class} '
        'FASTA={input.fasta} Rscript workflow/scripts/figure_tables/defense_pathway_mutations.R > {log} 2>&1'



# ---- Tables S1 / S2, Supp Fig 6, figure constants -----------------------------------------------------------------
def _table_s1_inputs(wildcards):
    # read pairs (rule fastq_read_pairs) for every library, Picard metrics for every duplex library, DupCaller stats
    # for every library in the strategy's call set
    s = STRATEGIES[wildcards.strategy]
    rows = list(sample_table.itertuples())
    return dict(
        read_pairs=[f'{OUTDIR}/qc/read_pairs/{r.seq_id}/{r.sample_id}.txt' for r in rows],
        mkdp=[f'{OUTDIR}/dupcaller/{r.seq_id}/{r.sample_id}.mkdp_metrics.dup.txt'
              for r in rows if r.library_type != 'matched_normal'],
        stats=[f"{OUTDIR}/{s['calls_dir']}/{V5_SAMPLES[sid]}/{sid}/{sid}_stats.txt" for sid in s['sample_map']],
    )


rule fig_table_s1:
    input:
        unpack(_table_s1_inputs),
        META,
        OUTDIR + '/dupcaller_strategies/{strategy}/finalize_summary.tsv',
        fai=config['reference']['fasta'] + '.fai',
    output:
        tsv=TAB + '/TableS1_libraries_{strategy}.tsv',
        xlsx=TAB + '/TableS1_libraries_{strategy}.xlsx',
    params:
        dupcaller_dir=lambda wildcards: f"{OUTDIR}/{STRATEGIES[wildcards.strategy]['calls_dir']}",
    localrule: True
    conda:
        R_ENV,
    script:
        '../scripts/supplementary_tables/table_s1_libraries.R'



rule fig_table_s2:
    # every PASS somatic mutation in a protein-coding gene, with predicted effect (Supplementary Table 2)
    input:
        snv_pass=_strategy_vcfs('snv_pass'),
        snv=_strategy_vcfs('snv'),
        indel_pass=_strategy_vcfs('indel_pass'),
        indel=_strategy_vcfs('indel'),
        samples=TAB + '/TableS1_libraries_{strategy}.tsv',
        genes_bed=GENE_ANN + '/pc_genes_nuclear_sorted.bed',
        features=GENE_ANN + '/rep_tx_features.rds',
        fasta='data/Athaliana_447_TAIR10.fa',
        gene_sets=STRAT_TABLES + '/defense_pathway_mutations_{strategy}_gene_sets.tsv',
        nlr_bed=NLR_BED,
        nlr_class='resources/nlr/col0_nlr_class.tsv',
    output:
        tsv=TAB + '/TableS2_genic_mutations_{strategy}.tsv',
        xlsx=TAB + '/TableS2_genic_mutations_{strategy}.xlsx',
    # cluster job, not localrule -- reads VCFs / coverage; the 1-CPU executor driver ran out of memory
    conda:
        R_ENV,
    script:
        '../scripts/supplementary_tables/genic_mutations_table.R'
