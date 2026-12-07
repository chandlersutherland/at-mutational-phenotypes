# Genome annotation inputs of the figures: genic / TE / intergenic region BEDs, protein-coding gene spans +
# representative-isoform features (Araport11), the WT expression atlas (Mergner et al. 2020) and its expression
# classes, the genome trinucleotide frequencies.

# Araport11 gene + TE annotation (data/; download URL in README)
GTF = 'data/Araport11_GTF_genes_transposons.current.gtf'
# WT expression atlas (Mergner et al. 2020, ArrayExpress E-MTAB-7978) as a long table (rules expression_atlas_*)
ATLAS = OUTDIR + '/annotation/expression_atlas/E-MTAB-7978_gene_tpm.csv.gz'
EXPR_CLASS_DIR = OUTDIR + '/annotation/expression_classes'
EXPR_CLASS_SETS = list(config.get('expression_classes') or {})
# protein-coding gene spans + representative-isoform features from Araport11 (rule gene_annotation)
GENE_ANN = OUTDIR + '/annotation/genes'
REGION_DIR = OUTDIR + '/annotation/regions'
# BSgenome.Athaliana.TAIR.TAIR10, forged from the TAIR10 FASTA (rule bsgenome_tair10)
BSGENOME_LIB = OUTDIR + '/annotation/R_lib'
BSGENOME_PKG = BSGENOME_LIB + '/BSgenome.Athaliana.TAIR.TAIR10'   # genic / TE / intergenic BEDs (rule region_beds)


rule index_region_bed:
    # bgzip + tabix of a region BED (read by the region burden / O/E helpers)
    input:
        bed=REGION_DIR + '/{bed_name}.bed'
    output:
        bed_gz=REGION_DIR + '/{bed_name}.bed.gz',
        tbi=REGION_DIR + '/{bed_name}.bed.gz.tbi'
    resources:
        mem_mb=lambda wildcards, attempt: 4000 * attempt
    shell:
        "sort -k1,1 -k2,2n {input.bed} | bgzip > {output.bed_gz} && tabix -p bed {output.bed_gz}"


rule genome_trinuc_freq:
    # output the count and frequency of each trinucleotide context in the genome
    input:
        tn_h5=config['reference']['fasta'] + ".tn.h5"
    output:
        genome_freq=STRAT_TRINUC
    run:
        import pandas as pd
        import h5py
        import numpy as np
        regions=['Chr1', 'Chr2', 'Chr3', 'Chr4', 'Chr5', 'ChrM', 'ChrC']

        trinuc_list = []
        for minus_base in ['A', 'T', 'C', 'G']:
            for ref_base in ['C', 'T']:
                for plus_base in ['A', 'T', 'C', 'G']:
                    trinuc_list.append(minus_base + ref_base + plus_base)
        # trinuc_list is 32 pyrimidine-centered contexts after collapsing

        tn_int = h5py.File(input.tn_h5, 'r')
        genome_counts = np.zeros(97)
        for chrom in regions:
            genome_counts += np.bincount(tn_int[chrom], minlength=97)
        genome_counts_32 = genome_counts[0:32] + genome_counts[32:64]
        genome_freq = genome_counts_32 / genome_counts_32.sum()

        pd.Series(genome_freq, index=trinuc_list).to_csv(
            output[0], header=['genome_freq'])


rule region_beds:
    # genic / TE / intergenic BEDs (Fig 2F, 3F, S5A region burden + O/E) from Araport11; read by index_region_bed
    input:
        gtf=ancient(GTF),
        fai=ancient('data/Athaliana_447_TAIR10.fa.fai'),
    output:
        genic=REGION_DIR + '/genic.bed',
        te=REGION_DIR + '/TE.bed',
        intergenic=REGION_DIR + '/intergenic.bed',
    log:
        'logs/region_beds.log',
    localrule: True
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/region_beds.py'



rule gene_annotation:
    input:
        gtf=ancient(GTF),
        fai=ancient('data/Athaliana_447_TAIR10.fa.fai'),
    output:
        genes_bed=GENE_ANN + '/pc_genes_nuclear_sorted.bed',
        features=GENE_ANN + '/rep_tx_features.rds',
    log:
        GENE_ANN + '/gene_annotation.log',
    # cluster job (R imports the whole GTF; profile set-resources: 1 thread, 16 GB, 30 min)
    conda:
        R_ENV,
    script:
        '../scripts/gene_annotation.R'



# ---- gene expression classes (config expression_classes) ---------------------------------------------------------
# Fig 3G + 4F use the 'shoot' classes (23 vegetative above-ground atlas tissues; not expressed =
# TPM < 1 in all of them, Q1-Q4 = quartiles of mean shoot TPM). Gene set and spans from the GTF.
rule expression_atlas_download:
    # processed RNA-seq of Mergner et al. 2020 (gene TPM per sample) + the sample sheet, from ArrayExpress
    output:
        abundance=OUTDIR + '/annotation/expression_atlas/RNAseq.gene.abundance.txt',
        sdrf=OUTDIR + '/annotation/expression_atlas/E-MTAB-7978.sdrf.txt',
    log:
        OUTDIR + '/annotation/expression_atlas/download.log',
    params:
        base=config['expression_atlas']['url'],
    localrule: True
    shell:
        "(curl -fsSL --retry 3 -o {output.abundance} '{params.base}/RNAseq.gene.abundance.txt' "
        "&& curl -fsSL --retry 3 -o {output.sdrf} '{params.base}/E-MTAB-7978.sdrf.txt') > {log} 2>&1"



rule expression_atlas_table:
    # long table (sample, Gene, tissue, TPM); tissue = developmental stage, organism part, sampling site from the SDRF
    input:
        abundance=OUTDIR + '/annotation/expression_atlas/RNAseq.gene.abundance.txt',
        sdrf=OUTDIR + '/annotation/expression_atlas/E-MTAB-7978.sdrf.txt',
    output:
        table=ATLAS,
    log:
        OUTDIR + '/annotation/expression_atlas/table.log',
    localrule: True
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/expression_atlas_table.py'



rule expression_classes:
    input:
        atlas=ATLAS,
        gtf=GTF,
    output:
        tsv=EXPR_CLASS_DIR + '/{class_set}/{class_set}_classes.tsv',
        not_bed=EXPR_CLASS_DIR + '/{class_set}/{class_set}_not.bed',
        q1=EXPR_CLASS_DIR + '/{class_set}/{class_set}_q1.bed',
        q2=EXPR_CLASS_DIR + '/{class_set}/{class_set}_q2.bed',
        q3=EXPR_CLASS_DIR + '/{class_set}/{class_set}_q3.bed',
        q4=EXPR_CLASS_DIR + '/{class_set}/{class_set}_q4.bed',
    log:
        EXPR_CLASS_DIR + '/{class_set}/{class_set}_classes.log',
    wildcard_constraints:
        class_set='|'.join(map(re.escape, EXPR_CLASS_SETS)) or 'NO_CLASS_SET',
    params:
        tissues=lambda wildcards: config['expression_classes'][wildcards.class_set]['tissues'],
        threshold=lambda wildcards: config['expression_classes'][wildcards.class_set].get('threshold', 1),
        chroms=[f'Chr{i}' for i in range(1, 6)],
        name=lambda wildcards: wildcards.class_set,
    localrule: True
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/expression_classes.py'


rule bsgenome_tair10:
    # TAIR10 as an R BSgenome package (ID83 / indel-context figure scripts load it from BSGENOME_LIB)
    input:
        fasta=ancient(config['reference']['fasta']),
    output:
        pkg=directory(BSGENOME_PKG),
    params:
        lib=BSGENOME_LIB,
    log:
        OUTDIR + '/annotation/bsgenome_tair10.log',
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        R_ENV,
    script:
        '../scripts/bsgenome_tair10.R'
