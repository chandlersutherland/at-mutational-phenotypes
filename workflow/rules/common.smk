R_ENV = '../envs/r_figures.yml'  # R 4.4 + Bioconductor 3.20; figure, table and annotation rules


import os

import pandas as pd

import numpy as np

import glob


### common variables to be accessed in other rules/helper functions ###
from snakemake.utils import validate

validate(config, '../schemas/config.schema.yaml')
sample_table = pd.read_csv(config['samples'], index_col=False, dtype=str)
validate(sample_table, '../schemas/samples.schema.yaml')
assert sample_table['sample_id'].is_unique, 'duplicate sample_id in the sample sheet'

OUTDIR = config.get('outdir', 'results')
# reads from NCBI SRA (rules/download.smk) instead of data/samples/
READS_FROM_SRA = bool(config.get('reads_from_sra', False))
# per-strategy intermediate tables (recurrence masks, region O/E, unique-site counts, cross-tissue, defense sets)
STRAT_TABLES = OUTDIR + '/strategy_tables'


negative_sample_ids = ['negative_control_50', 'negative_control_100']

def sample_ids(wildcards): #test
    this_run = sample_table[sample_table['seq_id'] == wildcards.seq_id].reset_index()
    sample_ids = list(this_run['sample_id'])
    # if config['negative_control'] and wildcards.seq_id == 'negative_control':
    #     sample_ids = negative_sample_ids
  #  if config['negative_control'] and wildcards.seq_id == config['negative_seq_id']:
   #      sample_ids.append('negative_control_50')
    return sample_ids


#adapted from: https://github.com/snakemake-workflows/rna-seq-star-deseq2/blob/master/workflow/rules/common.smk
#assumes all paired end and no trimming
def get_extract_input(wildcards):
    # paired-end sample
    this_run=sample_table[sample_table['seq_id']==wildcards.seq_id].reset_index() #slightly redundant since sample_ids should be unique
    table=this_run[(this_run['sample_id']==wildcards.sample_id)].reset_index()
    if READS_FROM_SRA:
        prefix = f'{OUTDIR}/sra/{wildcards.sample_id}'
        return {'r1': prefix + '_R1.fastq.gz', 'r2': prefix + '_R2.fastq.gz'}
    r1='data/samples/'+wildcards.seq_id+'/'+table['r1'][0]
    r2='data/samples/'+wildcards.seq_id+'/'+table['r2'][0]
    return {'r1':r1, 'r2':r2}


OVERLAP_TRIM = bool(config.get('overlap_trim', False))


def get_bwa_input(wildcards):
    # dup_bwa_map reads the DupCaller-trimmed FASTQs, or their fastp overlap-trimmed copies (dup_overlap_trim)
    # when config overlap_trim is true. Off by default, so existing mapped BAMs keep their inputs unchanged.
    stem = OUTDIR + f"/dupcaller/{wildcards.seq_id}/{wildcards.sample_id}"
    suffix = "_overlaptrim" if OVERLAP_TRIM else ""
    return {'extr_R1': f"{stem}{suffix}_1.fastq", 'extr_R2': f"{stem}{suffix}_2.fastq"}


def get_mem_mb(wildcards, threads):
    return threads * 4000


#negative genotypes and samples for pairwise expansion
neg_genotype = config['negative_genotype']


def sanitize_name(s):
    # spaces -> underscores, slashes -> dashes (e.g. genotype "tcx5/6") for use in file paths --
    # Snakemake wildcards don't reject "/", so an unsanitized slash silently becomes a spurious
    # subdirectory instead of erroring
    return s.replace(' ', '_').replace('/', '-')


# sanitized genotype name mapping (spaces/slashes -> underscores/dashes for use in file paths)
sanitized_genotypes = {sanitize_name(g): g for g in sample_table['genotype'].unique()}


# sanitized individual name mapping (spaces/slashes -> underscores/dashes for use in file paths)
sanitized_individuals = {
    sanitize_name(ind): ind
    for ind in sample_table['individual'].unique()
}


def get_individual_bams(wildcards):
    individual = sanitized_individuals[wildcards.individual]
    rows = sample_table[sample_table['individual'] == individual]
    return expand(
        OUTDIR + "/dupcaller/germline/mkdp/{seq_id}/{sample_id}.mkdp_germline.bam",
        zip,
        seq_id=rows['seq_id'].tolist(),
        sample_id=rows['sample_id'].tolist()
    )


def get_individual_bais(wildcards):
    individual = sanitized_individuals[wildcards.individual]
    rows = sample_table[sample_table['individual'] == individual]
    return expand(
        OUTDIR + "/dupcaller/germline/mkdp/{seq_id}/{sample_id}.mkdp_germline.bam.bai",
        zip,
        seq_id=rows['seq_id'].tolist(),
        sample_id=rows['sample_id'].tolist()
    )


GERMLINE_EXCLUDE_SEQ_IDS = set(config.get('germline_exclude_seq_ids', []))


def _genotype_individuals(genotype):
    """Sanitized individual names belonging to one genotype group (germline joint-genotyping cohort).
    Runs listed in config germline_exclude_seq_ids are left out (e.g. the shallow 20240809 pilot)."""
    rows = sample_table[(sample_table['genotype'] == genotype) &
                        (~sample_table['seq_id'].isin(GERMLINE_EXCLUDE_SEQ_IDS))]
    return sorted({sanitize_name(ind) for ind in rows['individual'].unique()})


def get_genotype_individual_gvcfs(wildcards):
    if wildcards.genotype == 'negative_control':
        individuals = _genotype_individuals(neg_genotype)
    else:
        individuals = _genotype_individuals(sanitized_genotypes[wildcards.genotype])
    return expand(OUTDIR + "/dupcaller/germline/gvcf/{individual}.g.vcf.gz", individual=individuals)


def get_genotype_individual_gvcf_tbis(wildcards):
    if wildcards.genotype == 'negative_control':
        individuals = _genotype_individuals(neg_genotype)
    else:
        individuals = _genotype_individuals(sanitized_genotypes[wildcards.genotype])
    return expand(OUTDIR + "/dupcaller/germline/gvcf/{individual}.g.vcf.gz.tbi", individual=individuals)


# Cap on the Tier2 germline recurrence threshold (see germline_vcf_filter in
# germline.smk). Chosen from a recurrence scan of a larger Col-0/msh2/tcx5-6 cohort: oxoG-pattern (C>A/G>T) share of
# Tier1-pass SNPs stays >90% out through recurrence 4-5 in every genotype tested,
# then crashes to a ~12-17% floor (matching Col-0's clean-baseline oxoG share)
# by recurrence 8, regardless of whether the cohort has 33 or 15 individuals --
# consistent with the crash being driven by per-individual damage rate, not cohort
# size. Genotypes with fewer than this many individuals fall back to requiring
# recurrence in every individual (see get_genotype_recurrence_threshold) since 8
# is architecturally out of reach for them -- that's still the strictest bar
# available, not a guarantee of a clean result: at n=2 (e.g. atm), "found in
# every individual" is mathematically identical to the old >=2 threshold, which
# was already shown to be ~68% oxoG-contaminated for that genotype specifically.
# Set by config['germline_recurrence_min'] (this workflow: 2 plants). The germline VCF is a DupCaller -g mask, where
# masking an extra artifact site costs almost nothing but missing a germline site leaks it into the burden, so the
# threshold is kept low. Defaults to 8 if the key is absent.
GERMLINE_RECURRENCE_CAP = int(config.get('germline_recurrence_min', 8))


def get_genotype_recurrence_threshold(wildcards):
    """Min individuals a site must be het/hom-alt in to count as germline (Tier2).
    min(GERMLINE_RECURRENCE_CAP, n_individuals) so low-n genotypes still get the
    strictest bar they can support (unanimity) instead of an unreachable cutoff
    that would empty their germline mask entirely."""
    if wildcards.genotype == 'negative_control':
        n = len(_genotype_individuals(neg_genotype))
    else:
        n = len(_genotype_individuals(sanitized_genotypes[wildcards.genotype]))
    return min(GERMLINE_RECURRENCE_CAP, n)


def _genotype_for_sample(sample_id):
    """Return genotype for a regular sample_id or a merged_techreps {individual}_{tissue} id."""
    row = sample_table.loc[sample_table['sample_id'] == sample_id, 'genotype']
    if not row.empty:
        return row.iloc[0]
    for (individual, tissue) in techrep_groups.keys():
        if f"{individual}_{tissue}" == sample_id:
            return sample_table.loc[
                (sample_table['individual'] == individual) &
                (sample_table['tissue'] == tissue),
                'genotype'
            ].iloc[0]
    raise ValueError(f"Cannot determine genotype for sample_id: {sample_id}")


def get_sample_germline_vcf(wildcards):
    if wildcards.seq_id == 'negative_control':
        return OUTDIR + "/dupcaller/germline/{}.germline_filt.vcf.gz".format(sanitize_name(neg_genotype))
    genotype = _genotype_for_sample(wildcards.sample_id)
    return OUTDIR + "/dupcaller/germline/{}.germline_filt.vcf.gz".format(sanitize_name(genotype))
