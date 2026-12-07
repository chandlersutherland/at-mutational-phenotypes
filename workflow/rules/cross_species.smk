# Cross-species MSH2 / ATM knockout SBS96 deltas from published data (Fig 3H, Supp Fig 4B).
# Download supplements + reference genomes ->
# genome-wide trinucleotide denominators -> per-contrast count tables -> KO - WT deltas and cosines.
# Contrasts, downloads and genomes: config['cross_species'] (TOML, default config/cross_species.toml).
# Code: workflow/scripts/cross_species/ (mutspec package + the four step scripts; per-contrast bootstrap seed).
import tomllib


CS_TOML = config['cross_species']

CS = tomllib.loads(open(CS_TOML).read())

CS_DIR = CS['paths']['results']
CS_RAW, CS_REFS, CS_PROC = CS['paths']['raw'], CS['paths']['refs'], CS['paths']['processed']

CS_GENOMES = sorted({c['genome'] for c in CS['contrast']})

CS_CONTRASTS = [c['id'] for c in CS['contrast']]

CS_GENOME_OF = {c['id']: c['genome'] for c in CS['contrast']}

CS_ENV = f'CS_CONFIG={CS_TOML} PYTHONNOUSERSITE=1'



wildcard_constraints:
    cs_genome='|'.join(map(re.escape, CS_GENOMES)),
    cs_contrast='|'.join(map(re.escape, CS_CONTRASTS)),



rule cs_download_supplements:
    # every published supplement in the TOML [downloads] (Europe PMC / publisher / GitHub)
    output:
        [f"{CS_RAW}/{d['dest']}" for d in CS['downloads'].values()],
    log:
        'logs/cross_species/download_supplements.log',
    conda:
        '../envs/cross_species.yml'
    shell:
        '{CS_ENV} python workflow/scripts/cross_species/download.py --no-refs > {log} 2>&1'



rule cs_download_genome:
    # one reference FASTA (gzip from Ensembl / NCBI), decompressed for pyfaidx
    output:
        fa=CS_REFS + '/{cs_genome}.fa',
    log:
        'logs/cross_species/download_{cs_genome}.log',
    params:
        url=lambda wildcards: CS['genomes'][wildcards.cs_genome]['url'],
    conda:
        '../envs/cross_species.yml'
    shell:
        "(curl -fsSL --retry 3 '{params.url}' | gzip -dc > {output.fa}.part && mv {output.fa}.part {output.fa}) > {log} 2>&1"



rule cs_genome_denominators:
    # trinucleotide counts (SBS96 opportunity), ACGT bp and ID83 repeat contexts over the configured chromosomes
    input:
        fa=CS_REFS + '/{cs_genome}.fa',
    output:
        CS_PROC + '/genomes/{cs_genome}.json',
    log:
        'logs/cross_species/denominators_{cs_genome}.log',
    conda:
        '../envs/cross_species.yml'
    shell:
        '{CS_ENV} python workflow/scripts/cross_species/genome_denominators.py {wildcards.cs_genome} > {log} 2>&1'



rule cs_build_tables:
    # parse one contrast's supplement, classify variants against its genome: samples / sbs96 / id83 tables
    input:
        rules.cs_download_supplements.output,
        fa=lambda wildcards: f'{CS_REFS}/{CS_GENOME_OF[wildcards.cs_contrast]}.fa',
        genome_json=lambda wildcards: f'{CS_PROC}/genomes/{CS_GENOME_OF[wildcards.cs_contrast]}.json',
    output:
        samples=CS_PROC + '/{cs_contrast}/samples.tsv',
        sbs96=CS_PROC + '/{cs_contrast}/sbs96.tsv',
    log:
        'logs/cross_species/build_{cs_contrast}.log',
    conda:
        '../envs/cross_species.yml'
    shell:
        '{CS_ENV} python workflow/scripts/cross_species/build_tables.py {wildcards.cs_contrast} > {log} 2>&1'



rule cs_analyze:
    # KO - WT deltas per contrast (bootstrap CIs, 1000 draws, seed 1) and delta cosines between contrasts
    input:
        expand(CS_PROC + '/{cs_contrast}/samples.tsv', cs_contrast=CS_CONTRASTS),
        expand(CS_PROC + '/{cs_contrast}/sbs96.tsv', cs_contrast=CS_CONTRASTS),
    output:
        delta=CS_DIR + '/sbs96_delta.tsv',
        cosine=CS_DIR + '/sbs96_delta_cosine.tsv',
        contrasts=CS_DIR + '/contrasts.tsv',
    log:
        'logs/cross_species/analyze.log',
    conda:
        '../envs/cross_species.yml'
    shell:
        '{CS_ENV} python workflow/scripts/cross_species/analyze.py --boot 1000 --seed 1 > {log} 2>&1'

