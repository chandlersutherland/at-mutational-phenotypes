# Raw duplex-library reads from NCBI SRA (BioProject PRJNA1153585), for a run that starts from public data.
# Off by default: FASTQs are read from data/samples/{seq_id}/{r1,r2} as listed in the sample sheet. With
# `reads_from_sra: true` (config, or --config reads_from_sra=True) every library's reads come from
# results/sra/{sample_id}_R{1,2}.fastq.gz instead, downloaded here from the run accession in config sra_runs.

SRA_RUNS = pd.read_csv(config['sra_runs'], sep='\t', dtype=str).set_index('sample_id')['sra_run'].to_dict()
_missing_sra = sorted(set(sample_table['sample_id']) - set(SRA_RUNS))
if READS_FROM_SRA and _missing_sra:
    raise ValueError(f"reads_from_sra: no SRA run in {config['sra_runs']} for {_missing_sra}")


rule sra_prefetch:
    # SRA archive of one run (prefetch retries and verifies the download; fasterq-dump then reads it locally)
    wildcard_constraints:
        sample_id='[A-Za-z0-9]+',
    output:
        sra=temp(OUTDIR + '/sra/{sample_id}/{sample_id}.sra'),
    params:
        run=lambda wildcards: SRA_RUNS[wildcards.sample_id],
    log:
        OUTDIR + '/logs/sra/{sample_id}.prefetch.log',
    conda:
        '../envs/sra.yml'
    resources:
        runtime=360,
    shell:
        """
        prefetch {params.run} --max-size u --output-file {output.sra} > {log} 2>&1
        vdb-validate {output.sra} >> {log} 2>&1
        """


rule sra_fastq:
    # paired FASTQs of one run, gzipped. Reads keep their submitted names (--seq-defline '@$sn'); the duplex barcode
    # is in the read sequence and is extracted by dup_extract_barcode as for the original FASTQs.
    input:
        sra=OUTDIR + '/sra/{sample_id}/{sample_id}.sra',
    wildcard_constraints:
        sample_id='[A-Za-z0-9]+',
    output:
        r1=OUTDIR + '/sra/{sample_id}_R1.fastq.gz',
        r2=OUTDIR + '/sra/{sample_id}_R2.fastq.gz',
    params:
        tmp=lambda wildcards: f"{config['tmpdir']}/sra_{wildcards.sample_id}",
    log:
        OUTDIR + '/logs/sra/{sample_id}.fasterq_dump.log',
    threads: 8
    conda:
        '../envs/sra.yml'
    resources:
        runtime=360,
    shell:
        """
        mkdir -p {params.tmp}
        fasterq-dump {input.sra} --split-files --skip-technical --seq-defline '@$sn' --qual-defline '+' \
            --threads {threads} --temp {params.tmp} --outdir {params.tmp} > {log} 2>&1
        pigz -p {threads} -c {params.tmp}/{wildcards.sample_id}_1.fastq > {output.r1}
        pigz -p {threads} -c {params.tmp}/{wildcards.sample_id}_2.fastq > {output.r2}
        rm -r {params.tmp}
        """
