# Weng et al. 2019 mutation-accumulation lines (Fig 2 B/C reference band): download, map, joint-genotype, and count
# line-private mutations inside the final strategy's callable regions.

##########################
### MA Lines Download  ###
##########################

ma_lines_table = pd.read_csv(config['ma_lines'], index_col=False, dtype=str)


ma_experiments = {
    f"{g}_{t}_{a}": accs
    for (g, t, a), accs in (
        ma_lines_table[ma_lines_table['generation'] != '0']
        .groupby(['genotype', 'treatment', 'author'])['sra_accession']
        .apply(list)
        .to_dict()
        .items()
    )
}


wildcard_constraints:
    sra_accession = r"[^/.]+",    # no dots, no slashes
    #seq_id    =  r"[^/.]+",  # no dots no slashes
    #tissue= r"[^/.]+",


rule download_ma_fastq:
    # download paired-end FASTQs from NCBI SRA using fasterq-dump
    output:
        r1=OUTDIR + "/ma_lines/fastq/{sra_accession}_1.fastq",
        r2=OUTDIR + "/ma_lines/fastq/{sra_accession}_2.fastq"
    params:
        outdir=OUTDIR + "/ma_lines/fastq",
        tmpdir=config['tmpdir']
    threads: 6
    conda:
        "../envs/ma_lines.yml"
    shell:
        """
        mkdir -p {params.outdir}
        fasterq-dump {wildcards.sra_accession} \
            --split-files \
            -O {params.outdir} \
            -t {params.tmpdir} \
            -e {threads}
        """


rule bwa_map_ma:
    # align paired-end reads to the reference genome with BWA-MEM and sort by coordinate
    input:
        ref_genome=config['reference']['fasta'],
        index=expand(config['reference']['fasta'] + ".{suffix}", suffix=['amb', 'ann', 'bwt', 'pac', 'sa']),
        r1=OUTDIR + "/ma_lines/fastq/{sra_accession}_1.fastq",
        r2=OUTDIR + "/ma_lines/fastq/{sra_accession}_2.fastq"
    output:
        bam=temp("results/ma_lines/{sra_accession}.sorted.bam")
    params:
        rg=r"@RG\tID:{sra_accession}\tSM:{sra_accession}",
        tmpdir=config['tmpdir']
    threads: 16
    resources:
        mem_mb=get_mem_mb
    conda:
        "../envs/ma_lines.yml"
    shell:
        """
        set -o pipefail
        bwa mem -t {threads} -R '{params.rg}' {input.ref_genome} {input.r1} {input.r2} \
            | samtools sort -@ {threads} -m 2G -T {params.tmpdir}/{wildcards.sra_accession} -o {output.bam}
        """


rule samtools_index_ma:
    # index the sorted BAM for downstream random-access tools
    input:
        bam="results/ma_lines/{sra_accession}.sorted.bam"
    output:
        bai=temp("results/ma_lines/{sra_accession}.sorted.bam.bai")
    conda:
        "../envs/ma_lines.yml"
    shell:
        """
        samtools index {input.bam}
        """


rule mark_duplicates_ma:
    # mark PCR/optical duplicates with GATK MarkDuplicates and create a BAI index
    input:
        bam="results/ma_lines/{sra_accession}.sorted.bam",
        bai="results/ma_lines/{sra_accession}.sorted.bam.bai"
    output:
        bam=temp("results/ma_lines/{sra_accession}.markdup.bam"),
        bai=temp("results/ma_lines/{sra_accession}.markdup.bai"),
        metrics="results/ma_lines/{sra_accession}.markdup.metrics.txt"
    params:
        tmpdir=config['tmpdir']
    resources:
        mem_mb=20000
    conda:
        "../envs/ma_lines.yml"
    shell:
        """
        gatk --java-options "-Xmx16g" MarkDuplicates \
            -I {input.bam} \
            -O {output.bam} \
            -M {output.metrics} \
            --TMP_DIR {params.tmpdir} \
            --ASSUME_SORT_ORDER coordinate \
            --CREATE_INDEX true
        """

# MA lines joint genotyping, following Weng et al. 2019 (Genetics 211:703) Methods, for the Fig 2 B/C MA reference
# band (Col-0 Weng lines only; BAMs deleted again once the gVCFs exist).
#   per line : existing bwa_map_ma -> mark_duplicates_ma (temp BAMs) -> HaplotypeCaller -ERC GVCF (nuclear only)
#   per chrom: GenomicsDBImport -> GenotypeGVCFs --include-non-variant-sites (temp) -> extract
#   variants : site AN > min_an (and QD > min_qd if set; null = none, as Weng's GATK.sh); split multiallelics; a mutation = homozygous alt (1/1) in exactly
#              one line with that line's DP > min_dp_variant, and no other line carrying the allele (het or hom)
#   callable : per line, sites (variant or not) with that line's DP >= min_dp_callable and site QUAL >= min_qual
#              (GATK4 leaves QUAL missing at hom-ref sites; missing QUAL passes), counted inside the DupCaller
#              SNV / indel callable BEDs of the final strategy (rule strategy_callable_bed_<strategy>: covered in
#              >= half of the Col-0 leaf plants, minus the recurrence mask), which is also where mutations are counted
# All-sites VCFs are kept, so a new callable BED only reruns ma_joint_extract + ma_joint_burden (BEDs are params,
# not inputs: changing them does not trigger a rerun by itself -- force ma_joint_extract).
# Differences from Weng: bwa-mem (pipeline aligner) not NextGenMap, GATK 4.6 (no indel realignment step).
# Output: results/ma_lines/{experiment}_burden_dupcaller_joint.tsv (columns of _burden_dupcaller_dp3.tsv +
# indel_callable_bp), mutation list, per-line callable counts. Target: ma_joint_all.

import sys


MAJ = config['ma_joint']

MAJ_DIR = 'results/ma_lines/joint'

MAJ_EXP = MAJ['experiment']

MAJ_ACCS = ma_experiments[MAJ_EXP]

MAJ_CHROMS = MAJ['chroms']

MAJ_REF = config['reference']['fasta']
MAJ_SNV_BED, MAJ_INDEL_BED = MAJ['snv_callable_bed'], MAJ['indel_callable_bed']



MAJ_CHROM_RE = '|'.join(MAJ_CHROMS)  # per-rule constraint: other rule files use {chrom} too



rule ma_joint_gvcf:
    # HaplotypeCaller in gVCF mode on the nuclear chromosomes (Weng: diploid nuclear calls per line)
    input:
        bam='results/ma_lines/{sra_accession}.markdup.bam',
        bai='results/ma_lines/{sra_accession}.markdup.bai',
        ref=ancient(MAJ_REF),
        ref_dict=ancient(MAJ_REF.replace('.fa', '.dict')),
        ref_fai=ancient(MAJ_REF + '.fai'),
    output:
        gvcf=MAJ_DIR + '/gvcf/{sra_accession}.g.vcf.gz',
        tbi=MAJ_DIR + '/gvcf/{sra_accession}.g.vcf.gz.tbi',
    log:
        MAJ_DIR + '/gvcf/{sra_accession}.log',
    benchmark:
        MAJ_DIR + '/gvcf/{sra_accession}.benchmark.txt'
    threads: 4
    resources:
        mem_mb=16000,
        runtime=lambda wildcards, attempt: 720 * attempt,
    params:
        intervals=' '.join(f'-L {c}' for c in MAJ_CHROMS),
        tmpdir=config['tmpdir'],
    conda:
        '../envs/ma_lines.yml'
    shell:
        """
        gatk --java-options "-Xmx12g" HaplotypeCaller -R {input.ref} -I {input.bam} -O {output.gvcf} \
          -ERC GVCF {params.intervals} --native-pair-hmm-threads {threads} --sample-ploidy 2 \
          --tmp-dir {params.tmpdir} > {log} 2>&1
        """



rule ma_joint_genomicsdb:
    # one GenomicsDB workspace per chromosome over every line of the experiment
    input:
        gvcfs=expand(MAJ_DIR + '/gvcf/{acc}.g.vcf.gz', acc=MAJ_ACCS),
        tbis=expand(MAJ_DIR + '/gvcf/{acc}.g.vcf.gz.tbi', acc=MAJ_ACCS),
    output:
        db=temp(directory(MAJ_DIR + '/genomicsdb/{chrom}')),
    log:
        MAJ_DIR + '/logs/genomicsdb_{chrom}.log',
    wildcard_constraints:
        chrom=MAJ_CHROM_RE,
    threads: 4
    resources:
        mem_mb=32000,
        runtime=lambda wildcards, attempt: 480 * attempt,
    params:
        v=lambda wildcards, input: ' '.join(f'-V {g}' for g in input.gvcfs),
        tmpdir=config['tmpdir'],
    conda:
        '../envs/ma_lines.yml'
    shell:
        """
        gatk --java-options "-Xmx24g" GenomicsDBImport {params.v} --genomicsdb-workspace-path {output.db} \
          -L {wildcards.chrom} --reader-threads {threads} --tmp-dir {params.tmpdir} \
          --genomicsdb-shared-posixfs-optimizations true > {log} 2>&1
        """



rule ma_joint_genotype:
    # joint genotyping with every site emitted (Weng: GenotypeGVCFs -allSite, for the callable-site denominator)
    input:
        db=MAJ_DIR + '/genomicsdb/{chrom}',
        ref=ancient(MAJ_REF),
        ref_dict=ancient(MAJ_REF.replace('.fa', '.dict')),
        ref_fai=ancient(MAJ_REF + '.fai'),
    output:
        # kept (not temp): a new callable BED / strategy only reruns extract + burden
        vcf=MAJ_DIR + '/allsites/{chrom}.vcf.gz',
        tbi=MAJ_DIR + '/allsites/{chrom}.vcf.gz.tbi',
    log:
        MAJ_DIR + '/logs/genotype_{chrom}.log',
    benchmark:
        MAJ_DIR + '/logs/genotype_{chrom}.benchmark.txt'
    wildcard_constraints:
        chrom=MAJ_CHROM_RE,
    threads: 2
    resources:
        mem_mb=64000,  # 32000 OOM-killed all 5 chroms: GenomicsDB native memory beyond -Xmx24g
        runtime=lambda wildcards, attempt: 1440 * attempt,
    params:
        tmpdir=config['tmpdir'],
    conda:
        '../envs/ma_lines.yml'
    shell:
        """
        gatk --java-options "-Xmx24g" GenotypeGVCFs -R {input.ref} -V gendb://{input.db} -L {wildcards.chrom} \
          --include-non-variant-sites -O {output.vcf} --tmp-dir {params.tmpdir} > {log} 2>&1
        """



rule ma_joint_extract:
    # variant sites passing QD / AN (multiallelics split) with every line's GT:DP, and per-line callable-site counts
    # inside the DupCaller SNV and indel callable BEDs
    input:
        snv_bed=MAJ_SNV_BED,   # final strategy's callable regions (rule strategy_callable_bed_<strategy>)
        indel_bed=MAJ_INDEL_BED,
        vcf=MAJ_DIR + '/allsites/{chrom}.vcf.gz',
        tbi=MAJ_DIR + '/allsites/{chrom}.vcf.gz.tbi',
    output:
        variants=MAJ_DIR + '/variants/{chrom}.tsv.gz',
        callable=MAJ_DIR + '/callable/{chrom}.tsv',
    log:
        MAJ_DIR + '/logs/extract_{chrom}.log',
    wildcard_constraints:
        chrom=MAJ_CHROM_RE,
    threads: 1
    resources:
        mem_mb=8000,
        runtime=lambda wildcards, attempt: 480 * attempt,
    params:
        # min_qd null = no QD filter (Weng's GATK.sh); site filter expression built here
        site_filter=(f"INFO/QD>{MAJ['min_qd']} && " if MAJ.get('min_qd') is not None else '') + f"INFO/AN>{MAJ['min_an']}",
        dp=MAJ['min_dp_callable'],
        qual=MAJ['min_qual'],
    conda:
        '../envs/ma_lines.yml'
    shell:
        r"""
        set -o pipefail
        exec 2> {log}
        for b in {input.snv_bed} {input.indel_bed}; do [ -s "$b" ] || {{ echo "missing callable BED $b" >&2; exit 1; }}; done
        bcftools view -v snps,indels -i '{params.site_filter}' {input.vcf} -Ou \
          | bcftools norm -m -any -Ou \
          | bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/QD\t%INFO/AN[\t%GT:%DP]\n' \
          | gzip > {output.variants}
        samples=$(bcftools query -l {input.vcf} | paste -sd ' ')
        echo -e "kind\tsra_accession\tcallable_bp" > {output.callable}
        for kind in snv indel; do
          bed={input.snv_bed}; [ "$kind" = indel ] && bed={input.indel_bed}
          bcftools view -T "$bed" {input.vcf} -Ou \
            | bcftools query -f '%QUAL[\t%DP]\n' \
            | awk -F'\t' -v kind="$kind" -v samples="$samples" -v mindp={params.dp} -v minq={params.qual} '
                BEGIN {{ n = split(samples, s, " ") }}
                $1 == "." || $1 + 0 >= minq {{ for (i = 2; i <= NF; i++) if ($i != "." && $i + 0 >= mindp) c[i - 1]++ }}
                END {{ for (i = 1; i <= n; i++) printf "%s\t%s\t%d\n", kind, s[i], c[i] + 0 }}' >> {output.callable}
        done
        """



rule ma_joint_burden:
    # mutations (homozygous alt in exactly one line, DP > min_dp_variant, inside the callable BED of its type) and
    # per-line uncorrected burden with Poisson CIs, in the _burden_dupcaller_dp3.tsv column layout
    input:
        snv_bed=MAJ_SNV_BED,   # final strategy's callable regions (rule strategy_callable_bed_<strategy>)
        indel_bed=MAJ_INDEL_BED,
        variants=expand(MAJ_DIR + '/variants/{chrom}.tsv.gz', chrom=MAJ_CHROMS),
        callable=expand(MAJ_DIR + '/callable/{chrom}.tsv', chrom=MAJ_CHROMS),
        ma_lines=config['ma_lines'],
    output:
        burden=f'results/ma_lines/{MAJ_EXP}_burden_dupcaller_joint.tsv',
        mutations=MAJ_DIR + f'/{MAJ_EXP}_joint_mutations.tsv',
    log:
        MAJ_DIR + '/logs/burden.log',
    localrule: True
    params:
        accessions=MAJ_ACCS,
        min_dp_variant=MAJ['min_dp_variant'],
    conda:
        '../envs/py_tables.yml'
    script:
        '../scripts/ma_joint_burden.py'

