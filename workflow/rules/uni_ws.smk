# uni-1D/+ reference B.
# The uni-1D/+ plants carry a Ws introgression on Chr1 around UNI, so they are called on reference B = TAIR10 with
# that block replaced by the syntenic Ws-4 segment (GCA_036941295.1) and the 5 uni-1D bases written in.
#   Ws-4 download -> TAIR10 block vs Ws-4 Chr1 (minimap2 asm20) -> reference B + TAIR10->B chain -> indexes
#   -> remap of the uni-1D/+ libraries (+ one Col-0 control, a pon2 voter on B) from FASTQ
#      (DupCaller v5 trim, bwa mem -C, optical-only MarkDuplicates; as mapping.smk) -> block BAM with all duplicates marked
#   -> per-plant window GVCFs -> germline union (-g mask; workflow/scripts/uni_ws/germline_union.sh)
# Downstream (pon.smk, config dupcaller_v5.uni_ws): genome-wide pon2 scan of the B BAMs, uni masks, calls.
# Outputs land at the paths config dupcaller_v5.uni_ws names (fasta, chain, bam_dir, germline_vcf).

from types import SimpleNamespace


UWB = config['uni_ws_build']

UWS = config['dupcaller_v5']['uni_ws']

UW_REF = UWS['fasta']                       # results/uni_ws/ref/TAIR10_uniWs4.fa

UW_REF_DIR = os.path.dirname(UW_REF)

UW_WS4 = UW_REF_DIR + '/ws4'

UW_BAM = UWS['bam_dir']

UW_GERM_DIR = os.path.dirname(UWS['germline_vcf'])

UW_LIBS = list(UWS['samples']) + [s for s in UWB['control_samples'] if s not in UWS['samples']]

UW_SEQ = {r.sample_id: r.seq_id for r in sample_table.itertuples() if r.sample_id in UW_LIBS}

UW_RX = '(?:.*:)?([0-9]+)[^:]*:([0-9]+)[^:]*:([0-9]+)[^:]*$'   # READ_NAME_REGEX of dup_mark_duplicates



wildcard_constraints:
    uw_sample='|'.join(map(re.escape, UW_LIBS)),



rule uni_ws_download_ws4:
    # Ws-4 chromosome-level assembly (NCBI GenBank); only the Chr1 sequence is used
    output:
        fa=UW_WS4 + '/ws4.fa',
    log:
        'logs/uni_ws/download_ws4.log',
    params:
        url=UWB['ws4_url'],
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        "(curl -fsSL --retry 3 '{params.url}' | gzip -dc > {output.fa}.part && mv {output.fa}.part {output.fa} "
        "&& samtools faidx {output.fa}) > {log} 2>&1"



rule uni_ws_block_paf:
    # TAIR10 Chr1 query block vs Ws-4 Chr1 (minimap2 2.28 -c --cs=long -x asm20)
    input:
        tair=ancient(config['reference']['fasta']),
        ws4=ancient(UW_WS4 + '/ws4.fa'),   # downloaded reference: never a rerun trigger
    output:
        ws4_chr=temp(UW_WS4 + '/ws4_chr1.fa'),
        block=temp(UW_WS4 + '/tair_block.fa'),
        paf=UW_WS4 + '/block_vs_ws4_asm20.paf',
    log:
        'logs/uni_ws/block_paf.log',
    params:
        ws4_chrom=UWB['ws4_chrom'],
        block=f"Chr1:{UWB['block_query_start0'] + 1}-{UWB['block_query_end']}",
    threads: 6
    conda:
        '../envs/minimap2.yml'
    shell:
        '(samtools faidx {input.ws4} {params.ws4_chrom} > {output.ws4_chr} '
        '&& samtools faidx {input.tair} {params.block} > {output.block} '
        '&& minimap2 -t {threads} -c --cs=long -x asm20 {output.ws4_chr} {output.block} > {output.paf}) 2> {log}'



rule uni_ws_build_ref:
    input:
        tair=ancient(config['reference']['fasta']),
        ws4=ancient(UW_WS4 + '/ws4.fa'),   # downloaded reference: never a rerun trigger
        paf=UW_WS4 + '/block_vs_ws4_asm20.paf',
    output:
        fa=UW_REF,
        chain=UWS['chain'],
        splice=UW_REF.replace('.fa', '.splice.tsv'),
    log:
        'logs/uni_ws/build_ref.log',
    params:
        build={k: UWB[k] for k in ('block_query_start0', 'ws4_chrom', 'left0', 'right0', 'min_run', 'uni1d_bases')},
    conda:
        '../envs/dupcaller_newinstall.yml'
    script:
        '../scripts/uni_ws/build_ref_b.py'



rule uni_ws_ref_index:
    # samtools / bwa / GATK indexes of reference B
    input:
        fa=UW_REF,
    output:
        fai=UW_REF + '.fai',
        bwt=UW_REF + '.bwt',
        dict=UW_REF.replace('.fa', '.dict'),
    log:
        'logs/uni_ws/ref_index.log',
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        '(samtools faidx {input.fa} && bwa index {input.fa} && gatk CreateSequenceDictionary -R {input.fa} -O {output.dict}) '
        '> {log} 2>&1'



rule uni_ws_trim:
    # barcode trim with DupCaller v5 (pattern as dup_extract_barcode)
    input:
        unpack(lambda wildcards: get_extract_input(SimpleNamespace(seq_id=UW_SEQ[wildcards.uw_sample],
                                                                   sample_id=wildcards.uw_sample))),
    output:
        r1=temp(UW_BAM + '/tmp/{uw_sample}_1.fastq'),
        r2=temp(UW_BAM + '/tmp/{uw_sample}_2.fastq'),
    log:
        UW_BAM + '/logs/{uw_sample}.trim.log',
    params:
        prefix=UW_BAM + '/tmp/{uw_sample}',
    conda:
        '../envs/dupcaller_v5.yml'
    shell:
        'DupCaller.py trim -i {input.r1} -i2 {input.r2} -p NNNXXXX -o {params.prefix} > {log} 2>&1'



rule uni_ws_map:
    input:
        r1=UW_BAM + '/tmp/{uw_sample}_1.fastq',
        r2=UW_BAM + '/tmp/{uw_sample}_2.fastq',
        ref=UW_REF,
        bwt=UW_REF + '.bwt',
    output:
        bam=temp(UW_BAM + '/tmp/{uw_sample}.dup.extr.bam'),
        bai=temp(UW_BAM + '/tmp/{uw_sample}.dup.extr.bam.bai'),
    log:
        UW_BAM + '/logs/{uw_sample}.map.log',
    threads: 16
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        r"""
        (bwa mem -C -t {threads} -R "@RG\tID:{wildcards.uw_sample}\tSM:{wildcards.uw_sample}\tPL:ILLUMINA" {input.ref} {input.r1} {input.r2} \
          | samtools view -bS -@ 4 - \
          | samtools sort -@ {threads} -m 2G -T {output.bam}.sort -o {output.bam} - \
          && samtools index -@ {threads} {output.bam}) > {log} 2>&1
        """



rule uni_ws_markdup:
    # optical duplicates only (as dup_mark_duplicates): the BAM DupCaller calls on and the pon2 B scan reads
    input:
        bam=UW_BAM + '/tmp/{uw_sample}.dup.extr.bam',
    output:
        bam=UW_BAM + '/{uw_sample}.mkdp.dup.bam',
        bai=UW_BAM + '/{uw_sample}.mkdp.dup.bam.bai',
        metrics=UW_BAM + '/{uw_sample}.mkdp_metrics.dup.txt',
    log:
        UW_BAM + '/logs/{uw_sample}.markdup.log',
    params:
        rx=UW_RX,
        tmp=UW_BAM + '/tmp',
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        '(gatk --java-options "-Xmx64g" MarkDuplicates -I {input.bam} -O {output.bam} -M {output.metrics} '
        '--READ_NAME_REGEX "{params.rx}" --DUPLEX_UMI --TAGGING_POLICY OpticalOnly --BARCODE_TAG DB --TMP_DIR {params.tmp} '
        '&& samtools index {output.bam}) > {log} 2>&1'



rule uni_ws_block_germline_bam:
    # the germline window with every duplicate marked (as dup_mark_duplicates_germline), for HaplotypeCaller
    input:
        bam=UW_BAM + '/{uw_sample}.mkdp.dup.bam',
    output:
        bam=UW_BAM + '/{uw_sample}.block.mkdp_germline.bam',
        bai=UW_BAM + '/{uw_sample}.block.mkdp_germline.bam.bai',
        metrics=UW_BAM + '/{uw_sample}.block.mkdp_germline_metrics.txt',
    log:
        UW_BAM + '/logs/{uw_sample}.block_germline.log',
    params:
        window=UWB['germline_window'],
        rx=UW_RX,
        tmp=UW_BAM + '/tmp',
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        '(samtools view -b -@ 4 -o {params.tmp}/{wildcards.uw_sample}.block.bam {input.bam} {params.window} '
        '&& gatk --java-options "-Dsamjdk.use_async_io_write_samtools=false" MarkDuplicates '
        '-I {params.tmp}/{wildcards.uw_sample}.block.bam -O {output.bam} -M {output.metrics} '
        '--READ_NAME_REGEX "{params.rx}" --DUPLEX_UMI --BARCODE_TAG DB --TMP_DIR {params.tmp} '
        '&& samtools index {output.bam} && rm {params.tmp}/{wildcards.uw_sample}.block.bam) > {log} 2>&1'



rule uni_ws_gvcf:
    # per-plant GVCF over the germline window (individual_gvcf flags)
    input:
        bam=UW_BAM + '/{uw_sample}.block.mkdp_germline.bam',
        ref=UW_REF,
        dict=UW_REF.replace('.fa', '.dict'),
    output:
        gvcf=UW_GERM_DIR + '/{uw_sample}.g.vcf.gz',
    log:
        UW_GERM_DIR + '/{uw_sample}.hc.log',
    params:
        window=UWB['germline_window'],
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        'gatk HaplotypeCaller -R {input.ref} -I {input.bam} -L {params.window} -O {output.gvcf} -ERC GVCF '
        '--native-pair-hmm-threads 2 --sample-ploidy 2 --dont-use-soft-clipped-bases > {log} 2>&1'



rule uni_ws_germline_union:
    input:
        gvcfs=expand(UW_GERM_DIR + '/{s}.g.vcf.gz', s=UWS['samples']),
        ref=UW_REF,
        chain=UWS['chain'],
        tair10_germline=UWB['tair10_germline_vcf'],
    output:
        vcf=UWS['germline_vcf'],
        tbi=UWS['germline_vcf'] + '.tbi',
    log:
        UW_GERM_DIR + '/germline_union.log',
    params:
        window=UWB['germline_window'],
        block_start=UWB['block_b_start'],
        block_end=UWB['block_b_end'],
        hotspot=' '.join(map(str, UWB['hotspot'])),
        workdir=UW_GERM_DIR + '/work',
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        'PYTHONNOUSERSITE=1 bash workflow/scripts/uni_ws/germline_union.sh {input.ref} {input.chain} "{input.tair10_germline}" '
        '{params.window} {params.block_start} {params.block_end} "{params.hotspot}" {output.vcf} {params.workdir} '
        '{input.gvcfs} > {log} 2>&1'

