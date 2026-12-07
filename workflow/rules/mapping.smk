# Duplex read processing: DupCaller trim (barcode extraction) -> bwa mem -> sort -> duplicate marking (duplex families);
# also the germline BAMs (duplicates marked, not collapsed) used for germline calling.

###########################
###    DupCaller Map    ###
###########################

# Trying the new DupCaller pipeline from Cheng et. al 2025
# Similar structure of map --> trim --> call as nanoseq but 3.5x more mutations
# too good to be true? let's see
# Configuration or list of samples
wildcard_constraints:
    sample_id = r"[^/.]+",    # no dots, no slashes
    seq_id    =  r"[^/.]+",  # no dots no slashes
    tissue= r"[^/.]+",


rule index_ref_genome:
    # "DupCaller uses numpyrized reference genome to perform memory-efficient reference fetching and trinucleotide context indexing."
    # Generates numpyrized reference sequences, trinucleotide contexts, and homopolymer lengths
    # Need to be in the same folder as the reference genome
    input:
        ref_genome = config['reference']['fasta'],
    output:
        expand(config['reference']['fasta'] + ".{suffix}", suffix=['hp.h5', 'ref.h5', 'tn.h5'])
    conda:
        "../envs/dupcaller_newinstall.yml"
    shell:
        """
        DupCaller.py index -f {input.ref_genome}
        """


rule dup_extract_barcode:
    #Extracts 5-primer barcodes from paired end fastqs and adds to header
    input:
        unpack(get_extract_input)
    wildcard_constraints:
        sample_id = r"[A-Z0-9]+"
    output: #not really sure how to structure the output here
        out_R1=temp(OUTDIR + "/dupcaller/{seq_id}/{sample_id}_1.fastq"),
        out_R2=temp(OUTDIR + "/dupcaller/{seq_id}/{sample_id}_2.fastq")
    conda:
        "../envs/dupcaller_newinstall.yml"
    threads: 4
    params:
          #For HpyCH4V/AluI libraries, match 3 skip 4 barcode pattern
          barcode_pattern="NNNXXXX",
          out_prefix=OUTDIR + "/dupcaller/{seq_id}/{sample_id}"
    shell:
          """
          DupCaller.py trim -i {input.r1} -i2 {input.r2} -p {params.barcode_pattern} -o {params.out_prefix}
          """


rule dup_bwa_map: #conda version
    # The -C tag appends FASTQ comment to sam output to transfer read meta information (barcode) to the SAM output
    wildcard_constraints:
        sample_id = r"[A-Z0-9]+"
    input:
        unpack(get_bwa_input),  # extr_R1/extr_R2: barcode-trimmed FASTQs, overlap-trimmed when config overlap_trim
        ref_genome=config['reference']['fasta'],
        index=expand(config['reference']['fasta'] + ".{suffix}", suffix=['amb', 'ann', 'bwt', 'pac', 'sa'])
    output:
        mapped=temp(OUTDIR + "/dupcaller/{seq_id}/{sample_id}.extr.bam"),
       # index=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.dup.extr.bam.bai" #could make temp and just save the bam file?
    resources:
        mem_mb=get_mem_mb
    conda:
        "../envs/dupcaller.yml"
    threads: 10 #why only 10? only ran with 2, so super slow [E::bwa_set_rg] the read group line contained literal <tab> characters -- replace with escaped tabs: \t
    shell:
        """
        bwa mem -C -t {threads} -R "@RG\\tID:{wildcards.sample_id}\\tSM:{wildcards.sample_id}\\tPL:ILLUMINA" {input.ref_genome} {input.extr_R1} {input.extr_R2} | samtools view -bS -@ {threads} -o {output.mapped}
        """




rule dup_samtools: #conda version
    # wildcard_constraints:
    #     sample_id = r"[A-Z0-9]+"#need an index for mark duplicates
    input:
        mapped=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.extr.bam",
    output:
        mapped=temp(OUTDIR + "/dupcaller/{seq_id}/{sample_id}.dup.extr.bam"),
        index=temp(OUTDIR + "/dupcaller/{seq_id}/{sample_id}.dup.extr.bam.bai") #could make temp and just save the bam file?
    params:
        tmpdir=config['tmpdir']
    resources:
        mem_mb=get_mem_mb
    conda:
        "../envs/dupcaller.yml"
    threads: 16
    shell:
        """
        samtools sort -@ {threads} -m 3G -T {params.tmpdir}/{wildcards.sample_id} -o {output.mapped} {input.mapped}
        samtools index -@ {threads} {output.mapped}
        """


rule dup_mark_duplicates:
    # wildcard_constraints:
    #     sample_id = r"[A-Z0-9]+"
    # run gatk mark duplicates on sample and matched normal bams
    # Tagging policy is optical only to preserve PCR duplicates, which we want!
    input:
        mapped=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.dup.extr.bam",
        index=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.dup.extr.bam.bai"
    output:
        marked=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.mkdp.dup.bam", #make temp when satisfied with dupcalling pipeline
        metrics=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.mkdp_metrics.dup.txt"
    conda:
        "../envs/dupcaller.yml"
    threads: 10
    shell:
        """
        gatk MarkDuplicates -I {input.mapped} -O {output.marked} -M {output.metrics} --READ_NAME_REGEX "(?:.*:)?([0-9]+)[^:]*:([0-9]+)[^:]*:([0-9]+)[^:]*$" --DUPLEX_UMI --TAGGING_POLICY OpticalOnly --BARCODE_TAG DB
        """


rule dup_mark_duplicates_germline:
    # re-run MarkDuplicates on the already-computed .mkdp.dup.bam (not the temp
    # .dup.extr.bam it was built from -- that's deleted once dup_mark_duplicates
    # consumes it, and re-deriving it means re-mapping from raw fastqs) with the
    # default (All) tagging policy instead of OpticalOnly, so PCR duplicates get
    # the 0x400 flag and HaplotypeCaller's default duplicate filter gives
    # molecule-level depth for germline genotyping (see germline filtering
    # strategy doc). MarkDuplicates recomputes duplicate sets from alignment
    # coordinates/UMI rather than trusting pre-existing flags, and .mkdp.dup.bam
    # has identical alignments to .dup.extr.bam (MarkDuplicates only flags reads,
    # it doesn't remap), so this keeps the germline resource's covered loci
    # matched to what DupCaller actually calls on without repeating alignment.
    input:
        mapped=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.mkdp.dup.bam",
        index=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.mkdp.dup.bam.bai"
    output:
        marked=OUTDIR + "/dupcaller/germline/mkdp/{seq_id}/{sample_id}.mkdp_germline.bam",
        marked_index=OUTDIR + "/dupcaller/germline/mkdp/{seq_id}/{sample_id}.mkdp_germline.bam.bai",
        metrics=OUTDIR + "/dupcaller/germline/mkdp/{seq_id}/{sample_id}.mkdp_germline_metrics.txt"
    conda:
        "../envs/dupcaller.yml"
    threads: 10
    shell:
        """
        gatk --java-options "-Dsamjdk.use_async_io_write_samtools=false" MarkDuplicates -I {input.mapped} -O {output.marked} -M {output.metrics} --READ_NAME_REGEX "(?:.*:)?([0-9]+)[^:]*:([0-9]+)[^:]*:([0-9]+)[^:]*$" --DUPLEX_UMI --BARCODE_TAG DB
        samtools index -@ {threads} {output.marked}
        """


rule dup_samtools_2: #conda version
    # The -C tag appends FASTQ comment to sam output to transfer read meta information (barcode) to the SAM output
    # seq_id 'merged_techreps' is reserved for merged technical-replicate BAMs, which are not indexed here
    wildcard_constraints:
        seq_id="(?!merged_techreps).*"
    input:
        marked=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.mkdp.dup.bam",
    output:
        marked_index=OUTDIR + "/dupcaller/{seq_id}/{sample_id}.mkdp.dup.bam.bai",
    resources:
        mem_mb=get_mem_mb
    conda:
        "../envs/dupcaller.yml"
    threads: 16
    shell:
        """
        samtools index -@ {threads} {input.marked}
        """




rule fastq_read_pairs:
    # read pairs sequenced per library (Table S1): R1 records of the library's FASTQ, from data/samples/ or SRA
    input:
        unpack(get_extract_input),
    output:
        OUTDIR + '/qc/read_pairs/{seq_id}/{sample_id}.txt',
    log:
        OUTDIR + '/logs/read_pairs/{seq_id}/{sample_id}.log',
    resources:
        runtime=120,
    shell:
        "(gzip -cdf {input.r1} | awk 'END {{ if (NR % 4) exit 1; print NR / 4 }}' > {output}) 2> {log}"
