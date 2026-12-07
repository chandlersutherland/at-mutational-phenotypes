# Germline variants per genotype (GATK HaplotypeCaller per plant -> joint genotyping -> hard filters + recurrence
# filter); the filtered VCF is DupCaller's -g germline mask.

############################
###    DupCaller Call    ###
############################

# Trying the new DupCaller pipeline from Cheng et. al 2025
# First filter by germline vcf, then collect all the not-private variants

rule gatk_seq_dict:
    # make a gatk sequence dictionary for the reference genome, required for gatk tools
    input:
        ref_genome=config['reference']['fasta']
    output:
        ref_genome_dict=config['reference']['fasta'].replace('.fa', '.dict'),
        ref_genome_fai=config['reference']['fasta'] + ".fai"
    conda:
        "../envs/dupcaller.yml"
    shell:
        """
        gatk CreateSequenceDictionary -R {input.ref_genome} -O {output.ref_genome_dict}
        samtools faidx {input.ref_genome}
        """


rule merge_individual_bams:
    # merge all libraries/tissues of one individual plant into a single BAM
    # (one SM tag per individual) so each individual is genotyped as itself,
    # not blended with its siblings into one pooled pseudo-sample
    input:
        bams=get_individual_bams,
        bais=get_individual_bais,
        ref_genome_dict=config['reference']['fasta'].replace('.fa', '.dict'),
    output:
        bam=OUTDIR + "/dupcaller/germline/individual_bam/{individual}.merged.bam",
        bai=OUTDIR + "/dupcaller/germline/individual_bam/{individual}.merged.bam.bai",
    threads: 16
    resources:
        mem_mb=32000
    conda:
        "../envs/dupcaller_newinstall.yml"
    shell:
        """
        samtools merge -@ {threads} -f - {input.bams} \
        | samtools addreplacerg \
            -r $'ID:1\tSM:{wildcards.individual}\tPL:ILLUMINA' \
            -m overwrite_all -w -@ {threads} -o {output.bam} -
        samtools index -@ {threads} {output.bam}
        """


rule individual_gvcf:
    # per-individual GVCF call. Joint genotyping (see genotype_gvcfs below)
    # requires one GVCF per true genetic individual, not a BAM pooled across
    # siblings -- pooling collapses per-sample genotypes and distorts the
    # AF the downstream germline filter relies on.
    # --dont-use-soft-clipped-bases: RE digest reads have soft-clipped bases at
    # fragment ends near cut sites which would generate false variant calls
    input:
        bam=OUTDIR + "/dupcaller/germline/individual_bam/{individual}.merged.bam",
        bai=OUTDIR + "/dupcaller/germline/individual_bam/{individual}.merged.bam.bai",
        ref_genome=config['reference']['fasta'],
        ref_genome_dict=config['reference']['fasta'].replace('.fa', '.dict'),
        ref_genome_fai=config['reference']['fasta'] + ".fai",
    output:
        gvcf=OUTDIR + "/dupcaller/germline/gvcf/{individual}.g.vcf.gz",
        gvcf_tbi=OUTDIR + "/dupcaller/germline/gvcf/{individual}.g.vcf.gz.tbi",
    threads: 8
    resources:
        mem_mb=36000,
        runtime=120
    conda:
        "../envs/dupcaller_newinstall.yml"
    shell:
        """
        gatk HaplotypeCaller \
            -R {input.ref_genome} \
            -I {input.bam} \
            -O {output.gvcf} \
            -ERC GVCF \
            --native-pair-hmm-threads {threads} \
            --sample-ploidy 2 \
            --dont-use-soft-clipped-bases
        """


rule genotype_gvcfs:
    # joint-genotype every individual sharing a genotype/background into one
    # cohort VCF, giving a statistically valid AF (fraction of sibling
    # individuals carrying the allele) instead of a single blended-pool genotype
    input:
        gvcfs=get_genotype_individual_gvcfs,
        gvcf_tbis=get_genotype_individual_gvcf_tbis,
        ref_genome=config['reference']['fasta'],
        ref_genome_dict=config['reference']['fasta'].replace('.fa', '.dict'),
        ref_genome_fai=config['reference']['fasta'] + ".fai",
    output:
        combined_gvcf=temp(OUTDIR + "/dupcaller/germline/{genotype}.combined.g.vcf.gz"),
        combined_gvcf_tbi=temp(OUTDIR + "/dupcaller/germline/{genotype}.combined.g.vcf.gz.tbi"),
        germline=OUTDIR + "/dupcaller/germline/{genotype}.germline.vcf.gz",
    params:
        variant_args=lambda wildcards, input: " ".join(f"-V {g}" for g in input.gvcfs),
    threads: 8
    resources:
        mem_mb=36000
    conda:
        "../envs/dupcaller_newinstall.yml"
    shell:
        """
        gatk CombineGVCFs \
            -R {input.ref_genome} \
            {params.variant_args} \
            -O {output.combined_gvcf}
        gatk GenotypeGVCFs \
            -R {input.ref_genome} \
            -V {output.combined_gvcf} \
            -O {output.germline}
        """



rule germline_vcf_filter:
    # Tier 1: standard GATK hard-filters (SNP/indel-specific) to strip mapping/
    # sequencing artifacts, plus per-genotype DP/GQ filtering so one low-confidence
    # genotype call doesn't itself count toward the Tier 2 recurrence tag. Tier 1
    # artifacts are physically dropped from the output.
    # Tier 2: require recurrence in >= min(config germline_recurrence_min, n_individuals) individuals (see
    # get_genotype_recurrence_threshold in common.smk), tagged "LowRecurrence" and
    # physically excluded via SelectVariants --exclude-filtered below.
    #
    # This replaces an earlier design (kept sites seen in only 1 individual, on the
    # theory that with few siblings a private site is as likely to be real
    # lineage-private germline variation as an artifact). That assumption was
    # tested directly in a larger cohort (33 Col-0, 33 msh2, 15 tcx5-6 individuals): oxoG-pattern
    # (C>A/G>T) share of Tier1-pass SNPs is >90% out through recurrence 4-5 in
    # every genotype, then crashes to a ~12-17% floor by recurrence 8 -- matching
    # Col-0's independently-established clean-baseline oxoG share (15.6%) --
    # regardless of whether the cohort has 33 or 15 individuals. That crash being
    # driven by an absolute recurrence count rather than a fraction of cohort size
    # is what makes a fixed cap (rather than e.g. requiring 25% of individuals)
    # the right threshold shape here.
    # Low-n genotypes (most genotypes here) can't reach 8 -- get_genotype_recurrence_
    # threshold falls back to requiring recurrence in every individual, the
    # strictest bar available, rather than leaving the cap unreachable and
    # emptying their germline mask. That fallback is still a real, if weaker,
    # tightening for n=3-7 (e.g. csa/dnd1/snc1-1 go from "found in >=2 of 3" to
    # "found in all 3"). It does NOT fix n<=2 (e.g. atm): "found in every
    # individual" is mathematically identical to the old >=2 threshold there,
    # which was already shown to be ~68% oxoG-contaminated for that genotype --
    # there is no recurrence-based fix at that sample size, only more individuals.
    # No Hardy-Weinberg/ExcessHet-style filter is applied -- siblings from a
    # selfing parent are expected to show non-HWE segregation, not an artifact.
    input:
        germline=OUTDIR + "/dupcaller/germline/{genotype}.germline.vcf.gz",
        ref_genome=config['reference']['fasta'],
    output:
        hardfilt=temp(OUTDIR + "/dupcaller/germline/{genotype}.hardfilt.vcf.gz"),
        hardfilt_tbi=temp(OUTDIR + "/dupcaller/germline/{genotype}.hardfilt.vcf.gz.tbi"),
        recount=temp(OUTDIR + "/dupcaller/germline/{genotype}.recount.vcf.gz"),
        recount_tbi=temp(OUTDIR + "/dupcaller/germline/{genotype}.recount.vcf.gz.tbi"),
        tier1_pass=temp(OUTDIR + "/dupcaller/germline/{genotype}.tier1_pass.vcf.gz"),
        tier1_pass_tbi=temp(OUTDIR + "/dupcaller/germline/{genotype}.tier1_pass.vcf.gz.tbi"),
        recurrence_tagged=temp(OUTDIR + "/dupcaller/germline/{genotype}.recurrence_tagged.vcf.gz"),
        recurrence_tagged_tbi=temp(OUTDIR + "/dupcaller/germline/{genotype}.recurrence_tagged.vcf.gz.tbi"),
        germline_filt=OUTDIR + "/dupcaller/germline/{genotype}.germline_filt.vcf.gz",
        germline_filt_tbi=OUTDIR + "/dupcaller/germline/{genotype}.germline_filt.vcf.gz.tbi",
    threads: 4
    resources:
        mem_mb=16000
    params:
        recurrence_threshold=get_genotype_recurrence_threshold,
    conda:
        "../envs/dupcaller_newinstall.yml"
    shell:
        """
        gatk VariantFiltration \
            -R {input.ref_genome} \
            -V {input.germline} \
            --filter-expression "vc.isSNP() && QD < 2.0"                --filter-name "SNP_QD2" \
            --filter-expression "vc.isSNP() && FS > 60.0"                --filter-name "SNP_FS60" \
            --filter-expression "vc.isSNP() && MQ < 40.0"                --filter-name "SNP_MQ40" \
            --filter-expression "vc.isSNP() && MQRankSum < -12.5"        --filter-name "SNP_MQRankSum" \
            --filter-expression "vc.isSNP() && ReadPosRankSum < -8.0"    --filter-name "SNP_ReadPosRankSum" \
            --filter-expression "vc.isSNP() && SOR > 3.0"                --filter-name "SNP_SOR3" \
            --filter-expression "vc.isIndel() && QD < 2.0"               --filter-name "INDEL_QD2" \
            --filter-expression "vc.isIndel() && FS > 200.0"             --filter-name "INDEL_FS200" \
            --filter-expression "vc.isIndel() && ReadPosRankSum < -20.0" --filter-name "INDEL_ReadPosRankSum" \
            --filter-expression "vc.isIndel() && SOR > 10.0"             --filter-name "INDEL_SOR10" \
            --genotype-filter-expression "DP < 10" --genotype-filter-name "lowDP" \
            --genotype-filter-expression "GQ < 20"  --genotype-filter-name "lowGQ" \
            --set-filtered-genotype-to-no-call true \
            -O {output.hardfilt}

        # Sites where lowDP/lowGQ knocked out every sample's genotype recompute as AN=0,
        # AF=. (undefined) -- drop them here rather than pass a non-numeric AF downstream,
        # since DupCaller's germline mask (afs[ii] >= af_cutoff) can't handle "."
        bcftools +fill-tags -Ou {output.hardfilt} -- -t AC,AN,AF \
            | bcftools view -e 'INFO/AN=0' -Oz -o {output.recount}
        tabix -p vcf {output.recount}

        gatk SelectVariants \
            -R {input.ref_genome} \
            -V {output.recount} \
            --exclude-filtered \
            -O {output.tier1_pass}

        gatk VariantFiltration \
            -R {input.ref_genome} \
            -V {output.tier1_pass} \
            --filter-expression "vc.getHetCount() + vc.getHomVarCount() < {params.recurrence_threshold}" --filter-name "LowRecurrence" \
            -O {output.recurrence_tagged}

        gatk SelectVariants \
            -R {input.ref_genome} \
            -V {output.recurrence_tagged} \
            --exclude-filtered \
            -O {output.germline_filt}
        """
