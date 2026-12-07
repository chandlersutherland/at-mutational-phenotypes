#!/usr/bin/env bash
# DupCaller -g germline mask for the uni-1D/+ plants on reference B:
#   union of (a) the production TAIR10 germline_filt VCF of uni-1D/+, lifted to B, and (b) germline called on B in
#   the block window: joint genotyping of the 3 plants -> Tier 1 hard filters -> Tier 2 recurrence (>= 2 plants)
#   OUTSIDE the Ws block only; plus (c) every raw joint-call site with a non-ref genotype inside the block, and the
#   Chr1 hotspot HaplotypeCaller never emits.
# usage: germline_union.sh <B.fa> <chain> <tair10_germline_filt.vcf.gz> <window> <block_start> <block_end>
#                          <hotspot "CHROM POS REF ALT AF"> <out.vcf.gz> <workdir> <gvcf> [<gvcf> ...]
set -euo pipefail
FA=$1; CHAIN=$2; GERM=$3; WIN=$4; BLOCK_START=$5; BLOCK_END=$6; HOT=$7; OUTVCF=$8; OUT=$9; shift 9
GVCFS=("$@")
mkdir -p "$OUT"
LIFT="python -I $(dirname "$0")/liftvcf_to_b.py"

tier1() {  # $1 in.vcf.gz  $2 out prefix  (germline_vcf_filter Tier 1, verbatim expressions)
  gatk VariantFiltration -R $FA -V $1 \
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
    --set-filtered-genotype-to-no-call true -O $2.hardfilt.vcf.gz
  bcftools +fill-tags -Ou $2.hardfilt.vcf.gz -- -t AC,AN,AF | bcftools view -e 'INFO/AN=0' -Oz -o $2.recount.vcf.gz
  tabix -f -p vcf $2.recount.vcf.gz
  gatk SelectVariants -R $FA -V $2.recount.vcf.gz --exclude-filtered -O $2.tier1_pass.vcf.gz
}

# 1. joint genotyping of the plants' window GVCFs, Tier 1, Tier 2 recurrence outside the Ws block
gatk CombineGVCFs -R $FA $(for g in "${GVCFS[@]}"; do echo "-V $g"; done) -L $WIN -O $OUT/uni1d.combined.g.vcf.gz
gatk GenotypeGVCFs -R $FA -V $OUT/uni1d.combined.g.vcf.gz -L $WIN -O $OUT/uni1d.B.germline.vcf.gz
tier1 $OUT/uni1d.B.germline.vcf.gz $OUT/uni1d.B
gatk VariantFiltration -R $FA -V $OUT/uni1d.B.tier1_pass.vcf.gz \
  --filter-expression "vc.getHetCount() + vc.getHomVarCount() < 2 && (vc.getStart() < $BLOCK_START || vc.getStart() > $BLOCK_END)" \
  --filter-name "LowRecurrence" \
  -O $OUT/uni1d.B.recurrence_tagged.vcf.gz
gatk SelectVariants -R $FA -V $OUT/uni1d.B.recurrence_tagged.vcf.gz --exclude-filtered -O $OUT/uni1d.B.germline_filt.vcf.gz

# 2. inside the block: every raw joint-call site with a non-ref genotype (Tier 1 drops Col/Ws differences whose Col
#    allele sits below -maf in het plants), plus the hotspot (GQ 0 reference block in all plants, never emitted)
bcftools view -r Chr1:$BLOCK_START-$BLOCK_END -i 'GT="alt"' $OUT/uni1d.B.germline.vcf.gz -Ou \
  | bcftools view -G -Ou | bcftools annotate -x ^INFO/AF --set-id . -Oz -o $OUT/uni1d.B.raw_block_nonref.vcf.gz
tabix -f -p vcf $OUT/uni1d.B.raw_block_nonref.vcf.gz
read -r HC HP HR HA HAF <<< "$HOT"
{ bcftools view -h $OUT/uni1d.B.raw_block_nonref.vcf.gz; printf "%s\t%s\t.\t%s\t%s\t.\t.\tAF=%s\n" $HC $HP $HR $HA $HAF; } \
  | bcftools view -Oz -o $OUT/uni1d.B.hotspot.vcf.gz; tabix -f -p vcf $OUT/uni1d.B.hotspot.vcf.gz
bcftools concat -a -D $OUT/uni1d.B.raw_block_nonref.vcf.gz $OUT/uni1d.B.hotspot.vcf.gz -Ou \
  | bcftools sort -T $OUT -Oz -o $OUT/uni1d.B.extra_block.vcf.gz
tabix -f -p vcf $OUT/uni1d.B.extra_block.vcf.gz

# 3. lift the production TAIR10 germline_filt VCF to B
$LIFT --vcf "$GERM" --chain $CHAIN --ref-b $FA --src lifted_tair10 --out $OUT/uni1d.lifted.vcf.gz

# 4. union (sites only, INFO/AF kept; DupCaller masks by position + SNV/indel type). Records whose AF fell to 0 after
#    genotype no-calls are dropped: DupCaller ignores AF < -gaf, and concat -D would keep them over a real-AF record.
bcftools view -G $OUT/uni1d.B.germline_filt.vcf.gz -Ou | bcftools annotate -x ^INFO/AF -Ou | bcftools +fill-tags -Ou -- -t AF \
  | bcftools view -e 'MAX(INFO/AF)<0.001' -Ou | bcftools annotate --set-id . -Oz -o $OUT/uni1d.Bcalled.sites.vcf.gz
tabix -f -p vcf $OUT/uni1d.Bcalled.sites.vcf.gz
bcftools annotate -x ^INFO/AF $OUT/uni1d.lifted.vcf.gz -Oz -o $OUT/uni1d.lifted.sites.vcf.gz
tabix -f -p vcf $OUT/uni1d.lifted.sites.vcf.gz
bcftools concat -a -D $OUT/uni1d.lifted.sites.vcf.gz $OUT/uni1d.Bcalled.sites.vcf.gz $OUT/uni1d.B.extra_block.vcf.gz -Ou \
  | bcftools sort -T $OUT -Oz -o $OUTVCF
tabix -f -p vcf $OUTVCF
echo "$(date) union: $(bcftools view -H $OUTVCF | wc -l) records"
