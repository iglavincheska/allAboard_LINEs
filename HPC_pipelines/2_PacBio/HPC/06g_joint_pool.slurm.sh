#!/bin/bash
# Step 06g - joint genotyping per strain of the ploidy-$GATK_POOL_PLOIDY gVCFs (step 05c) -> SNPs -> site filters ->
# PASS. Filters: FS > 60, SOR > 3, MQ < 40, MQRankSum < -12.5, ReadPosRankSum < -8 (calling threshold QUAL 20). QD < 2 is
# NOT used (QD = quality / depth; a real allele at 10-15 % of a population has low QD), and no per-sample GQ/DP masks
# (whether a sample carries a SNP, and the parent's absence, are judged from read counts in step 06h).
# Output: $WORK/04_SNPs/<strain>.pool.snps.PASS.vcf.gz
#SBATCH --job-name=vp06g_jpool
#SBATCH --array=0-3
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=10G
#SBATCH --time=08:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06g_joint_pool_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); REF=$(ref_of "$ST"); D="$WORK/04_SNPs"
gdc_modules "$GATK_MODULE" "$BCFTOOLS_MODULE"
V=(); miss=(); for s in $(strain_samples "$ST"); do
    [[ -s "$D/gvcf_p10/$s.g.vcf.gz.tbi" ]] && V+=(-V "$D/gvcf_p10/$s.g.vcf.gz") || miss+=("$s"); done
(( ${#miss[@]} == 0 )) || { echo "ERROR: $ST - pool gVCF missing for: ${miss[*]} (run 05c)"; exit 1; }
P="$D/$ST.pool"
gatk --java-options "-Xmx16g" CombineGVCFs -R "$REF" "${V[@]}" -O "$P.combined.g.vcf.gz"
gatk --java-options "-Xmx16g" GenotypeGVCFs -R "$REF" -V "$P.combined.g.vcf.gz" -O "$P.raw.vcf.gz" \
  --sample-ploidy "$GATK_POOL_PLOIDY" --standard-min-confidence-threshold-for-calling 20.0
gatk SelectVariants -R "$REF" -V "$P.raw.vcf.gz" --select-type-to-include SNP -O "$P.snps.raw.vcf.gz"
gatk VariantFiltration -R "$REF" -V "$P.snps.raw.vcf.gz" -O "$P.snps.hf.vcf.gz" \
  --filter-name FS60 --filter-expression "FS > 60.0" \
  --filter-name SOR3 --filter-expression "SOR > 3.0" \
  --filter-name MQ40 --filter-expression "MQ < 40.0" \
  --filter-name MQRS --filter-expression "MQRankSum < -12.5" \
  --filter-name RPRS --filter-expression "ReadPosRankSum < -8.0"
echo "SNP sites: $(bcftools view -H "$P.snps.hf.vcf.gz" | wc -l); filtered by: $(bcftools query -f '%FILTER\n' "$P.snps.hf.vcf.gz" | sort | uniq -c | tr '\n' ' ')"
bcftools view -f PASS -T ^"$(excl_of "$ST")" "$P.snps.hf.vcf.gz" -Oz -o "$P.snps.PASS.vcf.gz"
bcftools index -t "$P.snps.PASS.vcf.gz"
rm -f "$P".combined.g.vcf.gz* "$P".snps.raw.vcf.gz*
echo "$ST: PASS SNP sites $(bcftools view -H "$P.snps.PASS.vcf.gz" | wc -l)"
