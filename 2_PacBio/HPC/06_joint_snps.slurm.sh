#!/bin/bash
# Step 06 - SNPs per strain: CombineGVCFs + GenotypeGVCFs (all samples of the strain, ploidy 1) -> SNPs ->
# GATK hard filters (QD<2, QUAL<30, FS>60, SOR>3, MQ<40, MQRankSum<-12.5, ReadPosRankSum<-8) -> PASS ->
# genotypes with GQ<$SNP_MIN_GQ or DP<$SNP_MIN_DP set to missing -> mt decoy / mito chimeras removed ->
# novel SNPs per evolved sample (vs parent of the same genotype; genotypes deeper than $SNP_MAX_DEPTH_X x the sample's
# mean depth treated as missing).
# Output: $WORK/04_SNPs/<strain>.snps.PASS.vcf.gz; $WORK/04_SNPs/novel/<strain>/<sample>.novel_snps.bed
#SBATCH --job-name=vp06_snps
#SBATCH --array=0-3
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=16G
#SBATCH --time=12:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06_joint_snps_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); REF=$(ref_of "$ST"); D="$WORK/04_SNPs"
gdc_modules "$GATK_MODULE" "$BCFTOOLS_MODULE"
V=(); miss=(); for s in $(strain_samples "$ST"); do
    [[ -s "$D/gvcf/$s.g.vcf.gz" && -s "$D/gvcf/$s.g.vcf.gz.tbi" ]] && V+=(-V "$D/gvcf/$s.g.vcf.gz") || miss+=("$s"); done
(( ${#miss[@]} == 0 )) || { echo "ERROR: $ST - gVCF missing for: ${miss[*]} (run step 05 for them first)"; exit 1; }
echo "$ST: $(( ${#V[@]} / 2 )) samples"
gatk --java-options "-Xmx28g" CombineGVCFs -R "$REF" "${V[@]}" -O "$D/$ST.combined.g.vcf.gz"
gatk --java-options "-Xmx28g" GenotypeGVCFs -R "$REF" -V "$D/$ST.combined.g.vcf.gz" -O "$D/$ST.raw.vcf.gz" \
  --sample-ploidy 1 --standard-min-confidence-threshold-for-calling 20.0
gatk SelectVariants -R "$REF" -V "$D/$ST.raw.vcf.gz" --select-type-to-include SNP -O "$D/$ST.snps.raw.vcf.gz"
gatk VariantFiltration -R "$REF" -V "$D/$ST.snps.raw.vcf.gz" -O "$D/$ST.snps.hf.vcf.gz" \
  --filter-name QD2  --filter-expression "QD < 2.0" \
  --filter-name QUAL --filter-expression "QUAL < 30.0" \
  --filter-name FS60 --filter-expression "FS > 60.0" \
  --filter-name SOR3 --filter-expression "SOR > 3.0" \
  --filter-name MQ40 --filter-expression "MQ < 40.0" \
  --filter-name MQRS --filter-expression "MQRankSum < -12.5" \
  --filter-name RPRS --filter-expression "ReadPosRankSum < -8.0"
bcftools view -f PASS "$D/$ST.snps.hf.vcf.gz" \
  | bcftools filter -S . -e "FMT/GQ<$SNP_MIN_GQ | FMT/DP<$SNP_MIN_DP" \
  | bcftools view -T ^"$(excl_of "$ST")" -i 'GT="alt"' -Oz -o "$D/$ST.snps.PASS.vcf.gz"
bcftools index -t "$D/$ST.snps.PASS.vcf.gz"
rm -f "$D/$ST".combined.g.vcf.gz* "$D/$ST".snps.raw.vcf.gz* "$D/$ST".snps.hf.vcf.gz*
echo "PASS SNP sites: $(bcftools view -H "$D/$ST.snps.PASS.vcf.gz" | wc -l)"
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/novel_variants.py snp "$D/$ST.snps.PASS.vcf.gz" "$SAMPLES_TSV" "$ST" "$D/novel/$ST" \
  --work "$WORK" --max-depth-x "$SNP_MAX_DEPTH_X"
