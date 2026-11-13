#!/bin/bash
# Step 05c - GATK HaplotypeCaller per sample, gVCF mode, ploidy $GATK_POOL_PLOIDY (sample treated as a pool, so alleles
# carried by a minority of a population can be called). All samples (parents and single colonies too, so that one joint
# genotyping per strain is possible). Input: SNP-calling BAM (step 03b). Output: $WORK/04_SNPs/gvcf_p10/<sample>.g.vcf.gz
#SBATCH --job-name=vp05c_hcpool
#SBATCH --array=0-35
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=5G
#SBATCH --time=48:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/05c_hc_pool_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); REF=$(ref_of "$ST")
gdc_modules "$GATK_MODULE"
gatk --version 2>&1 | grep -i "GATK" | head -1 || true
O="$WORK/04_SNPs/gvcf_p10/$S.g.vcf.gz"
cut -f1 "$REF.fai" | grep -vx mt > "$WORK/04_SNPs/gvcf_p10/$S.intervals.list"
gatk --java-options "-Xmx18g -XX:ParallelGCThreads=2" HaplotypeCaller -R "$REF" -I "$(snp_bam_of "$S")" -O "$O" \
  -ERC GVCF --sample-ploidy "$GATK_POOL_PLOIDY" -L "$WORK/04_SNPs/gvcf_p10/$S.intervals.list" \
  --native-pair-hmm-threads "$SLURM_CPUS_PER_TASK"
[[ -s "$O.tbi" ]] || { echo "ERROR: no index for $O"; exit 1; }
echo "$S: done (ploidy $GATK_POOL_PLOIDY)"
