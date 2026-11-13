#!/bin/bash
# Step 05 - GATK HaplotypeCaller per sample, gVCF mode, ploidy 1.   Output: $WORK/04_SNPs/gvcf/<sample>.g.vcf.gz
#SBATCH --job-name=vp05_hc
#SBATCH --array=0-35
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=12:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/05_haplotypecaller_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); REF=$(ref_of "$ST")
gdc_modules "$GATK_MODULE"
gatk --java-options "-Xmx14g -XX:ParallelGCThreads=2" HaplotypeCaller -R "$REF" -I "$WORK/02_align/$S.bam" \
  -O "$WORK/04_SNPs/gvcf/$S.g.vcf.gz" -ERC GVCF --sample-ploidy 1 --native-pair-hmm-threads "$SLURM_CPUS_PER_TASK"
