#!/bin/bash
# Step 04 - 5mC per CpG with pb-CpG-tools (combined strands, model pileup).
# Output: $WORK/03_5mC/<sample>.cpg.combined.bw, <sample>.cpg.combined.bed.gz
#SBATCH --job-name=vp04_5mC
#SBATCH --array=0-35
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/04_5mC_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); REF=$(ref_of "$ST")
gdc_modules; pb_env
aligned_bam_to_cpg_scores --version || true
aligned_bam_to_cpg_scores --bam "$WORK/02_align/$S.bam" --ref "$REF" --output-prefix "$WORK/03_5mC/$S.cpg" \
  --threads "$SLURM_CPUS_PER_TASK" --modsites-mode "$CPG_MODSITES" --pileup-mode model
ls -l "$WORK/03_5mC/$S.cpg."*
[[ -s "$WORK/03_5mC/$S.cpg.combined.bw" ]] || { echo "ERROR: no bigWig"; exit 1; }
