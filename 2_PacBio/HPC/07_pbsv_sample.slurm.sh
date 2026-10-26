#!/bin/bash
# Step 07 - pbsv discover (HiFi) per sample + pbsv call per sample (SVs >= $SV_MIN_SIZE bp; input for
# te_merge_pipeline).   Output: $WORK/05_SVs/svsig/<sample>.svsig.gz, $WORK/05_SVs/per_sample/<sample>.pbsv.vcf.gz
#SBATCH --job-name=vp07_pbsv
#SBATCH --array=0-35
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/07_pbsv_sample_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); REF=$(ref_of "$ST")
gdc_modules "$BCFTOOLS_MODULE"; pb_env
pbsv --version
pbsv discover --hifi "$WORK/02_align/$S.bam" "$WORK/05_SVs/svsig/$S.svsig.gz"
V="$WORK/05_SVs/per_sample/$S.pbsv.vcf"
pbsv call --hifi -m "$SV_MIN_SIZE" -j "$SLURM_CPUS_PER_TASK" "$REF" "$WORK/05_SVs/svsig/$S.svsig.gz" "$V"
bcftools sort -Oz -o "$V.gz" "$V" && bcftools index -t "$V.gz" && rm -f "$V"
echo "$S: $(bcftools view -H -f PASS "$V.gz" | wc -l) PASS SVs"
