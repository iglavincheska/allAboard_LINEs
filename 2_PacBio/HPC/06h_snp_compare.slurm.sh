#!/bin/bash
# Step 06h - per strain: new SNPs from read counts only, HaplotypeCaller ploidy-$GATK_POOL_PLOIDY + read counts, and
# Mutect2 + read counts, side by side (scripts/snp_compare.py). Needs: 06b (read counts), 06g (pool VCF), 05d (Mutect2)
# for the strain; a missing GATK set is reported as empty, so the step can run with only one of them.
# Output: $WORK/04_SNPs/compare/<strain>/{method_comparison.tsv, <sample>.calls.tsv, <sample>.union.bed}
#SBATCH --job-name=vp06h_compare
#SBATCH --array=0-3
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06h_snp_compare_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); D="$WORK/04_SNPs"
[[ -s "$(mpileup_of "$ST")" ]] || { echo "ERROR: read counts missing - run 06b for $ST"; exit 1; }
gdc_modules
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/snp_compare.py --strain "$ST" --samples "$SAMPLES_TSV" \
  --work "$WORK" --mpileup "$(mpileup_of "$ST")" --exclude "$(excl_of "$ST")" \
  --pool-vcf "$D/$ST.pool.snps.PASS.vcf.gz" --mutect2-dir "$D/mutect2" \
  --min-alt "$AF_MIN_ALT" --min-af-pop "$AF_MIN_AF_POP" --min-af-sc "$AF_MIN_AF_SC" --min-dp "$AF_MIN_DP" \
  --parent-max-alt "$AF_PARENT_MAX_ALT" --max-depth-x "$SNP_MAX_DEPTH_X" --share-min-alt "$SHARE_MIN_ALT" --both-strands "$AF_BOTH_STRANDS" \
  --out "$D/compare/$ST"
