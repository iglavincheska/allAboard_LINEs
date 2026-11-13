#!/bin/bash
# Step 06c (diagnostic, not in run_all.sh) - checks of the AF-based new SNPs from step 06b, per strain:
# AF bins x C>T/context/depth/strand/clustering; clonal samples as negative control; single colony vs population
# calibration (carried fraction ~ population AF).   scripts/af_validation.py
# Needs: step 06b done for the strain.  Run: sbatch --array=0,1 06c_af_validation.slurm.sh  (0 3D7, 1 IPO323, ...)
# Output: $WORK/04_SNPs/novel_callers/<strain>/af_validation_{bins,negctrl,sc_pop}.tsv
#SBATCH --job-name=vp06c_afval
#SBATCH --array=0-3
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=01:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06c_af_validation_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); D="$WORK/04_SNPs"
[[ -s "$D/novel_callers/$ST/novel_snp_classes.tsv" ]] || { echo "ERROR: run step 06b for $ST first"; exit 1; }
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/af_validation.py --strain "$ST" --samples "$SAMPLES_TSV" \
  --work "$WORK" --mpileup "$(mpileup_of "$ST")" --ref "$(ref_of "$ST")" --exclude "$(excl_of "$ST")" \
  --calls "$D/novel_callers/$ST" --min-alt "$AF_MIN_ALT" --min-af-pop "$AF_MIN_AF_POP" --min-af-sc "$AF_MIN_AF_SC" \
  --min-dp "$AF_MIN_DP" --max-depth-x "$SNP_MAX_DEPTH_X" --share-min-alt "$SHARE_MIN_ALT"
