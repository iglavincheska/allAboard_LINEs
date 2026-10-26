#!/bin/bash
# Step 03b - SNP-calling BAM per sample (all samples, parents too): primary alignments with MAPQ >= $AF_MIN_MAPQ that are
# not split (SA tag), clipped <= $SNPBAM_MAX_CLIP bp in total, NM <= $SNPBAM_MAX_DIV x aligned length.
# Used by the read counts (06b), HaplotypeCaller pool (05c), Mutect2 (05d) and the read check (06f).
# scripts/snp_bam_filter.py   Output: $WORK/02_align/<sample>.snp.bam (+ .bai, .snp_bam_stats.tsv)
#SBATCH --job-name=vp03b_snpbam
#SBATCH --array=0-35
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/03b_snp_bam_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1)
IN="$WORK/02_align/$S.bam"; [[ -s "$IN" ]] || { echo "ERROR: missing $IN (step 03)"; exit 1; }
# pysam: Clair3 env (whatshap dependency); no GDC stack (python shadowing)
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME
clair3_env
PY="$CONDA_PREFIX/bin/python3"; "$PY" -c "import pysam" || { echo "ERROR: pysam missing in $CLAIR3_ENV"; exit 1; }
echo "$S"
"$PY" /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/snp_bam_filter.py "$IN" "$(snp_bam_of "$S")" \
  "$WORK/02_align/$S.snp_bam_stats.tsv" --min-mapq "$AF_MIN_MAPQ" --max-clip "$SNPBAM_MAX_CLIP" --max-div "$SNPBAM_MAX_DIV"
[[ -s "$(snp_bam_of "$S").bai" ]] || { echo "ERROR: no index"; exit 1; }
