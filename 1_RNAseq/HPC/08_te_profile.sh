#!/usr/bin/env bash
#SBATCH --job-name=rna_te_profile
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
# array: 1..N samples. Coverage profile along every copy of one TE family (default family 1058), both
# unique-only and 1/NH-weighted, sense and antisense (te_coverage_profile.py). Not part of run_all.sh:
#   sbatch --array=1-24 --export=ALL,SCRIPTS=$SCRIPTS,FAMILY=ZYMTRI_2023_FAMILY_1058 \
#          -o $OUT/logs/%x_%A_%a.out $SCRIPTS/08_te_profile.sh
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"; pick_sample "${SLURM_ARRAY_TASK_ID}"
FAMILY=${FAMILY:-ZYMTRI_2023_FAMILY_1058}; BIN=${BIN:-25}
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
set +u; source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}"; set -u          # has python + pysam
ref=$(sample_ref "$SAMPLE"); d=$(ref_dir "$ref"); p=$(star_prefix "$SAMPLE")
o=${OUT}/6_profiles/${ref}/${FAMILY}; mkdir -p "$o"
need "${p}Aligned.sortedByCoord.bam" "${p}Aligned.sortedByCoord.bam.bai" "${p}Log.final.out" "$d/${ref}.TE.stranded.locInd.gtf"
python "${SCRIPTS}/te_coverage_profile.py" --bam "${p}Aligned.sortedByCoord.bam" --log "${p}Log.final.out" \
  --gtf "$d/${ref}.TE.stranded.locInd.gtf" --family "$FAMILY" --bin "$BIN" --sample "$SAMPLE" --out "$o/${SAMPLE}.tsv"
