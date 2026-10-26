#!/usr/bin/env bash
#SBATCH --job-name=rna_trimmomatic
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
# array: 1..N samples
# Trimmomatic PE with the settings of RNAreads_to_kallisto_counts.sh.
# Input: the renamed copies in ${OUT}/0_raw/ made by 01_copy_raw.sh.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick_sample "${SLURM_ARRAY_TASK_ID}"
module load stack; source "${GDC_STACK}"; module load ${TRIM_MODULES#stack }
o=${OUT}/1_trimmomatic; mkdir -p "$o"
r1=${OUT}/0_raw/${SAMPLE}_R1.fq.gz; r2=${OUT}/0_raw/${SAMPLE}_R2.fq.gz
need "$r1" "$r2" "${ADAPTERS}"
[[ -s "$o/${SAMPLE}_R1_P.fq.gz" && -s "$o/${SAMPLE}_R2_P.fq.gz" ]] && { echo "skip ${SAMPLE}"; exit 0; }
trimmomatic PE -threads "${SLURM_CPUS_PER_TASK}" \
  "$r1" "$r2" \
  "$o/${SAMPLE}_R1_P.fq.gz" "$o/${SAMPLE}_R1_U.fq.gz" \
  "$o/${SAMPLE}_R2_P.fq.gz" "$o/${SAMPLE}_R2_U.fq.gz" \
  ${TRIM_ARGS} 2> "$o/${SAMPLE}.trimmomatic.log"
tail -3 "$o/${SAMPLE}.trimmomatic.log"     # 'Both Surviving' % for the Methods
