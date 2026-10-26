#!/usr/bin/env bash
#SBATCH --job-name=rna_fastqc
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=1G
# array: 1..N samples. FastQC on the raw copies AND the trimmed paired reads of one sample.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick_sample "${SLURM_ARRAY_TASK_ID}"
module load stack; source "${GDC_STACK}"; module load ${QC_MODULES}
fastqc --version
for stage in raw trimmed; do
  o=${OUT}/qc/fastqc_${stage}; mkdir -p "$o"
  if [[ $stage == raw ]]; then f=("${OUT}/0_raw/${SAMPLE}_R1.fq.gz" "${OUT}/0_raw/${SAMPLE}_R2.fq.gz")
  else f=("${OUT}/1_trimmomatic/${SAMPLE}_R1_P.fq.gz" "${OUT}/1_trimmomatic/${SAMPLE}_R2_P.fq.gz"); fi
  [[ -e "$o/${SAMPLE}.done" ]] && { echo "skip $stage $SAMPLE"; continue; }
  need "${f[@]}"
  # one file per FastQC call: with several files + threads, this FastQC build analysed R2 twice and
  # never R1 (seen on Euler, stack 2025-06). Each report is checked before the step counts as done.
  for x in "${f[@]}"; do
    fastqc -t 2 -o "$o" "$x"
    need "$o/$(basename "$x" .fq.gz)_fastqc.zip"
  done
  mark_done "$o/${SAMPLE}.done"
done
