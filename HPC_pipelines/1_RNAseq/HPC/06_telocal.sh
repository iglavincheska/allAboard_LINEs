#!/usr/bin/env bash
#SBATCH --job-name=rna_telocal
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
# array: 1..N samples
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick_sample "${SLURM_ARRAY_TASK_ID}"
# Euler: clear modules before conda (otherwise module libraries leak into the env)
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
set +u; source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}"; set -u
ref=$(sample_ref "$SAMPLE"); d=$(ref_dir "$ref")
bam=${OUT}/2_STAR/${ref}/${SAMPLE}.Aligned.unsorted.bam
o=${OUT}/3_TElocal/${ref}; mkdir -p "$o"
done_tel "$SAMPLE" && { echo "skip $SAMPLE (counted)"; exit 0; }
need "$bam" "$d/${ref}.genes.exons.gtf" "$d/${ref}.TE.stranded.locInd"
TElocal --version 2>&1 | head -1 > "$o/${SAMPLE}.version.txt" || true
TElocal -b "$bam" \
  --GTF "$d/${ref}.genes.exons.gtf" \
  --TE  "$d/${ref}.TE.stranded.locInd" \
  --mode multi --stranded ${STRANDED} --iteration ${TE_ITER} \
  --project "$o/${SAMPLE}"
need "$o/${SAMPLE}.cntTable"
mark_done "$o/${SAMPLE}.done"
