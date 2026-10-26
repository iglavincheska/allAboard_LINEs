#!/usr/bin/env bash
#SBATCH --job-name=rna_tecount
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
# array: 1..N samples. Family-level counts with TEcount (TEtranscripts package): same BAM, same gene GTF,
# same TE copies as TElocal, but multimappers are resolved per FAMILY (TE ids = family:family:class).
# Per-sample counting; the comparisons (DESeq2) are done downstream on the Mac.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"; pick_sample "${SLURM_ARRAY_TASK_ID}"
done_tet "$SAMPLE" && { echo "skip $SAMPLE (TEcount done)"; exit 0; }
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
set +u; source "${CONDA_SH}"; conda activate "${TETRANSCRIPTS_ENV}"; set -u
ref=$(sample_ref "$SAMPLE"); d=$(ref_dir "$ref")
bam=${OUT}/2_STAR/${ref}/${SAMPLE}.Aligned.unsorted.bam
o=${OUT}/4_TEcount/${ref}; mkdir -p "$o"
need "$bam" "$d/${ref}.genes.exons.gtf" "$(te_family_gtf "$ref")"
TEcount -b "$bam" \
  --GTF "$d/${ref}.genes.exons.gtf" \
  --TE  "$(te_family_gtf "$ref")" \
  --mode multi --stranded ${STRANDED} --iteration ${TE_ITER} \
  --project "$o/${SAMPLE}"
need "$o/${SAMPLE}.cntTable"
mark_done "$o/${SAMPLE}.done"
