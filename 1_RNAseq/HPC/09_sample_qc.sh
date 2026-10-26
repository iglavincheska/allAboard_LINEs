#!/usr/bin/env bash
#SBATCH --job-name=rna_sample_qc
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
# After TElocal: PCA, sample distances and replicate correlation -> ${OUT}/qc/sample_qc/
# (small files only: copy this folder to the Mac, no BAMs needed)
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
source "${CONDA_SH}"; conda activate "${R_ENV}"
o=${OUT}/qc/sample_qc; mkdir -p "$o"
Rscript --no-environ "${SCRIPTS}/sample_qc.R" "${SAMPLES_TSV}" "${OUT}" "$o"
need "$o/pca_coordinates.tsv"
mark_done "$o/.done"
