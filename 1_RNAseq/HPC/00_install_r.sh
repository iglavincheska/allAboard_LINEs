#!/usr/bin/env bash
# Makes sure an R env with DESeq2 exists at ${R_ENV} (scratch); installs it if not. Called by run_all.sh.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"
r_ok() { ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"
           conda activate "${R_ENV}" 2>/dev/null || exit 1
           Rscript --no-environ -e 'suppressMessages({library(DESeq2);library(ggplot2);library(pheatmap);library(ggrepel)})' >/dev/null 2>&1 ) ; }
if r_ok; then echo "R/DESeq2 OK in ${R_ENV}"; exit 0; fi
echo "R/DESeq2 not usable in ${R_ENV} -> installing (scratch, takes a few minutes) ..."
( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; module load eth_proxy 2>/dev/null || true
  source "${CONDA_SH}"; mkdir -p "$(dirname "${R_ENV}")"
  export CONDA_PKGS_DIRS=$(dirname "${R_ENV}")/pkgs
  [[ -d "${R_ENV}" ]] && conda env remove -y -p "${R_ENV}" >/dev/null 2>&1 || true
  conda create -y -p "${R_ENV}" -c conda-forge -c bioconda r-base=4.3 bioconductor-deseq2 r-ggplot2 r-pheatmap r-ggrepel )
r_ok || { echo "ERROR: R/DESeq2 install failed"; exit 1; }
echo "R/DESeq2 installed in ${R_ENV}"
