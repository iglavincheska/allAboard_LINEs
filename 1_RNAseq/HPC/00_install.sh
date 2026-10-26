#!/usr/bin/env bash
# Ensure TElocal, TEcount/TEtranscripts, and the R/DESeq2 environment exist.
# Called by run_all.sh on the login node; it requires internet access.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"

R_ONLY=0
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != "--r-only" ) ]]; then
  echo "Usage: $0 [--r-only]" >&2
  exit 2
fi
[[ "${1:-}" == "--r-only" ]] && R_ONLY=1

[[ -s "${CONDA_SH}" ]] || { echo "ERROR: conda not found (CONDA_SH=${CONDA_SH})"; exit 1; }

telocal_ok() {
  ( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
    source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}" 2>/dev/null || exit 1
    command -v TElocal >/dev/null && TElocal --help >/dev/null 2>&1 && python -c "import pysam" 2>/dev/null )
}

if (( R_ONLY )); then
  :
elif telocal_ok; then
  echo "TElocal OK in ${TELOCAL_ENV}"
else
  echo "TElocal not usable in ${TELOCAL_ENV} -> installing (scratch) ..."
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
    module load eth_proxy 2>/dev/null || true
    source "${CONDA_SH}"
    mkdir -p "$(dirname "${TELOCAL_ENV}")"
    export CONDA_PKGS_DIRS=$(dirname "${TELOCAL_ENV}")/pkgs
    [[ -d "${TELOCAL_ENV}" ]] && conda env remove -y -p "${TELOCAL_ENV}" >/dev/null 2>&1 || true
    if ! conda create -y -p "${TELOCAL_ENV}" -c conda-forge -c bioconda telocal; then
      echo "bioconda telocal failed -> installing from GitHub"
      conda env remove -y -p "${TELOCAL_ENV}" >/dev/null 2>&1 || true
      conda create -y -p "${TELOCAL_ENV}" -c conda-forge -c bioconda python=3.9 pysam pip git
      conda run -p "${TELOCAL_ENV}" pip install --no-cache-dir "git+https://github.com/mhammell-laboratory/TElocal.git"
    fi )
  telocal_ok || { echo "ERROR: TElocal install failed - see messages above"; exit 1; }
  echo "TElocal installed in ${TELOCAL_ENV}"
fi
( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}"
  { echo "date: $(date)"; echo "env: ${TELOCAL_ENV}"; conda list | grep -iE '^(telocal|pysam|python) ';
    pip show TElocal 2>/dev/null | grep -i '^version' || true; } > "${OUT}/telocal_version.txt" )
(( R_ONLY )) || cat "${OUT}/telocal_version.txt"

tet_ok() {
  ( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"
    conda activate "${TETRANSCRIPTS_ENV}" 2>/dev/null || exit 1
    command -v TEcount >/dev/null && TEcount --help >/dev/null 2>&1 )
}

if (( R_ONLY )); then
  :
elif tet_ok; then
  echo "TEcount OK in ${TETRANSCRIPTS_ENV}"
else
  echo "TEcount not usable in ${TETRANSCRIPTS_ENV} -> installing (scratch) ..."
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; module load eth_proxy 2>/dev/null || true
    source "${CONDA_SH}"; mkdir -p "$(dirname "${TETRANSCRIPTS_ENV}")"
    export CONDA_PKGS_DIRS=$(dirname "${TETRANSCRIPTS_ENV}")/pkgs
    [[ -d "${TETRANSCRIPTS_ENV}" ]] && conda env remove -y -p "${TETRANSCRIPTS_ENV}" >/dev/null 2>&1 || true
    if ! conda create -y -p "${TETRANSCRIPTS_ENV}" -c conda-forge -c bioconda tetranscripts; then
      echo "bioconda tetranscripts failed -> installing from GitHub"
      conda env remove -y -p "${TETRANSCRIPTS_ENV}" >/dev/null 2>&1 || true
      conda create -y -p "${TETRANSCRIPTS_ENV}" -c conda-forge -c bioconda python=3.9 pysam pip git
      conda run -p "${TETRANSCRIPTS_ENV}" pip install --no-cache-dir "git+https://github.com/mhammell-laboratory/TEtranscripts.git"
    fi )
  tet_ok || { echo "ERROR: TEtranscripts install failed"; exit 1; }
fi
( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"; conda activate "${TETRANSCRIPTS_ENV}"
  { echo "date: $(date)"; echo "env: ${TETRANSCRIPTS_ENV}"; conda list | grep -iE '^(tetranscripts|pysam|python) ';
    pip show TEtranscripts 2>/dev/null | grep -i '^version' || true; } > "${OUT}/tetranscripts_version.txt" )
(( R_ONLY )) || cat "${OUT}/tetranscripts_version.txt"

r_ok() {
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"
    conda activate "${R_ENV}" 2>/dev/null || exit 1
    Rscript --no-environ -e 'suppressMessages({library(DESeq2);library(ggplot2);library(pheatmap);library(ggrepel)})' >/dev/null 2>&1 )
}

if r_ok; then
  echo "R/DESeq2 OK in ${R_ENV}"
else
  echo "R/DESeq2 not usable in ${R_ENV} -> installing (scratch, takes a few minutes) ..."
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; module load eth_proxy 2>/dev/null || true
    source "${CONDA_SH}"; mkdir -p "$(dirname "${R_ENV}")"
    export CONDA_PKGS_DIRS=$(dirname "${R_ENV}")/pkgs
    [[ -d "${R_ENV}" ]] && conda env remove -y -p "${R_ENV}" >/dev/null 2>&1 || true
    conda create -y -p "${R_ENV}" -c conda-forge -c bioconda r-base=4.3 bioconductor-deseq2 r-ggplot2 r-pheatmap r-ggrepel )
  r_ok || { echo "ERROR: R/DESeq2 install failed"; exit 1; }
  echo "R/DESeq2 installed in ${R_ENV}"
fi
