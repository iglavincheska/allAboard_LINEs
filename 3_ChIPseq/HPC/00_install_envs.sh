#!/usr/bin/env bash
# Makes sure the two conda envs exist in scratch (installs them if not). Called by run_all.sh (login node).
#   chip_tools : MACS2 2.2.9.1 (version of the original run), deepTools 3.5.5, bedtools, samtools
#   diffbind   : R + Bioconductor DiffBind
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
[[ -s "${CONDA_SH}" ]] || { echo "ERROR: conda not found (CONDA_SH=${CONDA_SH})"; exit 1; }
chk() { ( use_env "$1" 2>/dev/null || exit 1; eval "$2" >/dev/null 2>&1 ); }
install() { local env=$1; shift
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; module load eth_proxy 2>/dev/null || true
    source "${CONDA_SH}"; mkdir -p "$(dirname "$env")"; export CONDA_PKGS_DIRS=$(dirname "$env")/pkgs
    [[ -d "$env" ]] && conda env remove -y -p "$env" >/dev/null 2>&1 || true
    conda create -y -p "$env" -c conda-forge -c bioconda "$@" ); }
CHK_CHIP='macs2 --version && bamCoverage --version && bigwigAverage --help && bedtools --version && samtools --version'
CHK_DB="Rscript --no-environ -e 'suppressMessages({library(DiffBind);library(GenomicAlignments);library(Rsamtools)})'"
chk "${CHIP_ENV}" "${CHK_CHIP}" && echo "chip_tools OK" || {
  echo "installing chip_tools -> ${CHIP_ENV}"; install "${CHIP_ENV}" python=3.10 macs2=2.2.9.1 deeptools=3.5.5 bedtools samtools
  chk "${CHIP_ENV}" "${CHK_CHIP}" || { echo "ERROR: chip_tools install failed"; exit 1; }; }
chk "${DIFFBIND_ENV}" "${CHK_DB}" && echo "diffbind OK" || {
  echo "installing diffbind -> ${DIFFBIND_ENV} (several minutes)"; install "${DIFFBIND_ENV}" r-base=4.3 bioconductor-diffbind bioconductor-genomicalignments bioconductor-rsamtools
  chk "${DIFFBIND_ENV}" "${CHK_DB}" || { echo "ERROR: diffbind install failed"; exit 1; }; }
( use_env "${CHIP_ENV}"; { echo "date: $(date)"; macs2 --version 2>&1; bamCoverage --version 2>&1; bedtools --version; samtools --version | head -1; } > "${OUT}/tool_versions_chip_env.txt" )
( use_env "${DIFFBIND_ENV}"; Rscript --no-environ -e 'cat("DiffBind", as.character(packageVersion("DiffBind")), "| DESeq2", as.character(packageVersion("DESeq2")), "|", R.version.string, "\n")' >> "${OUT}/tool_versions_chip_env.txt" )
cat "${OUT}/tool_versions_chip_env.txt"
