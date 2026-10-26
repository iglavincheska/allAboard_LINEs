#!/usr/bin/env bash
# Makes sure TEcount (TEtranscripts package) is usable from ${TETRANSCRIPTS_ENV} (scratch); installs it if not.
# Called by run_all.sh on the login node.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"
[[ -s "${CONDA_SH}" ]] || { echo "ERROR: conda not found (CONDA_SH=${CONDA_SH})"; exit 1; }
tet_ok() { ( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"
             conda activate "${TETRANSCRIPTS_ENV}" 2>/dev/null || exit 1
             command -v TEcount >/dev/null && TEcount --help >/dev/null 2>&1 ) ; }
if tet_ok; then echo "TEcount OK in ${TETRANSCRIPTS_ENV}"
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
  { echo "date: $(date)"; echo "env: ${TETRANSCRIPTS_ENV}"; conda list | grep -iE '^(tetranscripts|pysam|python) ' ;
    pip show TEtranscripts 2>/dev/null | grep -i '^version' || true; } > "${OUT}/tetranscripts_version.txt" )
cat "${OUT}/tetranscripts_version.txt"
