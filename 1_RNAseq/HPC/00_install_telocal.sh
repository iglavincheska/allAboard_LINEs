#!/usr/bin/env bash
# Makes sure TElocal is usable from ${TELOCAL_ENV} (a conda env in scratch); installs it there if not.
# Called by run_all.sh on the login node (needs internet; small install). Can also be run on its own:
#   SCRIPTS=... bash $SCRIPTS/00_install_telocal.sh
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
[[ -s "${CONDA_SH}" ]] || { echo "ERROR: conda not found (CONDA_SH=${CONDA_SH}); set CONDA_SH in 00_config.sh"; exit 1; }

telocal_ok() {   # in a subshell, so the caller's environment is untouched
  ( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
    source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}" 2>/dev/null || exit 1
    command -v TElocal >/dev/null && TElocal --help >/dev/null 2>&1 && python -c "import pysam" 2>/dev/null )
}

if telocal_ok; then
  echo "TElocal OK in ${TELOCAL_ENV}"
else
  echo "TElocal not usable in ${TELOCAL_ENV} -> installing (scratch) ..."
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH
    module load eth_proxy 2>/dev/null || true          # internet access on Euler, harmless on login nodes
    source "${CONDA_SH}"
    mkdir -p "$(dirname "${TELOCAL_ENV}")"
    export CONDA_PKGS_DIRS=$(dirname "${TELOCAL_ENV}")/pkgs   # package cache in scratch, not in home
    [[ -d "${TELOCAL_ENV}" ]] && conda env remove -y -p "${TELOCAL_ENV}" >/dev/null 2>&1 || true
    # 1st choice: bioconda package; fallback: python + pysam from conda, TElocal from the Hammell-lab GitHub
    if ! conda create -y -p "${TELOCAL_ENV}" -c conda-forge -c bioconda telocal; then
      echo "bioconda telocal failed -> installing from GitHub"
      conda env remove -y -p "${TELOCAL_ENV}" >/dev/null 2>&1 || true
      conda create -y -p "${TELOCAL_ENV}" -c conda-forge -c bioconda python=3.9 pysam pip git
      conda run -p "${TELOCAL_ENV}" pip install --no-cache-dir "git+https://github.com/mhammell-laboratory/TElocal.git"
    fi )
  telocal_ok || { echo "ERROR: TElocal install failed - see messages above"; exit 1; }
  echo "TElocal installed in ${TELOCAL_ENV}"
fi
# record versions for the Methods
( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}"
  { echo "date: $(date)"; echo "env: ${TELOCAL_ENV}"; conda list | grep -iE '^(telocal|pysam|python) ' ;
    pip show TElocal 2>/dev/null | grep -i '^version' || true; } > "${OUT}/telocal_version.txt" )
cat "${OUT}/telocal_version.txt"
