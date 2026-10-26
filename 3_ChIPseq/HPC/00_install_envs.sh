#!/usr/bin/env bash
# Makes sure the two conda envs exist in scratch (installs them if not). Called by run_all.sh (login node).
#   chip_tools : MACS2 2.2.9.1 (version of the original run), deepTools 3.5.5, bedtools, samtools
#   diffbind   : R 4.3 + Bioconductor DiffBind and the packages 10_diffbind.R needs at run time
#                (DiffBind loads edgeR and csaw only when it normalises; DESeq2 for the analysis)
# An existing diffbind env that lacks some of these packages is completed in place (conda install --freeze-installed,
# nothing already installed is updated); it is only recreated if DiffBind itself does not load.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
[[ -s "${CONDA_SH}" ]] || { echo "ERROR: conda not found (CONDA_SH=${CONDA_SH})"; exit 1; }
chk() { ( use_env "$1" 2>/dev/null || exit 1; eval "$2" >/dev/null 2>&1 ); }
conda_env() { ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; module load eth_proxy 2>/dev/null || true
    source "${CONDA_SH}"; mkdir -p "$(dirname "$2")"; export CONDA_PKGS_DIRS=$(dirname "$2")/pkgs
    case "$1" in
      create) [[ -d "$2" ]] && conda env remove -y -p "$2" >/dev/null 2>&1 || true
              conda create -y -p "$2" -c conda-forge -c bioconda "${@:3}";;
      add)    conda install -y -p "$2" -c conda-forge -c bioconda --freeze-installed "${@:3}";;
    esac ); }
CHK_CHIP='macs2 --version && bamCoverage --version && bigwigAverage --help && bedtools --version && samtools --version'
DB_PKGS=(DiffBind GenomicAlignments Rsamtools DESeq2 edgeR csaw)                          # R packages 10_diffbind.R needs
db_missing() { ( use_env "${DIFFBIND_ENV}" 2>/dev/null || { echo DiffBind; exit 0; }
    Rscript --no-environ -e 'p <- commandArgs(TRUE); m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]; cat(m)' \
      "${DB_PKGS[@]}" 2>/dev/null || echo DiffBind ); }

chk "${CHIP_ENV}" "${CHK_CHIP}" && echo "chip_tools OK" || {
  echo "installing chip_tools -> ${CHIP_ENV}"; conda_env create "${CHIP_ENV}" python=3.10 macs2=2.2.9.1 deeptools=3.5.5 bedtools samtools
  chk "${CHIP_ENV}" "${CHK_CHIP}" || { echo "ERROR: chip_tools install failed"; exit 1; }; }

MISS=$(db_missing)
if [[ -z "$MISS" ]]; then echo "diffbind OK (${DB_PKGS[*]})"
elif [[ " $MISS " == *" DiffBind "* ]]; then
  echo "installing diffbind -> ${DIFFBIND_ENV} (several minutes)"
  conda_env create "${DIFFBIND_ENV}" r-base=4.3 bioconductor-diffbind bioconductor-genomicalignments bioconductor-rsamtools \
    bioconductor-deseq2 bioconductor-edger bioconductor-csaw
else
  echo "diffbind env lacks: $MISS -> adding them to ${DIFFBIND_ENV} (installed packages are not changed)"
  conda_env add "${DIFFBIND_ENV}" $(for p in $MISS; do echo "bioconductor-$(echo "$p" | tr 'A-Z' 'a-z')"; done)
fi
MISS=$(db_missing); [[ -z "$MISS" ]] || { echo "ERROR: diffbind env still lacks: $MISS"; exit 1; }

( use_env "${CHIP_ENV}"; { echo "date: $(date)"; macs2 --version 2>&1; bamCoverage --version 2>&1; bedtools --version; samtools --version | head -1; } > "${OUT}/tool_versions_chip_env.txt" )
( use_env "${DIFFBIND_ENV}"; Rscript --no-environ -e 'for (p in c("DiffBind", "DESeq2", "edgeR", "csaw")) cat(p, as.character(packageVersion(p)), "| "); cat(R.version.string, "\n")' >> "${OUT}/tool_versions_chip_env.txt" )
cat "${OUT}/tool_versions_chip_env.txt"
