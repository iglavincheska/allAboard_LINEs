#!/bin/bash
# Install ClairS without containers (ClairS README "Option 3"): conda env $CLAIRS_ENV (pytorch, tqdm, clair3-illumina,
# python 3.9), clone of release $CLAIRS_VERSION into $CLAIRS_DIR, models into $CONDA_PREFIX/bin/clairs_models.
# Run once on a login node (needs internet). Safe to rerun: existing parts are kept.
# Usage: bash /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_install_clairs.sh
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME
set +u; source "$CONDA_ACTIVATE"; set -u
CONDA=$(command -v mamba || command -v conda)
if ! conda env list | awk '{print $1}' | grep -qx "$CLAIRS_ENV"; then
    "$CONDA" create -y -n "$CLAIRS_ENV" -c bioconda -c pytorch -c conda-forge pytorch tqdm clair3-illumina python=3.9.0
fi
clairs_env
echo "env: $CONDA_PREFIX"
"$CONDA_PREFIX/bin/python3" -c "import torch; print('torch', torch.__version__)"
if [[ ! -x "$CLAIRS_DIR/run_clairs" ]]; then
    mkdir -p "$(dirname "$CLAIRS_DIR")"
    git clone --branch "$CLAIRS_VERSION" --depth 1 https://github.com/HKU-BAL/ClairS.git "$CLAIRS_DIR"
fi
M="$CONDA_PREFIX/bin/clairs_models"
if [[ -z "$(ls -A "$M" 2>/dev/null)" ]]; then
    mkdir -p "$M"; T=$(mktemp -d -p /cluster/scratch/iglavinchesk)
    wget -q -O "$T/clairs_models.tar.gz" http://www.bio8.cs.hku.hk/clairs/models/clairs_models.tar.gz
    tar -zxf "$T/clairs_models.tar.gz" -C "$M"; rm -rf "$T"
fi
echo "models: $(ls "$M" | tr '\n' ' ')"
for t in pypy3 samtools parallel; do echo "$t: $(command -v $t || echo MISSING)"; done
V=$("$CLAIRS_DIR/run_clairs" --version 2>&1 | tail -1 || true)
echo "ClairS: $V ($CLAIRS_DIR)"
echo "ClairS	$V	git $CLAIRS_VERSION; conda env $CLAIRS_ENV" >> "$PIPE_DIR/software_versions.txt"
