#!/bin/bash
# Step 00 (login node, once) - software.
#   GDC modules (checked, not installed): samtools, bcftools, GATK (versions in 00_config.sh)
#   conda env $CONDA_ENV (installed here, in ~/miniconda/envs - NOT in scratch, which is purged):
#     pbmm2, pbsv, pb-cpg-tools (aligned_bam_to_cpg_scores)   [bioconda; latest versions, recorded below]
#   conda env $CLAIR3_ENV: clair3 (with its HiFi models)
#   python3: system python, standard library only.
# Writes $PIPE_DIR/software_versions.txt (exact versions for the Methods) and <env>.yml (to recreate the env).
# Usage: bash /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_install_env.sh
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
gdc_modules
echo "== GDC modules"
for m in "$SAMTOOLS_MODULE" "$BCFTOOLS_MODULE" "$GATK_MODULE"; do
    if module -t avail "$m" 2>&1 | grep -q "^$m"; then echo "  OK      $m"; else echo "  MISSING $m  -> pick an available version (module avail ${m%%/*}) and edit 00_config.sh"; fi
done
set +u; source "$CONDA_ACTIVATE"; set -u
echo "== conda env $CONDA_ENV"
if conda env list | awk '{print $1}' | grep -qx "$CONDA_ENV"; then
    echo "  exists - not reinstalled (conda env remove -n $CONDA_ENV to start over)"
else
    SOLVER=conda; command -v mamba >/dev/null && SOLVER=mamba
    $SOLVER create -y -n "$CONDA_ENV" -c conda-forge -c bioconda --strict-channel-priority pbmm2 pbsv pb-cpg-tools
fi
echo "== conda env $CLAIR3_ENV"
if conda env list | awk '{print $1}' | grep -qx "$CLAIR3_ENV"; then echo "  exists"
else
    SOLVER=conda; command -v mamba >/dev/null && SOLVER=mamba
    $SOLVER create -y -n "$CLAIR3_ENV" -c conda-forge -c bioconda --strict-channel-priority clair3
fi
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME     # GDC Python must not shadow the env's
clair3_env; command -v run_clair3.sh >/dev/null || { echo "ERROR: run_clair3.sh not in $CLAIR3_ENV"; exit 1; }
for x in python3 pypy3 samtools parallel whatshap; do [[ -x "$CONDA_PREFIX/bin/$x" ]] || echo "  WARNING: $x missing in $CLAIR3_ENV"; done
"$CONDA_PREFIX/bin/python3" -c "import torch" 2>/dev/null || {
    echo "  torch missing in $CLAIR3_ENV -> installing pytorch"
    SOLVER=conda; command -v mamba >/dev/null && SOLVER=mamba
    $SOLVER install -y -n "$CLAIR3_ENV" -c conda-forge -c bioconda pytorch; }
"$CONDA_PREFIX/bin/python3" -c "import torch; print('  torch', torch.__version__)" || { echo "ERROR: torch still not importable"; exit 1; }
echo "  Clair3 models: $(ls "$CONDA_PREFIX/bin/models/" 2>/dev/null | tr '\n' ' ')"
[[ -d "$CONDA_PREFIX/bin/models/$CLAIR3_MODEL" ]] || echo "  WARNING: model $CLAIR3_MODEL not found - set CLAIR3_MODEL in 00_config.sh"
CL3V=$(run_clair3.sh --version 2>&1 | head -1 || true); CL3P=$(conda list -n "$CLAIR3_ENV" | grep -E '^clair3 ' || true)
pb_env
for t in pbmm2 pbsv aligned_bam_to_cpg_scores; do command -v $t >/dev/null || { echo "ERROR: $t not found in $CONDA_ENV"; exit 1; }; done
gdc_modules "$SAMTOOLS_MODULE" "$BCFTOOLS_MODULE" "$GATK_MODULE"; pb_env
V="$PIPE_DIR/software_versions.txt"
{
  echo "# $(date -I)  variant_pipeline/FINAL"
  echo "samtools  $(samtools --version | head -1)"
  echo "bcftools  $(bcftools --version | head -1)"
  echo "gatk      $(gatk --version 2>/dev/null | grep -i 'GATK\|Genome Analysis' | head -1)"
  echo "pbmm2     $(pbmm2 --version 2>&1 | head -1)"
  echo "pbsv      $(pbsv --version 2>&1 | head -1)"
  echo "pb-CpG-tools $(aligned_bam_to_cpg_scores --version 2>&1 | head -1)"
  echo "python3   $(python3 --version 2>&1)"
  echo "clair3    $CL3V  (model $CLAIR3_MODEL)  $CL3P"
  conda list -n "$CONDA_ENV" | grep -E '^(pbmm2|pbsv|pb-cpg-tools|minimap2|htslib) '
} | tee "$V"
conda env export -n "$CONDA_ENV" > "$PIPE_DIR/$CONDA_ENV.yml"
echo "wrote $V and $PIPE_DIR/$CONDA_ENV.yml"
