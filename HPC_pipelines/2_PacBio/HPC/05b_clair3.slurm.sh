#!/bin/bash
# Step 05b - second SNP caller: Clair3 (HiFi model, haploid mode $CLAIR3_MODE) per sample on the step-03 BAM.
# Used for single colonies and parents (one genome per sample); populations are called by allele frequency (06b).
# Output: $WORK/04_SNPs/clair3/<sample>/merge_output.vcf.gz
#SBATCH --job-name=vp05b_clair3
#SBATCH --array=0-35
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=3G
#SBATCH --time=08:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/05b_clair3_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); REF=$(ref_of "$ST")
# NO GDC stack here: its Python (spack python 3.11) shadows the env's Python, which has torch -> "No module named torch"
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME
clair3_env
PY="$CONDA_PREFIX/bin/python3"
"$PY" -c "import torch" 2>/dev/null || { echo "ERROR: torch not importable in $CLAIR3_ENV ($PY); install it:"
    echo "  mamba install -n $CLAIR3_ENV -c conda-forge -c bioconda pytorch   (or rerun 00_install_env.sh)"; exit 1; }
echo "python: $PY ($("$PY" --version 2>&1)); torch $("$PY" -c 'import torch; print(torch.__version__)')"
M="$CONDA_PREFIX/bin/models/$CLAIR3_MODEL"
[[ -d "$M" ]] || { echo "ERROR: Clair3 model $M not found; available:"; ls "$CONDA_PREFIX/bin/models/" || true; exit 1; }
run_clair3.sh --version 2>&1 | head -1 || true
O="$WORK/04_SNPs/clair3/$S"; rm -rf "$O"; mkdir -p "$O"
run_clair3.sh --bam_fn="$WORK/02_align/$S.bam" --ref_fn="$REF" --threads="$SLURM_CPUS_PER_TASK" \
  --platform=hifi --model_path="$M" --output="$O" $CLAIR3_MODE --include_all_ctgs --snp_min_af=0.08 \
  --no_phasing_for_fa \
  --python="$PY" --pypy="$CONDA_PREFIX/bin/pypy3" --samtools="$CONDA_PREFIX/bin/samtools" \
  --parallel="$CONDA_PREFIX/bin/parallel" --whatshap="$CONDA_PREFIX/bin/whatshap"
grep -q "No module named\|Traceback" "$O/run_clair3.log" 2>/dev/null && { echo "ERROR: Clair3 python errors, see $O/run_clair3.log"; exit 1; }
[[ -s "$O/merge_output.vcf.gz" ]] || { echo "ERROR: no Clair3 output"; exit 1; }
echo "$S ($(sample_type "$S")): $(zcat "$O/merge_output.vcf.gz" | grep -vc '^#') calls"
