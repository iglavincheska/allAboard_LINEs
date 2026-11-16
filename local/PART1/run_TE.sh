#!/usr/bin/env bash
# TE insertions in the evolved lines, full local run:
#   1. TE merge pipeline (local/te_merge_pipeline, snakemake): annotation only -> out/te_merge/
#      per sample (pbsv per-sample VCFs + TrEMOLO) and per strain (joint pbsv VCF)
#   2. TE_00_inputs.py: every novelty / support / frequency filter -> out/TE/03.T27_18C_*.tsv
#   3. TE_01_SV_TE.py: classification and counts -> out/TE/05.T27_*.tsv (source data; no filtering, no figures)
# Run from anywhere:  bash ~/WP2/FINAL/local/run_TE.sh
#   SKIP_SNAKEMAKE=1 bash run_TE.sh   skip step 1 (merge pipeline results unchanged)
#   CORES=8 bash run_TE.sh            snakemake cores (default 4)
#   SNAKEMAKE_ENV=<env> bash run_TE.sh   conda env with snakemake and minimap2 for step 1 (default tremolo_test)
# Steps 2-3 use the active env: python3 (pandas, numpy, scipy, matplotlib).
set -euo pipefail

WP2="${WP2_ROOT:-$HOME/WP2}"
LOCAL="$WP2/FINAL/local"
TEMERGE="$LOCAL/te_merge_pipeline"
command -v python3 >/dev/null || { echo "ERROR: python3 not on PATH" >&2; exit 1; }

if [[ "${SKIP_SNAKEMAKE:-0}" != 1 ]]; then
    SMK_ENV="${SNAKEMAKE_ENV:-tremolo_test}"
    command -v conda >/dev/null || { echo "ERROR: conda not on PATH" >&2; exit 1; }
    conda run -n "$SMK_ENV" snakemake --version >/dev/null 2>&1 || \
        { echo "ERROR: snakemake not found in conda env '$SMK_ENV' (set SNAKEMAKE_ENV=<env> or SKIP_SNAKEMAKE=1)" >&2; exit 1; }
    echo "== 1/3 TE merge pipeline (snakemake in env '$SMK_ENV', config/config.yaml)"
    ( cd "$TEMERGE" && conda run --no-capture-output -n "$SMK_ENV" \
        snakemake -s workflow/Snakefile --configfile config/config.yaml -j "${CORES:-4}" )
else
    echo "== 1/3 TE merge pipeline skipped (SKIP_SNAKEMAKE=1)"
fi

cd "$LOCAL"
echo "== 2/3 TE_00_inputs.py"
python3 TE_00_inputs.py
echo "== 3/3 TE_01_SV_TE.py"
python3 TE_01_SV_TE.py

echo "Done. Tables: $LOCAL/out/TE/ (figures: FINAL/figures/*.py)"
