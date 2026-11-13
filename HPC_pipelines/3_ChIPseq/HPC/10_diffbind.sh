#!/usr/bin/env bash
#SBATCH --job-name=chip10_diffbind
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=24G
# array 1..6 = 2 contrasts x 3 marks; 2wtParent coordinates, unique BAMs, input offsets (10_diffbind.R).
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
i=$((SLURM_ARRAY_TASK_ID-1)); C=${CONTRASTS[$(( i / 3 ))]}; M=${MARKS[$(( i % 3 ))]}
done_db "$C" "$M" && { echo "skip $C $M"; exit 0; }
use_env "${DIFFBIND_ENV}"
Rscript --no-environ "${SCRIPTS}/10_diffbind.R" "${OUT}" "$C" "$M" "${SLURM_CPUS_PER_TASK}" "${FDR_TH}" "${LOG2FOLD_TH}"
done_db "$C" "$M"
