#!/usr/bin/env bash
#SBATCH --job-name=chip07_log2ratio
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=1G
# array over MODES x CHIPS: log2(ChIP/input) vs the input of the SAME line, same mode, same BAM set.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick "${SLURM_ARRAY_TASK_ID}" CHIPS; S=${ITEM}
[[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && { echo "$S: WT ancestor -> taken from 2wtParent"; exit 0; }
done_ratio "$MODE" "$S" && { echo "skip $MODE/$S"; exit 0; }
use_env "${CHIP_ENV}"
I=$(input_of "$S")
for k in "${KINDS[@]}"; do
  need "$(bw_cov "$MODE" "$k" "$S")" "$(bw_cov "$MODE" "$k" "$I")"
  bigwigCompare -b1 "$(bw_cov "$MODE" "$k" "$S")" -b2 "$(bw_cov "$MODE" "$k" "$I")" --operation log2 --pseudocount "${PSEUDO}" \
    --binSize "${BIN}" -p "${SLURM_CPUS_PER_TASK}" -o "$(bw_ratio "$MODE" "$k" "$S")" --outFileFormat bigwig
done
mark_done "${OUT}/${MODE}/4_bigwig/$S.ratio.done"
