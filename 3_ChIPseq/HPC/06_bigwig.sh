#!/usr/bin/env bash
#SBATCH --job-name=chip06_bigwig
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=1G
# array over MODES x SAMPLES: 1x (RPGC) coverage for both BAM sets (original bamCoverage settings);
# effective genome size of the genome the sample was mapped to.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick "${SLURM_ARRAY_TASK_ID}" SAMPLES; S=${ITEM}
[[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && { echo "$S: WT ancestor -> taken from 2wtParent"; exit 0; }
done_bw "$MODE" "$S" && { echo "skip $MODE/$S"; exit 0; }
use_env "${CHIP_ENV}"
REF=$(ref_line "$(sample_line "$S")" "$MODE"); mkdir -p "${OUT}/${MODE}/4_bigwig"
for k in "${KINDS[@]}"; do
  IN=$(bam_dedup "$MODE" "$k" "$S"); need "$IN"
  bamCoverage --bam "$IN" -o "$(bw_cov "$MODE" "$k" "$S")" -p "${SLURM_CPUS_PER_TASK}" \
    --normalizeUsing RPGC --effectiveGenomeSize "$(egs "$REF")" \
    --binSize "${BIN}" --extendReads "${EXTEND}" --smoothLength "${SMOOTH}" --centerReads --outFileFormat bigwig
done
mark_done "${OUT}/${MODE}/4_bigwig/$S.cov.done"
