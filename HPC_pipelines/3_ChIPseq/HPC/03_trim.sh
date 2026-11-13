#!/usr/bin/env bash
#SBATCH --job-name=chip03_trim
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
# array 1..N samples (shared by both mapping modes). Settings of the original run.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick1 "${SLURM_ARRAY_TASK_ID}" SAMPLES; S=${ITEM}
done_trim "$S" && { echo "skip $S"; exit 0; }
module load ${MOD_TRIM}
T=${OUT}/1_trim; mkdir -p "$T"; need "${OUT}/0_raw/${S}_1.fq.gz" "${OUT}/0_raw/${S}_2.fq.gz" "${ADAPTERS}"
trimmomatic PE -threads "${SLURM_CPUS_PER_TASK}" "${OUT}/0_raw/${S}_1.fq.gz" "${OUT}/0_raw/${S}_2.fq.gz" \
  "$T/${S}_1.trimmed.fq.gz" "$T/${S}_1.unpaired.fq.gz" "$T/${S}_2.trimmed.fq.gz" "$T/${S}_2.unpaired.fq.gz" \
  ${TRIM_ARGS} 2> "$T/$S.trimmomatic.log"
grep -q "Completed successfully" "$T/$S.trimmomatic.log" || { tail "$T/$S.trimmomatic.log"; exit 1; }
rm -f "$T/${S}"_[12].unpaired.fq.gz
mark_done "$T/$S.done"
