#!/bin/bash
# Step 07 - gene-space completeness of the final assemblies (compleasm v0.2.7, BUSCO lineage pezizomycotina_odb10).
# Runs on the assemblies USED downstream (samples.tsv column 4), or on the rebuilt ones with FINAL=rebuilt.
#SBATCH --job-name=compleasm
#SBATCH --array=0-5
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/assembly_FINAL/logs/07_compleasm_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/00_config.sh
gdc_modules "$COMPLEASM_MODULE"
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1)
if [[ "${FINAL:-used}" == rebuilt ]]; then A="$WORK/03_final/${S}.clean.fasta"
else A=$(find "$USED_DIR" -name "$(sample_field "$SLURM_ARRAY_TASK_ID" 4)" | head -1); fi
mkdir -p "$COMPLEASM_DB"
compleasm run -a "$A" -o "$WORK/05_compleasm/$S" -l "$COMPLEASM_LINEAGE" -t "$SLURM_CPUS_PER_TASK" -L "$COMPLEASM_DB"
grep -E "^[SDFIM]:" "$WORK/05_compleasm/$S/summary.txt" | tr '\n' ' ' | sed "s/^/$S  /"; echo
