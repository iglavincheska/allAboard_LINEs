#!/usr/bin/env bash
#SBATCH --job-name=chip08_macs2
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
# array over MODES x CHIPS: MACS2 2.2.9.1 per ChIP replicate vs the input of the SAME line, unique BAMs,
# BAMPE; narrow (q) for H3K4me2, broad for H3K9me3 / H3K27me3.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick "${SLURM_ARRAY_TASK_ID}" CHIPS; S=${ITEM}
[[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && { echo "$S: WT ancestor -> taken from 2wtParent"; exit 0; }
done_macs "$MODE" "$S" && { echo "skip $MODE/$S"; exit 0; }
use_env "${CHIP_ENV}"
L=$(sample_line "$S"); M=$(sample_mark "$S"); REF=$(ref_line "$L" "$MODE")
C=$(bam_dedup "$MODE" unique "$S"); I=$(bam_dedup "$MODE" unique "$(input_of "$S")"); need "$C" "$I"
D=$(macs_dir "$MODE" "$S"); mkdir -p "$D"
if [[ "$M" == "H3K4me2" ]]; then PA="-q ${NARROW_Q}"; else PA="--broad --broad-cutoff ${BROAD_CUTOFF}"; fi
macs2 --version
macs2 callpeak -t "$C" -c "$I" -f BAMPE -g "$(egs "$REF")" -n "$S" --outdir "$D" ${PA} 2> "$D/$S.macs2.log"
[[ -e "$(peak_file "$MODE" "$S")" ]] || { echo "ERROR: no peak file"; exit 1; }
mark_done "$D/$S.done"
