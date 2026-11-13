#!/usr/bin/env bash
#SBATCH --job-name=chip05_dedup
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=15G
# array over MODES x SAMPLES. Picard MarkDuplicates (duplicates removed, as originally) -> <S>.all.bam;
# <S>.unique.bam = proper pairs with BOTH mates MAPQ >= MAPQ (pair-aware filter, no orphan mates).
# Also a name-sorted copy of the unique BAM (for pete_family.py) and flagstat of both sets.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick "${SLURM_ARRAY_TASK_ID}" SAMPLES; S=${ITEM}
[[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && { echo "$S: WT ancestor -> taken from 2wtParent"; exit 0; }
done_dedup "$MODE" "$S" && { echo "skip $MODE/$S"; exit 0; }
module load ${MOD_PICARD}
IN=$(bam_raw "$MODE" "$S"); need "$IN"
D=${OUT}/${MODE}/3_dedup; mkdir -p "$D/metrics"
ALL=$(bam_dedup "$MODE" all "$S"); UNQ=$(bam_dedup "$MODE" unique "$S")
picard MarkDuplicates I="$IN" O="$ALL" M="$D/metrics/$S.markdup.txt" VALIDATION_STRINGENCY=SILENT REMOVE_DUPLICATES=true
samtools index "$ALL"
samtools collate -O -u "$ALL" "$D/$S.tmpcollate" \
  | samtools view -h -f 2 -F 0x900 - \
  | awk -v q="${MAPQ}" 'BEGIN{OFS="\t"} /^@/{print; next}
        { if ($1==pn) { if (pq>=q && $5>=q) { print pl; print $0 } pn="" } else { pn=$1; pl=$0; pq=$5 } }' \
  | samtools sort -@ "${SLURM_CPUS_PER_TASK}" -m 2G -o "$UNQ" -
samtools index "$UNQ"
samtools sort -n -@ "${SLURM_CPUS_PER_TASK}" -m 2G -o "$D/$S.unique.nsorted.bam" "$UNQ"
for k in all unique; do samtools flagstat "$(bam_dedup "$MODE" $k "$S")" > "$D/metrics/$S.$k.flagstat.txt"; done
samtools stats "$UNQ" | grep -E '^SN|^IS' > "$D/metrics/$S.unique.stats.txt"
mark_done "$D/$S.done"
