#!/usr/bin/env bash
#SBATCH --job-name=chip04_map
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=5G
# array over MODES x SAMPLES. bowtie2 default (best-alignment) search, concordant pairs only; ALL mapped
# pairs are kept here (MAPQ filtering happens in 05, so 'unique' and 'all' come from the same alignment).
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick "${SLURM_ARRAY_TASK_ID}" SAMPLES; S=${ITEM}
[[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && { echo "$S: WT ancestor -> taken from 2wtParent"; exit 0; }
done_map "$MODE" "$S" && { echo "skip $MODE/$S"; exit 0; }
module load ${MOD_ALIGN}
REF=$(ref_line "$(sample_line "$S")" "$MODE"); B=${OUT}/${MODE}/2_bam; mkdir -p "$B"
R1=${OUT}/1_trim/${S}_1.trimmed.fq.gz; R2=${OUT}/1_trim/${S}_2.trimmed.fq.gz; need "$R1" "$R2" "$(ref_dir "$REF")/chrom.sizes"
echo "$S ($MODE) -> $REF  [bowtie2 ${BT2_ARGS}]"
bowtie2 -x "$(ref_dir "$REF")/genome" -1 "$R1" -2 "$R2" ${BT2_ARGS} -p "${SLURM_CPUS_PER_TASK}" 2> "$B/$S.bowtie2.log" \
  | samtools sort -@ "${SLURM_CPUS_PER_TASK}" -m 1G -o "$(bam_raw "$MODE" "$S")" -
samtools index "$(bam_raw "$MODE" "$S")"
grep -q "overall alignment rate" "$B/$S.bowtie2.log" || { cat "$B/$S.bowtie2.log"; exit 1; }
mark_done "$B/$S.done"
