#!/bin/bash
# Step 02 - pool the HiFi (CCS) reads of all SMRT cells of a sample into one FASTQ.
# FASTQ members are streamed out of the tar archives (no extraction into shared work) and concatenated;
# read counts of the pooled file are checked against the archives; seqkit statistics per sample.
# Input : sample_archives.tsv (sample -> archive paths)      Output: $WORK/00_reads/<sample>.ccs.merged.fastq.gz
#SBATCH --job-name=merge_reads
#SBATCH --array=0-5
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/assembly_FINAL/logs/02_merge_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/00_config.sh
gdc_modules seqkit
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1)
OUT="$WORK/00_reads/${S}.ccs.merged.fastq.gz"; TMP="${OUT}.tmp"
mapfile -t ARCH < <(awk -F'\t' -v s="$S" '!/^#/ && $1==s {print $2}' "$ARCHIVES_TSV")
(( ${#ARCH[@]} )) || { echo "ERROR: no archives for $S in $ARCHIVES_TSV"; exit 1; }
rm -f "$TMP"; n_src=0
for a in "${ARCH[@]}"; do
    while IFS= read -r m; do
        if [[ "$m" == *.gz ]]; then tar -xOf "$a" "$m" >> "$TMP"; else tar -xOf "$a" "$m" | gzip -c >> "$TMP"; fi
        n=$(tar -xOf "$a" "$m" | { [[ "$m" == *.gz ]] && gzip -cd || cat; } | awk 'END{print NR/4}')
        n_src=$((n_src + n)); echo "  $a :: $m  $n reads"
    done < <(tar -tf "$a" | awk '/\.(fastq|fq)(\.gz)?$/ && $0 !~ /(^|\/)\._/')
done
n_out=$(gzip -cd "$TMP" | awk 'END{print NR/4}')
[[ "$n_out" -eq "$n_src" ]] || { echo "ERROR: $S pooled $n_out reads != $n_src in archives"; exit 1; }
mv "$TMP" "$OUT"
seqkit stats -a -T "$OUT" > "$WORK/00_reads/${S}.seqkit_stats.tsv"
echo "$S: ${#ARCH[@]} archive(s), $n_out reads -> $OUT"
