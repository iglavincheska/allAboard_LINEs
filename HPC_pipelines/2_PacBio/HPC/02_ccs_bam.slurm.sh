#!/bin/bash
# Step 02 - one CCS BAM per sample from ALL its raw archives (sample_archives.tsv; one tar per SMRT cell / delivery):
# each tar is copied from shared work to scratch, its *.ccs.bam are extracted and the copy deleted; all CCS BAMs of the
# sample are concatenated (MM/ML 5mC tags kept). Members: *.ccs.bam / *.hifi_reads.bam at any depth (no subreads/fail/
# unassigned). Checks: read count merged = sum over cells; no duplicated read names; MM tags present.
# Read QC (reads, yield, length N50, read accuracy QV from 'rq', % reads with 5mC tags).
# Output: $WORK/01_ccs/<sample>.ccs.bam, <sample>.ccs.stats.tsv, <sample>.read_qc.tsv
#SBATCH --job-name=vp02_ccs
#SBATCH --array=0-35
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=08:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/02_ccs_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1)
gdc_modules "$SAMTOOLS_MODULE"
mapfile -t ARCH < <(rows "$ARCHIVES_TSV" | awk -F'\t' -v s="$S" '$1 == s {print $2}')
(( ${#ARCH[@]} )) || { echo "ERROR: no archives for $S in $ARCHIVES_TSV (run 00_make_archive_table.sh)"; exit 1; }
X="$WORK/01_ccs/tmp_$S"; rm -rf "$X"; mkdir -p "$X"
B=(); n_in=0; i=0
for a in "${ARCH[@]}"; do
    i=$((i + 1)); d="$X/a$i"; mkdir -p "$d"
    cp "$a" "$d/"                                                   # copy to scratch (raw data read only)
    exp=$(awk -v f="$(basename "$a")" '{n=$NF; sub(/^\*/, "", n); sub(/.*\//, "", n)} n == f {print $1; exit}' "$MD5_FILE" 2>/dev/null || true)
    got=$(md5sum "$d/$(basename "$a")" | cut -d' ' -f1)
    if [[ -n "$exp" ]]; then [[ "$exp" == "$got" ]] || { echo "ERROR: md5 mismatch $a ($got vs $exp)"; exit 1; }; echo "  md5 OK $a"
    else echo "  WARNING: $(basename "$a") not in $MD5_FILE - md5 $got not verified"; fi
    tar -tf "$d/$(basename "$a")" > "$d/listing.txt"
    echo "  $a: all BAM members:"; grep -E '\.bam$' "$d/listing.txt" | sed 's/^/      /' || true
    # HiFi reads only: *.ccs.bam or *.hifi_reads.bam; never subreads / fail / unassigned / AppleDouble
    grep -E '\.(ccs|hifi_reads)\.bam$' "$d/listing.txt" | grep -vE '(^|/)\._|subreads|fail|unassigned' > "$d/members.txt" || true
    [[ -s "$d/members.txt" ]] || { echo "ERROR: no *.ccs.bam / *.hifi_reads.bam in $a"; exit 1; }
    tar -xf "$d/$(basename "$a")" -C "$d" -T "$d/members.txt"
    rm -f "$d/$(basename "$a")"
    while read -r m; do
        n=$(samtools view -c "$d/$m"); n_in=$((n_in + n)); B+=("$d/$m")
        echo "  $a :: $m  $n reads  $(samtools view -H "$d/$m" | grep '^@RG' | grep -o 'SM:[^[:space:]]*' | sort -u | tr '\n' ' ')"
    done < "$d/members.txt"
done
OUT="$WORK/01_ccs/$S.ccs.bam"
if (( ${#B[@]} == 1 )); then mv "${B[0]}" "$OUT"; else samtools cat -o "$OUT" "${B[@]}"; fi
n_out=$(samtools view -c "$OUT")
[[ $n_in -eq $n_out ]] || { echo "ERROR: reads in cells $n_in != merged $n_out"; exit 1; }
# duplicates: the same read (= same cell) included twice, e.g. a combined BAM next to the per-cell BAMs or a
# re-delivered cell in a second archive -> every read name must be unique
n_uniq=$(samtools view "$OUT" | cut -f1 | sort -S 2G -T "$X" -u | wc -l)
[[ $n_uniq -eq $n_out ]] || { echo "ERROR: $((n_out - n_uniq)) duplicated read names - check the members listed above"; exit 1; }
nmm=$( { samtools view "$OUT" || true; } | head -n 2000 | grep -cP '\tM[Mm]:Z:' || true )
[[ "$nmm" -gt 0 ]] || { echo "ERROR: no MM tags in $S - 5mC calling impossible"; exit 1; }
printf 'sample\tarchives\tsmrt_cells\treads\n%s\t%s\t%s\t%s\n' "$S" "${#ARCH[@]}" "${#B[@]}" "$n_out" > "$WORK/01_ccs/$S.ccs.stats.tsv"
rm -rf "$X"
cat "$WORK/01_ccs/$S.ccs.stats.tsv"
samtools view "$OUT" | python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/read_qc.py "$S" "$WORK/01_ccs/$S.read_qc.tsv"
