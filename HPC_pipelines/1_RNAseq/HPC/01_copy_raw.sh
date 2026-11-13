#!/usr/bin/env bash
#SBATCH --job-name=rna_copy_raw
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --output=%x_%j.out
# Copies the BMK fastqs from shared work (read only) into scratch under the sample names of
# samples.tsv:  ${OUT}/0_raw/<sample>_R1.fq.gz / _R2.fq.gz   (real copies, no symlinks)
# and verifies every copy against BMK's data_md5.txt.
# Submit:  sbatch --export=ALL,SCRIPTS=$SCRIPTS $SCRIPTS/01_copy_raw.sh
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
need "${SAMPLES_TSV}" "${BMK_DIR}/data_md5.txt"
dup=$(awk -F'\t' 'NR>1{print $1}' "${SAMPLES_TSV}" | sort | uniq -d); [[ -z "$dup" ]] || { echo "ERROR: duplicate names: $dup"; exit 1; }
R=${OUT}/0_raw; mkdir -p "$R"
printf "sample\tread\tbmk_file\tcopy\tmd5\tstatus\n" > "$R/copy_md5_check.tsv"
bad=0
for s in "${SAMPLES[@]}"; do
  id=$(sfield "$s" 2)
  for r in 1 2; do
    src=$(ls "${BMK_DIR}"/*"${id}"_good_${r}.fq.gz 2>/dev/null | head -1)
    [[ -s "$src" ]] || { echo "ERROR: no fastq for $s ($id) read $r"; exit 1; }
    dst=$R/${s}_R${r}.fq.gz
    expected=$(awk -v f="$(basename "$src")" '{n=$NF; sub(/.*\//,"",n)} n==f{print $1; exit}' "${BMK_DIR}/data_md5.txt")
    if [[ ! -s "$dst" ]]; then cp "$src" "$dst.tmp" && mv "$dst.tmp" "$dst"; fi   # resumable
    got=$(md5sum "$dst" | cut -d' ' -f1)
    st=OK; [[ -n "$expected" && "$got" == "$expected" ]] || { st="MISMATCH(expected ${expected:-none})"; bad=$((bad+1)); }
    printf "%s\tR%s\t%s\t%s\t%s\t%s\n" "$s" "$r" "$(basename "$src")" "$(basename "$dst")" "$got" "$st" >> "$R/copy_md5_check.tsv"
    echo "$s R$r  $st"
  done
done
echo "copied to $R; $bad md5 problems (see $R/copy_md5_check.tsv)"
(( bad == 0 )) || exit 1
