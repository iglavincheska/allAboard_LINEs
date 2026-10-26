#!/usr/bin/env bash
#SBATCH --job-name=chip01_copy
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
# array 1..N samples: copy one sample's BMK fastqs (work, read-only) to scratch under its sample name, md5-checked.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick1 "${SLURM_ARRAY_TASK_ID}" SAMPLES; S=${ITEM}
done_copy "$S" && { echo "skip $S"; exit 0; }
need "${BMK_DIR}/data_md5.txt"
R=${OUT}/0_raw; mkdir -p "$R"; id=$(col "$S" bmk_id); chk=$R/$S.md5check; : > "$chk"
for r in 1 2; do
  src=$(ls "${BMK_DIR}"/*"${id}"_good_${r}.fq.gz 2>/dev/null | head -1)
  [[ -s "$src" ]] || { echo "ERROR: no fastq for $S ($id) read $r"; exit 1; }
  exp=$(awk -v f="$(basename "$src")" '{n=$NF; sub(/.*\//,"",n)} n==f{print $1; exit}' "${BMK_DIR}/data_md5.txt")
  [[ -n "$exp" ]] || { echo "ERROR: $(basename "$src") not in data_md5.txt"; exit 1; }
  cp "$src" "$R/${S}_${r}.fq.gz.tmp"; got=$(md5sum "$R/${S}_${r}.fq.gz.tmp" | cut -d' ' -f1)
  [[ "$got" == "$exp" ]] || { echo "ERROR: md5 mismatch $S R$r"; rm -f "$R/${S}_${r}.fq.gz.tmp"; exit 1; }
  mv "$R/${S}_${r}.fq.gz.tmp" "$R/${S}_${r}.fq.gz"
  printf "%s\tR%s\t%s\t%s\tOK\n" "$S" "$r" "$(basename "$src")" "$got" >> "$chk"
done
mark_done "$R/$S.done"
