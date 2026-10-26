#!/usr/bin/env bash
# One-off: write .done markers for outputs made by this pipeline before markers existed (only if they pass a check)
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
n=0; f=0
ok()  { mark_done "$1"; n=$((n+1)); }
bad() { echo "  NOT adopted: $1"; f=$((f+1)); }
for r in "${REFS[@]}"; do
  d=$(ref_dir "$r")
  if [[ -s "$d/STAR/SA" && -s "$d/STAR/genomeParameters.txt" && -s "$d/$r.TE.stranded.locInd.gtf" && -s "$d/$r.genes.exons.gtf" ]]
  then ok "$d/.done"; else bad "references $r"; fi
done
M=${OUT}/0_raw/copy_md5_check.tsv
for s in "${SAMPLES[@]}"; do
  if [[ -s "$M" ]] && [[ $(awk -F'\t' -v s="$s" '$1==s && $NF=="OK"' "$M" | wc -l) -eq 2 ]] \
     && [[ -s "${OUT}/0_raw/${s}_R1.fq.gz" && -s "${OUT}/0_raw/${s}_R2.fq.gz" ]]; then
    awk -F'\t' -v s="$s" '$1==s' "$M" > "${OUT}/0_raw/${s}.md5check"; ok "${OUT}/0_raw/${s}.done"
  else bad "copy $s"; fi
  o=${OUT}/1_trimmomatic
  if grep -q "Completed successfully" "$o/${s}.trimmomatic.log" 2>/dev/null && [[ -s "$o/${s}_R1_P.fq.gz" && -s "$o/${s}_R2_P.fq.gz" ]]
  then ok "$o/${s}.done"; else bad "trim $s"; fi
  p=$(star_prefix "$s")
  if grep -q "Uniquely mapped reads %" "${p}Log.final.out" 2>/dev/null && [[ -s "${p}Aligned.unsorted.bam" && -s "${p}Aligned.sortedByCoord.bam.bai" && -s "${p}flagstat.txt" ]]
  then ok "${p}done"; else bad "STAR $s"; fi
done
echo "adopted $n outputs, $f not adopted (these will be redone)."
