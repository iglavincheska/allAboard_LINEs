#!/usr/bin/env bash
#SBATCH --job-name=chip09_peaksets
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
# (a) per mode, line and mark: consensus = regions called in >= 2 of 3 replicates
# (b) 2wtParent, per contrast and mark: union of the 6 replicate peak files, gap-merged = DiffBind feature set
# (c) replicate-mean bigwigs (RPGC and log2ratio; unique and all) for plotting
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
use_env "${CHIP_ENV}"
chip_of() { awk -F'\t' -v l="$1" -v m="$2" 'NR==1{for(i=1;i<=NF;i++){if($i=="line")a=i; if($i=="mark")b=i}; next} $a==l && $b==m{print $1}' "${SAMPLES_TSV}"; }
for MODE in "${MODES[@]}"; do
  PS=${OUT}/${MODE}/6_peaksets; BW=${OUT}/${MODE}/4_bigwig; mkdir -p "$PS"
  for L in "${LINES[@]}"; do for M in "${MARKS[@]}"; do
    mapfile -t R < <(chip_of "$L" "$M"); (( ${#R[@]} )) || continue
    F=(); for s in "${R[@]}"; do f=$(peak_file "$MODE" "$s"); [[ -e "$f" ]] || { echo "ERROR: missing $f"; exit 1; }
      sort -k1,1 -k2,2n "$f" | cut -f1-3 > "$PS/.tmp_$s.bed"; F+=("$PS/.tmp_$s.bed"); done
    bedtools multiinter -i "${F[@]}" | awk 'BEGIN{OFS="\t"} $4>=2{print $1,$2,$3}' | bedtools merge -i - > "$PS/${M}_${L}.consensus_min2.bed"
    echo "$MODE $M $L: $(wc -l < "$PS/${M}_${L}.consensus_min2.bed") consensus regions (>= 2/${#R[@]} replicates)"
    for k in "${KINDS[@]}"; do
      bigwigAverage -b $(for s in "${R[@]}"; do bw_cov "$MODE" "$k" "$s"; done) --binSize "${BIN}" -p "${SLURM_CPUS_PER_TASK:-4}" -o "$BW/${L}_${M}_mean.$k.1x.bw"
      bigwigAverage -b $(for s in "${R[@]}"; do bw_ratio "$MODE" "$k" "$s"; done) --binSize "${BIN}" -p "${SLURM_CPUS_PER_TASK:-4}" -o "$BW/${L}_${M}_mean.$k.log2ratio.bw"
    done
  done; done
  rm -f "$PS"/.tmp_*.bed
done
PS=${OUT}/2wtParent/6_peaksets
for C in "${CONTRASTS[@]}"; do read -r PAR EVO <<< "$(contrast_lines "$C")"
  for M in "${MARKS[@]}"; do
    [[ "$M" == "H3K4me2" ]] && G=${UNION_GAP_NARROW} || G=${UNION_GAP_BROAD}
    for s in $(chip_of "$PAR" "$M") $(chip_of "$EVO" "$M"); do cut -f1-3 "$(peak_file 2wtParent "$s")"; done \
      | sort -k1,1 -k2,2n | bedtools merge -d "$G" -i - > "$PS/${M}_${C}_union_d${G}.bed"
    echo "union $C $M: $(wc -l < "$PS/${M}_${C}_union_d${G}.bed") regions"
  done
done
mark_done "${OUT}/peaksets.done"
