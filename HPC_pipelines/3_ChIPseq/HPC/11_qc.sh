#!/usr/bin/env bash
#SBATCH --job-name=chip11_qc
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
# QC -> ${OUT}/qc/ (small files; copy to the Mac):
#   read_table.tsv        per sample and mode: trimming, bowtie2 alignment, duplicates, all/unique pairs,
#                         insert size; for ChIP samples: peaks and FRiP (unique reads in the replicate's own peaks)
#   read_table_ranges.tsv min / max / mean per column (for the Methods text)
#   peak_overlap.tsv      pairwise Jaccard of replicate peak sets (same mode, line, mark)
#   <mode>/<mark>_*       deepTools on unique BAMs: Spearman correlation heatmap + matrix, PCA, fingerprint
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
use_env "${CHIP_ENV}"
Q=${OUT}/qc #; mkdir -p "$Q"; T=$Q/read_table.tsv
#printf "sample\tmode\tline\tmark\trep\ttrim_input_pairs\ttrim_surviving_pairs\ttrim_surviving_pct\tbt2_concordant_1x\tbt2_concordant_multi\tbt2_overall_pct\tmapped_pairs\tduplicate_pct\tpairs_after_dedup_all\tpairs_unique_mapq%s\tunique_pct_of_trimmed\tmean_insert_size\tpeaks\tFRiP\n" "${MAPQ}" > "$T"
#for MODE in "${MODES[@]}"; do for S in "${SAMPLES[@]}"; do
#  m=$(src_mode "$MODE" "$S"); L=$(sample_line "$S"); M=$(sample_mark "$S"); R=$(col "$S" rep)
#  tl=${OUT}/1_trim/$S.trimmomatic.log; bl=${OUT}/$m/2_bam/$S.bowtie2.log; md=${OUT}/$m/3_dedup/metrics
#  tin=$(grep -oP 'Input Read Pairs: \K\d+' "$tl" 2>/dev/null || echo NA)
#  tsn=$(grep -oP 'Both Surviving: \K\d+' "$tl" 2>/dev/null || echo NA)
#  tsp=$(grep -oP 'Both Surviving: \d+ \(\K[0-9.]+' "$tl" 2>/dev/null || echo NA)
#  c1=$(grep -oP '^\s*\K\d+(?= \([0-9.]+%\) aligned concordantly exactly 1 time)' "$bl" 2>/dev/null || echo NA)
#  cm=$(grep -oP '^\s*\K\d+(?= \([0-9.]+%\) aligned concordantly >1 times)' "$bl" 2>/dev/null || echo NA)
#  ov=$(grep -oP '^[0-9.]+(?=% overall alignment rate)' "$bl" 2>/dev/null || echo NA)
#  mp=$(samtools view -c -f 64 "$(bam_raw "$m" "$S")" 2>/dev/null || echo NA)
#  dp=$(awk -F'\t' '/^LIBRARY/{getline; print $9*100; exit}' "$md/$S.markdup.txt" 2>/dev/null || echo NA)
#  pa=$(samtools view -c -f 64 "$(bam_dedup "$MODE" all "$S")" 2>/dev/null || echo NA)
#  pu=$(samtools view -c -f 64 "$(bam_dedup "$MODE" unique "$S")" 2>/dev/null || echo NA)
#  up=$(awk -v a="$pu" -v b="$tsn" 'BEGIN{if (b+0>0 && a!="NA") printf "%.2f", 100*a/b; else print "NA"}')
#  is=$(grep -P '^SN\tinsert size average:' "$md/$S.unique.stats.txt" 2>/dev/null | cut -f3 || echo NA)
#  pk=NA; fr=NA
#  if [[ "$M" != "input" ]]; then pf=$(peak_file "$MODE" "$S")
#    if [[ -e "$pf" ]]; then pk=$(wc -l < "$pf")
#      if (( pk > 0 )); then inp=$(cut -f1-3 "$pf" | sort -k1,1 -k2,2n | bedtools merge -i - | samtools view -c -f 64 -L /dev/stdin "$(bam_dedup "$MODE" unique "$S")")
#        fr=$(awk -v a="$inp" -v b="$pu" 'BEGIN{if (b>0) printf "%.4f", a/b; else print "NA"}'); else fr=0; fi; fi; fi
#  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$S" "$MODE" "$L" "$M" "$R" "$tin" "$tsn" "$tsp" \
#    "${c1:-NA}" "${cm:-NA}" "${ov:-NA}" "$mp" "${dp:-NA}" "$pa" "$pu" "$up" "${is:-NA}" "$pk" "$fr" >> "$T"
#done; done
#awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[i]=$i; next} $2=="2wtParent"{for(i=6;i<=NF;i++) if($i!="NA"){v=$i+0; if(!(i in mn)||v<mn[i])mn[i]=v; if(!(i in mx)||v>mx[i])mx[i]=v; s[i]+=v; n[i]++}}
#  END{print "metric (2wtParent)\tmin\tmax\tmean"; for(i=6;i<=NF;i++) if(n[i]) printf "%s\t%g\t%g\t%.4g\n", h[i], mn[i], mx[i], s[i]/n[i]}' "$T" > "$Q/read_table_ranges.tsv"
#column -t "$Q/read_table_ranges.tsv"
# replicate peak overlap (Jaccard)
#printf "mode\tline\tmark\trep_a\trep_b\tjaccard\n" > "$Q/peak_overlap.tsv"
#for MODE in "${MODES[@]}"; do for L in "${LINES[@]}"; do for M in "${MARKS[@]}"; do
#  mapfile -t R < <(awk -F'\t' -v l="$L" -v m="$M" 'NR==1{for(i=1;i<=NF;i++){if($i=="line")a=i; if($i=="mark")b=i}; next} $a==l && $b==m{print $1}' "${SAMPLES_TSV}")
#  for ((x=0; x<${#R[@]}; x++)); do for ((y=x+1; y<${#R[@]}; y++)); do
#    j=$(bedtools jaccard -a <(cut -f1-3 "$(peak_file "$MODE" "${R[$x]}")" | sort -k1,1 -k2,2n | bedtools merge -i -) \
#                         -b <(cut -f1-3 "$(peak_file "$MODE" "${R[$y]}")" | sort -k1,1 -k2,2n | bedtools merge -i -) | awk 'NR==2{print $3}')
#    printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$MODE" "$L" "$M" "$(col "${R[$x]}" rep)" "$(col "${R[$y]}" rep)" "${j:-NA}" >> "$Q/peak_overlap.tsv"
#  done; done
#done; done; done
# deepTools replicate QC per mode and mark (unique BAMs; ChIP replicates of all lines + their inputs)
for MODE in "${MODES[@]}"; do D=$Q/$MODE; mkdir -p "$D"
  INP=(); for L in "${LINES[@]}"; do INP+=("${L}_input"); done
  for M in "${MARKS[@]}"; do
    mapfile -t R < <(awk -F'\t' -v m="$M" 'NR==1{for(i=1;i<=NF;i++) if($i=="mark")b=i; next} $b==m{print $1}' "${SAMPLES_TSV}")
    B=(); LB=(); for s in "${R[@]}" "${INP[@]}"; do B+=("$(bam_dedup "$MODE" unique "$s")"); LB+=("$s"); done
    multiBamSummary bins -b "${B[@]}" -l "${LB[@]}" --binSize "${QC_BIN}" -p "${SLURM_CPUS_PER_TASK}" -o "$D/${M}_bins.npz" --outRawCounts "$D/${M}_bins_counts.tsv"
    plotCorrelation -in "$D/${M}_bins.npz" -c spearman -p heatmap --skipZeros --plotNumbers --removeOutliers \
      --plotTitle "${MODE} ${M}: Spearman, ${QC_BIN} bp bins" -o "$D/${M}_correlation.pdf" --outFileCorMatrix "$D/${M}_correlation.tsv"
    plotPCA -in "$D/${M}_bins.npz" --plotTitle "${MODE} ${M}" -o "$D/${M}_PCA.pdf" --outFileNameData "$D/${M}_PCA.tsv"
    plotFingerprint -b "${B[@]}" -l "${LB[@]}" --extendReads -p "${SLURM_CPUS_PER_TASK}" --skipZeros \
      --plotTitle "${MODE} ${M}" -plot "$D/${M}_fingerprint.pdf" --outQualityMetrics "$D/${M}_fingerprint_metrics.tsv"
  done
done
mark_done "$Q/.done"
