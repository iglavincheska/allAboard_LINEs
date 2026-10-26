#!/usr/bin/env bash
#SBATCH --job-name=rna_qc_report
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
# Runs after TElocal. Writes
#   qc/strand_check.tsv      fraction of reads antisense to genes per sample (expect > 0.9, dUTP)
#   qc/qc_summary.tsv        one row per sample: read pairs (BMK), surviving trimming, STAR unique/multi/unmapped,
#                            reads assigned to genes vs TEs (TElocal), strandedness
#   qc/multiqc/multiqc_report.html   FastQC (raw + trimmed), Trimmomatic, STAR, samtools flagstat
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
q=${OUT}/qc; mkdir -p "$q"
H="sample\tclient_id\tref\tbmk_read_pairs\tbmk_Q30_pct\ttrim_input_pairs\ttrim_surviving_pairs\ttrim_surviving_pct"
H+="\tSTAR_input_pairs\tSTAR_unique_pairs\tSTAR_unique_pct\tSTAR_multi_pairs\tSTAR_multi_pct\tSTAR_too_many_loci_pct\tSTAR_mapped_total_pct\tSTAR_unmapped_short_pct\tSTAR_mismatch_rate_pct"
H+="\tfrac_reverse\tTElocal_gene_counts\tTElocal_TE_counts\tTE_fraction"
#printf "%b\n" "$H" > "$q/qc_summary.tsv"
#BMK=${SCRIPTS}/bmk_report.tsv
#for s in "${SAMPLES[@]}"; do
#  ref=$(sample_ref "$s"); cid=$(sfield "$s" 4); p=${OUT}/2_STAR/${ref}/${s}.; L=${p}Log.final.out
#  tl=${OUT}/1_trimmomatic/${s}.trimmomatic.log; ct=${OUT}/3_TElocal/${ref}/${s}.cntTable
#  bmk_r=$(awk -F'\t' -v c="$cid" '$1==c{print $3}' "$BMK" 2>/dev/null || true); bmk_q=$(awk -F'\t' -v c="$cid" '$1==c{print $6}' "$BMK" 2>/dev/null || true)
#  tin=$(grep -oP 'Input Read Pairs: \K\d+' "$tl" 2>/dev/null || echo NA)
#  tsn=$(grep -oP 'Both Surviving: \K\d+' "$tl" 2>/dev/null || echo NA)
#  tsp=$(grep -oP 'Both Surviving: \d+ \(\K[0-9.]+' "$tl" 2>/dev/null || echo NA)
#  g() { local v; v=$(grep -F "$1" "$L" 2>/dev/null | head -1 | cut -f2 | tr -d '%'); echo "${v:-NA}"; }
#  uq=$(g 'Uniquely mapped reads %'); mu=$(g '% of reads mapped to multiple loci'); tm=$(g '% of reads mapped to too many loci')
#  tot=$(awk -v a="$uq" -v b="$mu" -v c="$tm" 'BEGIN{if (a!="NA") printf "%.2f", a+b+c; else print "NA"}')
#  fr=$(awk -F'\t' '!/^N_/{y+=$3; v+=$4} END{if (y+v>0) printf "%.3f", v/(y+v); else print "NA"}' "${p}ReadsPerGene.out.tab" 2>/dev/null || echo NA)
  # TElocal ids: TE copies are copy:copy:family:class (colons), genes are plain gene ids
#  read gc tc < <(awk -F'\t' 'NR>1{if ($1 ~ /:.*:.*:/) t+=$2; else g+=$2} END{print g+0, t+0}' "$ct" 2>/dev/null || echo "NA NA")
#  tf=$(awk -v g="$gc" -v t="$tc" 'BEGIN{if (g+t>0) printf "%.4f", t/(g+t); else print "NA"}')
#  printf "%s\t" "$s" "${cid:-NA}" "$ref" "${bmk_r:-NA}" "${bmk_q:-NA}" "$tin" "$tsn" "$tsp" \
#    "$(g 'Number of input reads')" "$(g 'Uniquely mapped reads number')" "$uq" "$(g 'Number of reads mapped to multiple loci')" "$mu" "$tm" "$tot" \
#    "$(g '% of reads unmapped: too short')" "$(g 'Mismatch rate per base')" "$fr" "$gc" "$tc" >> "$q/qc_summary.tsv"
#  printf "%s\n" "$tf" >> "$q/qc_summary.tsv"
#done
# per-group and overall ranges (for the Methods text)
#awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[i]=$i; next}
#  {for(i=4;i<=NF;i++) if($i!="NA"){v=$i+0; if(!(i in mn)||v<mn[i])mn[i]=v; if(!(i in mx)||v>mx[i])mx[i]=v; s[i]+=v; n[i]++}}
#  END{print "metric\tmin\tmax\tmean"; for(i=4;i<=NF;i++) if(n[i]) printf "%s\t%g\t%g\t%.4g\n", h[i], mn[i], mx[i], s[i]/n[i]}' \
#  "$q/qc_summary.tsv" > "$q/qc_ranges.tsv"
#column -t "$q/qc_ranges.tsv"
#cut -f1,18 "$q/qc_summary.tsv" > "$q/strand_check.tsv"
#column -t "$q/qc_summary.tsv"
# flags
#awk -F'\t' 'NR>1 && $18!="NA" && $18<0.9 {print "WARNING strandedness: "$1" frac_reverse="$18}
#            NR>1 && $11!="NA" && $11<70   {print "WARNING mapping: "$1" unique="$11"%"}
#            NR>1 && $8!="NA" && $8<85     {print "WARNING trimming: "$1" only "$8"% pairs survive"}' "$q/qc_summary.tsv"
module load stack; source "${GDC_STACK}"; module load ${QC_MODULES}
multiqc -f -o "$q/multiqc" -n multiqc_report.html \
  "$q/fastqc_raw" "$q/fastqc_trimmed" "${OUT}/1_trimmomatic" "${OUT}/2_STAR"
echo "report: $q/multiqc/multiqc_report.html"
