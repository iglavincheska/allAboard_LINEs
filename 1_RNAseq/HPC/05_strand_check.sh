#!/usr/bin/env bash
# Run on the login node after 04: strandedness per sample from STAR ReadsPerGene
# (col2 unstranded, col3 = read1 sense ("yes"), col4 = read1 antisense ("reverse")).
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
printf "sample\tref\tuniq_mapped_pct\tcounts_yes\tcounts_reverse\tfrac_reverse\n" > "${OUT}/strand_check.tsv"
for s in "${SAMPLES[@]}"; do
  ref=$(sample_ref "$s"); p=${OUT}/2_STAR/${ref}/${s}.
  u=$(grep 'Uniquely mapped reads %' "${p}Log.final.out" | cut -f2)
  awk -F'\t' -v s="$s" -v r="$ref" -v u="$u" '!/^N_/{y+=$3; v+=$4} END{printf "%s\t%s\t%s\t%d\t%d\t%.3f\n", s,r,u,y,v,v/(y+v)}' "${p}ReadsPerGene.out.tab"
done >> "${OUT}/strand_check.tsv"
column -t "${OUT}/strand_check.tsv"
awk -F'\t' 'NR>1 && $6<0.9{print "WARNING: "$1" frac_reverse="$6}' "${OUT}/strand_check.tsv"
