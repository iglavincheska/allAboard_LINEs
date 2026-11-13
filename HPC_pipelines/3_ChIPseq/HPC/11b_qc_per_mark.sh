#!/usr/bin/env bash
#SBATCH --job-name=chip11b_qc_mark
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=3G
# Per-antibody replicate QC (deepTools, unique BAMs) -> ${OUT}/qc/<mode>/per_mark/:
#   <mark>_correlation.pdf/.tsv   Spearman correlation of the ChIP replicates of all lines (no inputs), 5 kb bins
#   <mark>_PCA.pdf/.tsv           PCA of the same matrix
#   <mark>_fingerprint.pdf, _fingerprint_metrics.tsv   ChIP replicates + the inputs of the lines (reference curve)
# Tracks are ordered by line, then replicate; labels "<line> R<n>" (IPO323_ prefix dropped).
# Style as the RNA-seq QC (sample_qc.R): colour = functional Dim2 status (Signac -dim2 #1f6e9c, +dim2 #fe9b00; evolved
# single colony = lighter shade of its ancestor), symbol = ancestor (o) / evolved single colony (^); heatmap RdYlBu_r.
# PCA as in the RNA-seq QC: samples as points (--transpose), log2 counts, 500 most variable bins.
# Submit: sbatch --export=ALL,SCRIPTS=$SCRIPTS -o "$LOG_DIR/%x_%j.out" $SCRIPTS/11b_qc_per_mark.sh
set -euo pipefail
source "${SCRIPTS}/00_config.sh"
use_env "${CHIP_ENV}"
lab() { echo "$(sample_line "$1" | sed 's/^IPO323_//') R$(col "$1" rep)"; }
colour() { case "$1" in IPO323_WT_parent) echo "#1f6e9c";; IPO323_WT_18C_R3_SC2) echo "#79a8c4";;
                        IPO323_dim2_parent) echo "#fe9b00";; IPO323_dim2_18C_R2_SC1) echo "#fec366";; *) echo "#7f7f7f";; esac; }
marker() { [[ "$1" == *_parent ]] && echo "o" || echo "^"; }
for MODE in "${MODES[@]}"; do
  D=${OUT}/qc/${MODE}/per_mark; mkdir -p "$D"
  for M in "${MARKS[@]}"; do
    B=(); LB=(); CO=(); MK=()
    for L in "${LINES[@]}"; do
      while read -r s; do
        [[ -n "$s" ]] || continue
        b=$(bam_dedup "$MODE" unique "$s"); [[ -s "$b" ]] || { echo "WARNING: missing $b - skipped"; continue; }
        B+=("$b"); LB+=("$(lab "$s")"); CO+=("$(colour "$L")"); MK+=("$(marker "$L")")
      done < <(awk -F'\t' -v l="$L" -v m="$M" 'NR==1{for(i=1;i<=NF;i++){if($i=="line")a=i; if($i=="mark")b=i; if($i=="rep")r=i}; next}
                                               $a==l && $b==m{print $r "\t" $1}' "${SAMPLES_TSV}" | sort -n | cut -f2)
    done
    (( ${#B[@]} >= 2 )) || { echo "$MODE $M: fewer than 2 BAMs - skipped"; continue; }
    echo "== $MODE $M: ${#B[@]} replicates: ${LB[*]}"
    multiBamSummary bins -b "${B[@]}" -l "${LB[@]}" --binSize "${QC_BIN}" -p "${SLURM_CPUS_PER_TASK}" \
      -o "$D/${M}_bins.npz" --outRawCounts "$D/${M}_bins_counts.tsv"
    plotCorrelation -in "$D/${M}_bins.npz" -c spearman -p heatmap --skipZeros --plotNumbers --removeOutliers --colorMap RdYlBu_r \
      --plotTitle "${M} (${MODE}): Spearman, ${QC_BIN} bp bins" -o "$D/${M}_correlation.pdf" --outFileCorMatrix "$D/${M}_correlation.tsv"
    plotPCA -in "$D/${M}_bins.npz" --transpose --log2 --ntop 500 --colors "${CO[@]}" --markers "${MK[@]}" \
      --plotTitle "${M} (${MODE}): 500 most variable ${QC_BIN} bp bins" -o "$D/${M}_PCA.pdf" --outFileNameData "$D/${M}_PCA.tsv"
    BI=("${B[@]}"); LI=("${LB[@]}")
    for L in "${LINES[@]}"; do b=$(bam_dedup "$MODE" unique "${L}_input"); [[ -s "$b" ]] && { BI+=("$b"); LI+=("$(echo "$L" | sed 's/^IPO323_//') input"); }; done
    plotFingerprint -b "${BI[@]}" -l "${LI[@]}" --extendReads -p "${SLURM_CPUS_PER_TASK}" --skipZeros \
      --plotTitle "${M} (${MODE})" -plot "$D/${M}_fingerprint.pdf" --outQualityMetrics "$D/${M}_fingerprint_metrics.tsv"
  done
done
echo "done: ${OUT}/qc/<mode>/per_mark/"
