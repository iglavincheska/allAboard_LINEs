#!/bin/bash
# PART3 step 0b (Euler) — moved from FINAL/euler/CHIP_read_mappability.slurm; unchanged otherwise.
#SBATCH --job-name=chip_mappability
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --output=/cluster/scratch/iglavinchesk/chip_mappability/chip_mappability_%j.out
#SBATCH --error=/cluster/scratch/iglavinchesk/chip_mappability/chip_mappability_%j.err
#
# Read-based mappability of every TE copy and gene (Supp Fig 10a / 11a): for each ChIP-seq library (all marks and the
# input) the read pairs overlapping a feature in the deduplicated BAM with ALL alignments and in the deduplicated
# UNIQUE BAM (MAPQ >= 30, the reads behind the bigwigs). % unique = unique / all, per feature and sample.
# Counted = read 1 of each properly paired fragment (samtools -f 64 equivalent: bedtools multicov -split off,
# one count per read; read 1 only keeps one count per pair).
#
# Features: local/out/CHIP/features_<REF>.bed from MAP_01_kmer_mappability.py (PART2) (copy it to FEATURES below).
# BAMs:     $BAMDIR/<sample>.all.bam and <sample>.unique.bam (deduplicated, from the ChIP-seq pipeline).
# Output:   $MAPDIR/read_mappability_<MODE>_<REF>.tsv  long format: sample, feature, pairs_all, pairs_unique
#           -> copy to FINAL/local/out/CHIP/ (read by CHIP_02, CHIP_03, CHIP_09)
# Needs:    samtools, bedtools (Euler modules, MODULES).
# Run:      sbatch CHIP_read_mappability.slurm                       (Supp Fig 10a: parents on the WT parent assembly)
#           sbatch CHIP_read_mappability.slurm 2own IPO323_WT_18C_R3_SC2 IPO323_WT_18C_R3_SC2
#                                                                     (Supp Fig 11a: SC2 on its own assembly)
#           sbatch CHIP_read_mappability.slurm 2wtParent IPO323_WT_parent IPO323_dim2_18C_R2_SC1 _dim2SC1
#                                                                     (Supp Fig 10a: +dim2 SC1 on the WT parent assembly)
#           arguments: MODE REF "LINES" [TAG] (defaults below)
set -euo pipefail

# ---- parameters ------------------------------------------------------------------------------------------------
MODULES="stack/.2024-06-silent gcc/12.2.0 samtools/1.17 bedtools2/2.31.0"   # check: module spider bedtools2
MODE=${1:-2wtParent}             # mapping mode (2wtParent = all lines on the IPO323 WT parent assembly; 2own)
REF=${2:-IPO323_WT_parent}       # reference (features_<REF>.bed from MAP_01)
LINES=${3:-"IPO323_WT_parent IPO323_dim2_parent"}
TAG=${4:-}                       # optional output suffix (keeps an earlier result of the same MODE / REF)
MARKS="H3K4me2 H3K9me3 H3K27me3 input"
REPS="1 2 3"
BAMDIR=/cluster/scratch/iglavinchesk/9_ChIPseq_pipeline_v2/pipeline_v2/${MODE}/3_dedup
MAPDIR=/cluster/scratch/iglavinchesk/chip_mappability
FEATURES=$MAPDIR/features_${REF}.bed

# ---- run -------------------------------------------------------------------------------------------------------
module purge
module load $MODULES
command -v samtools >/dev/null || { echo "missing samtools (check MODULES)"; exit 1; }
command -v bedtools >/dev/null || { echo "missing bedtools (check MODULES)"; exit 1; }
[[ -s "$FEATURES" ]] || { echo "missing $FEATURES"; exit 1; }
mkdir -p "$MAPDIR/tmp"
RESULT="$MAPDIR/read_mappability_${MODE}_${REF}${TAG}.tsv"
printf "sample\tfeature\tpairs_all\tpairs_unique\n" > "$RESULT"
sort -k1,1 -k2,2n "$FEATURES" > "$MAPDIR/tmp/features.sorted.bed"

for L in $LINES; do
  for M in $MARKS; do
    if [[ "$M" == "input" ]]; then SS="${L}_input"; else SS=""; for R in $REPS; do SS="$SS ${L}_${M}_R${R}"; done; fi
    for S in $SS; do
      ba="$BAMDIR/${S}.all.bam"; bu="$BAMDIR/${S}.unique.bam"
      if [[ ! -s "$ba" || ! -s "$bu" ]]; then echo "WARNING: missing BAM for $S ($ba / $bu) - skipped"; continue; fi
      for k in all unique; do
        b=$([[ $k == all ]] && echo "$ba" || echo "$bu")
        samtools view -b -f 64 -o "$MAPDIR/tmp/$S.$k.r1.bam" "$b"
        samtools index "$MAPDIR/tmp/$S.$k.r1.bam"
      done
      bedtools multicov -bams "$MAPDIR/tmp/$S.all.r1.bam" "$MAPDIR/tmp/$S.unique.r1.bam" \
          -bed "$MAPDIR/tmp/features.sorted.bed" \
        | awk -v s="$S" 'BEGIN{OFS="\t"} {print s, $4, $(NF-1), $NF}' >> "$RESULT"
      rm -f "$MAPDIR/tmp/$S".*.r1.bam*
      echo "done $S"
    done
  done
done
echo "Wrote $RESULT ($(($(wc -l < "$RESULT") - 1)) rows)"
