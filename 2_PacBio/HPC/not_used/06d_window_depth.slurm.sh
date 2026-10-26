#!/bin/bash
# Step 06d (for the downstream SNP analysis, not in run_all.sh) - mean read depth in 10-kb windows for every sample of a
# strain (samtools bedcov, MAPQ >= $AF_MIN_MAPQ, deletions not counted). Used to mask copy-number changes, where allele
# frequencies of a haploid are not interpretable.
# Run: sbatch --array=0-3 06d_window_depth.slurm.sh      Output: $WORK/04_SNPs/depth/<strain>.depth10kb.tsv
# (columns: chrom start end <sample1> <sample2> ...; mean depth per window)
#SBATCH --job-name=vp06d_depth
#SBATCH --array=0-3
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06d_window_depth_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); REF=$(ref_of "$ST"); D="$WORK/04_SNPs/depth"; mkdir -p "$D"
gdc_modules "$SAMTOOLS_MODULE"
S=(); B=(); for s in $(strain_samples "$ST"); do
    [[ -s "$WORK/02_align/$s.bam" ]] || { echo "ERROR: missing BAM $s"; exit 1; }; S+=("$s"); B+=("$WORK/02_align/$s.bam"); done
awk -v OFS='\t' -v w=10000 '$1 != "mt" {for (s = 0; s < $2; s += w) {e = s + w; if (e > $2) e = $2; print $1, s, e}}' \
    "$REF.fai" > "$D/$ST.win10kb.bed"
{ printf "chrom\tstart\tend"; printf "\t%s" "${S[@]}"; printf "\n"
  samtools bedcov -Q "$AF_MIN_MAPQ" -j "$D/$ST.win10kb.bed" "${B[@]}" \
    | awk -v OFS='\t' '{L = $3 - $2; o = $1 OFS $2 OFS $3; for (i = 4; i <= NF; i++) o = o OFS sprintf("%.2f", $i / L); print o}'
} > "$D/$ST.depth10kb.tsv"
echo "$ST: $(( $(wc -l < "$D/$ST.depth10kb.tsv") - 1 )) windows, ${#S[@]} samples"
