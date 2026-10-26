#!/bin/bash
# Step 03 - pbmm2 (HiFi preset, sorted) of the merged CCS BAM (<sample>.final.bam = decontaminated, step 02b, for DECONTAM_GROUPS) to the WT-ancestor reference of the strain; one read group per
# sample (ID = SM = sample) for GATK; MM/ML tags kept for 5mC. Mapping QC: flagstat, samtools coverage per
# sequence (depth, breadth; reads on the mt decoy).   Output: $WORK/02_align/<sample>.bam(.bai), .flagstat.txt, .coverage.tsv
#SBATCH --job-name=vp03_align
#SBATCH --array=0-35
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/03_align_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); REF=$(ref_of "$ST")
gdc_modules "$SAMTOOLS_MODULE"; pb_env
pbmm2 --version 2>&1 | head -1 || true
echo "input: $(ccs_for "$SLURM_ARRAY_TASK_ID")"
export TMPDIR="$WORK/02_align/tmp_$S"; rm -rf "$TMPDIR"; mkdir -p "$TMPDIR"
pbmm2 align --preset HIFI --sort -j "$SLURM_CPUS_PER_TASK" "$REF.mmi" "$(ccs_for "$SLURM_ARRAY_TASK_ID")" "$TMPDIR/aln.bam"
samtools addreplacerg -m overwrite_all -@ 4 -r "@RG\tID:$S\tSM:$S\tPL:PACBIO" \
  -o "$WORK/02_align/$S.bam" "$TMPDIR/aln.bam"
samtools index "$WORK/02_align/$S.bam"
[[ $(samtools view -H "$WORK/02_align/$S.bam" | grep -c '^@RG') -eq 1 ]] || { echo "ERROR: read groups"; exit 1; }
samtools flagstat "$WORK/02_align/$S.bam" > "$WORK/02_align/$S.flagstat.txt"
samtools coverage "$WORK/02_align/$S.bam" > "$WORK/02_align/$S.coverage.tsv"
rm -rf "$TMPDIR"
echo "$S -> $ST"; head -7 "$WORK/02_align/$S.flagstat.txt"
