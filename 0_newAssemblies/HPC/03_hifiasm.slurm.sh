#!/bin/bash
# Step 03 - de novo assembly with hifiasm v0.25.0, default parameters (HiFi reads only); primary contigs
# (<sample>.bp.p_ctg.gfa) converted to FASTA.        Output: $WORK/01_hifiasm/<sample>/<sample>.p_ctg.fa
#SBATCH --job-name=hifiasm
#SBATCH --array=0-5
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=6G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/assembly_FINAL/logs/03_hifiasm_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/00_config.sh
gdc_modules "$HIFIASM_MODULE"
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1)
D="$WORK/01_hifiasm/$S"; mkdir -p "$D"
hifiasm --version
hifiasm -o "$D/$S" -t "$SLURM_CPUS_PER_TASK" "$WORK/00_reads/${S}.ccs.merged.fastq.gz" 2> "$D/${S}.hifiasm.log"
awk '/^S/{print ">"$2; print $3}' "$D/${S}.bp.p_ctg.gfa" > "$D/${S}.p_ctg.fa"
echo "$S: $(grep -c '>' "$D/${S}.p_ctg.fa") primary contigs"
bash /cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/03b_flag_mito.sh "$S"
