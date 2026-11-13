#!/bin/bash
# Step 04 - reference-guided scaffolding (input: primary contigs with mitochondrial contigs flagged, step 03b) with RagTag v2.1.0 (scaffold, default parameters, -u: unplaced contigs
# kept in the output) against the published assembly of the strain (samples.tsv column 3; single colonies against the
# strain reference as well).                         Output: $WORK/02_ragtag/<sample>/ragtag.scaffold.{fasta,agp}
#SBATCH --job-name=ragtag
#SBATCH --array=0-5
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=01:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/assembly_FINAL/logs/04_ragtag_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/00_config.sh
gdc_modules "$RAGTAG_MODULE"
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); REF="$REF_DIR/$(sample_field "$SLURM_ARRAY_TASK_ID" 3)"
D="$WORK/02_ragtag/$S"; mkdir -p "$D"
ragtag.py scaffold "$REF" "$WORK/01_hifiasm/$S/${S}.p_ctg.mitoflagged.fa" -o "$D" -t "$SLURM_CPUS_PER_TASK" -u
cp "$REF.fai" "$D/reference.fai" 2>/dev/null || awk '/^>/{print substr($1,2)}' "$REF" > "$D/reference.names"
echo "$S: $(grep -c '>' "$D/ragtag.scaffold.fasta") sequences"
