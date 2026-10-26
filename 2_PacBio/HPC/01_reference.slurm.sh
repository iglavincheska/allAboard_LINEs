#!/bin/bash
# Step 01 - reference per strain: WT-ancestor assembly (copied from shared work) + IPO323 mt genome appended
# as decoy contig 'mt' (mito reads map there, not onto nuclear sequence). Checks that no chromosome is mostly N.
# Indexes for samtools / GATK / pbmm2; exclusion BED = mt + exclude_regions/<strain>.bed.
# Output: $WORK/refs/<strain>.WT_ancestor.mt.fa(.fai/.mmi), <strain>.WT_ancestor.mt.dict, <strain>.exclude.bed
#SBATCH --job-name=vp01_ref
#SBATCH --array=0-3
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=01:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/01_reference_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); ASM=$(strain_field "$SLURM_ARRAY_TASK_ID" 2)
REF=$(ref_of "$ST"); EXCL=$(excl_of "$ST")
gdc_modules "$SAMTOOLS_MODULE" "$GATK_MODULE"
cp "$ASM" "$WORK/refs/$ST.WT_ancestor.fa"
md5sum "$ASM" "$WORK/refs/$ST.WT_ancestor.fa"
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/check_N.py "$WORK/refs/$ST.WT_ancestor.fa" "$MAX_N_FRACTION"
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/make_reference.py "$WORK/refs/$ST.WT_ancestor.fa" "$MITO_REF" "$REF"
rm -f "$REF.fai" "$REF.mmi"
samtools faidx "$REF"
rm -f "${REF%.fa}.dict"; gatk CreateSequenceDictionary -R "$REF" -O "${REF%.fa}.dict"
pb_env; pbmm2 --version 2>&1 | head -1 || true
pbmm2 index "$REF" "$REF.mmi"
{ awk -v OFS='\t' '$1 == "mt" {print "mt", 0, $2, "mt_decoy"}' "$REF.fai"; rows "$EXCL_DIR/$ST.bed" | cut -f1-4; } \
  | sort -k1,1 -k2,2n > "$EXCL"
cut -f1 "$EXCL" | sort -u | while read c; do grep -qP "^$c\t" "$REF.fai" || { echo "ERROR: $c (exclude BED) not in $REF"; exit 1; }; done
echo "$ST: $(grep -c '>' "$REF") sequences; excluded:"; cat "$EXCL"
