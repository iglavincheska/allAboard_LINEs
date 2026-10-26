#!/bin/bash
# Step 09 - Supplementary tables for the Methods (per sample: sequencing and read QC, decontamination, mapping, SNP-calling
# alignments, 5mC, final SNPs, SVs; per strain: reference, final SNP sites, PASS SVs) + median (range) for the text.
# Can be rerun at any time (missing -> NA). Computes samtools coverage of the SNP-calling BAMs first if missing.
# Output: $WORK/summary/pacbio_samples.tsv, pacbio_strains.tsv, methods_numbers.txt
#SBATCH --job-name=vp09_summary
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=01:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/09_summary_%j.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
gdc_modules "$SAMTOOLS_MODULE"
for S in $(rows "$SAMPLES_TSV" | cut -f1); do
    B=$(snp_bam_of "$S"); C="$WORK/02_align/$S.snp.coverage.tsv"
    [[ -s "$B" && ( ! -s "$C" || "$C" -ot "$B" ) ]] && samtools coverage "$B" > "$C" && echo "coverage $S"
done
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/summary_table.py "$WORK" "$SAMPLES_TSV" "$STRAINS_TSV"
