#!/usr/bin/env bash
#SBATCH --job-name=rna_archive
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
# Builds the archive in scratch (scripts, reference inputs, pipeline_v2 incl. BAMs; no fastq, no STAR index),
# then copies ONLY the finished archive + md5 to shared work and verifies it there.
#   sbatch -o $OUT/logs/%x_%j.out $SCRIPTS/10_archive.sh
set -euo pipefail
PROJECT=/cluster/scratch/iglavinchesk/06_RNAseq
DEST=/cluster/work/gdc/shared/p958/10_postEvol_RNAseq
NAME=06_RNAseq_pipeline_v2_$(date +%Y%m%d)
TMP=/cluster/scratch/iglavinchesk/archive_tmp; mkdir -p "$TMP"   # outside the archived folders
cd "$PROJECT"
tar --exclude='pipeline_v2/0_raw' --exclude='pipeline_v2/1_trimmomatic' \
    --exclude='pipeline_v2/0_ref/*/STAR' \
    --exclude='*.fq.gz' --exclude='*.fastq.gz' --exclude='*.fq' --exclude='*.fastq' \
    -cf - 1_scripts 0_ref_inputs pipeline_v2 | { command -v pigz >/dev/null && pigz -p "${SLURM_CPUS_PER_TASK:-4}" || gzip; } > "$TMP/$NAME.tar.gz"
tar -tzf "$TMP/$NAME.tar.gz" >/dev/null                          # archive readable end to end
( cd "$TMP" && md5sum "$NAME.tar.gz" > "$NAME.tar.gz.md5" )
ls -lh "$TMP/$NAME.tar.gz"
cp "$TMP/$NAME.tar.gz" "$DEST/$NAME.tar.gz.tmp" && mv "$DEST/$NAME.tar.gz.tmp" "$DEST/$NAME.tar.gz"
cp "$TMP/$NAME.tar.gz.md5" "$DEST/"
( cd "$DEST" && md5sum -c "$NAME.tar.gz.md5" ) && rm -f "$TMP/$NAME.tar.gz" "$TMP/$NAME.tar.gz.md5"
echo "archive in $DEST/$NAME.tar.gz"
