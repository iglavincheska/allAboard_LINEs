#!/usr/bin/env bash
#SBATCH --job-name=rna_star
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
# array: 1..N samples
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; load_tools; pick_sample "${SLURM_ARRAY_TASK_ID}"
ref=$(sample_ref "$SAMPLE"); idx=$(ref_dir "$ref")/STAR
o=${OUT}/2_STAR/${ref}; mkdir -p "$o"; p="$o/${SAMPLE}."
need "${OUT}/1_trimmomatic/${SAMPLE}_R1_P.fq.gz" "$idx/SA"
STAR --runThreadN "${SLURM_CPUS_PER_TASK}" --genomeDir "$idx" \
  --readFilesIn "${OUT}/1_trimmomatic/${SAMPLE}_R1_P.fq.gz" "${OUT}/1_trimmomatic/${SAMPLE}_R2_P.fq.gz" \
  --readFilesCommand zcat --outFileNamePrefix "$p" \
  --twopassMode Basic \
  --outFilterType BySJout --outSJfilterReads Unique \
  --alignIntronMin ${INTRON_MIN} --alignIntronMax ${INTRON_MAX} --alignMatesGapMax ${MATES_GAP_MAX} \
  --outFilterMultimapNmax ${MULTIMAP_MAX} --winAnchorMultimapNmax ${MULTIMAP_MAX} \
  --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM NM \
  --outSAMattrRGline ID:${SAMPLE} SM:${SAMPLE} \
  --quantMode GeneCounts
# Unsorted STAR output keeps mates together -> direct TElocal input (no position sort).
mv "${p}Aligned.out.bam" "${p}Aligned.unsorted.bam"
# coordinate-sorted copy for IGV / bigwigs
samtools sort -@ "${SLURM_CPUS_PER_TASK}" -m 2G -o "${p}Aligned.sortedByCoord.bam" "${p}Aligned.unsorted.bam"
samtools index "${p}Aligned.sortedByCoord.bam"
samtools flagstat "${p}Aligned.sortedByCoord.bam" > "${p}flagstat.txt"
