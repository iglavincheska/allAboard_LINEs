#!/usr/bin/env bash
#SBATCH --job-name=rna_featurecounts
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
# array: 1..N samples. Read-pair counts per TE COPY straight from the BAM (no EM, no fractions), to bound
# how many copies of a family are expressed:
#   <sample>.unique.txt  MINIMUM: uniquely mapped pairs only (NH=1 / MAPQ 255), counted only if the pair
#                        overlaps exactly one copy -> evidence that THIS copy is transcribed
#   <sample>.all.txt     MAXIMUM: every alignment of multimapping pairs (-M) and pairs overlapping several
#                        copies (-O), each counted in full -> every copy that COULD contribute reads
# Both strand-aware (-s 2, dUTP), on the stranded copy-level TE annotation used by TElocal.
# Gene exons are not used here (no gene priority), so the maximum also includes TE copies inside exons.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"; pick_sample "${SLURM_ARRAY_TASK_ID}"
done_fc "$SAMPLE" && { echo "skip $SAMPLE (featureCounts done)"; exit 0; }
module load stack; source "${GDC_STACK}"; module load ${FC_MODULES}
featureCounts -v 2>&1 | head -2
ref=$(sample_ref "$SAMPLE"); d=$(ref_dir "$ref"); gtf=$d/${ref}.TE.stranded.locInd.gtf
bam=${OUT}/2_STAR/${ref}/${SAMPLE}.Aligned.unsorted.bam
o=${OUT}/5_featureCounts/${ref}; mkdir -p "$o"
need "$bam" "$gtf"
common=(-a "$gtf" -t exon -g gene_id -s 2 -p --countReadPairs -B -C -T "${SLURM_CPUS_PER_TASK}")
# -B both mates mapped, -C mates on the same contig (no chimeric pairs)
featureCounts "${common[@]}" -Q 255                  -o "$o/${SAMPLE}.unique.txt" "$bam"
featureCounts "${common[@]}" -M -O                   -o "$o/${SAMPLE}.all.txt"    "$bam"
need "$o/${SAMPLE}.unique.txt" "$o/${SAMPLE}.all.txt"
mark_done "$o/${SAMPLE}.done"
