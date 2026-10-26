#!/bin/bash
# Step 02b - decontamination of the samples in $DECONTAM_GROUPS minus $DECONTAM_SKIP (IR0126B -dim2 parent + T27 populations; IPO323 reads), stringent version of
# remove_crossconta_26B.sh: every read is aligned (pbmm2) to its own WT ancestor (target) and to the IPO323 WT ancestor
# (contaminant); penalty = NM + clipped bases of the primary alignment; a read is KEPT only if target MAPQ >= 20 and
# the IPO323 penalty is >= $DECONTAM_MARGIN (10) higher (or no contaminant alignment). Contaminant, ambiguous
# (|difference| < margin), low-MAPQ and target-unaligned reads are removed. The CCS BAM is subset by read name, so
# MM/ML 5mC tags are kept. Samples of other strains: <sample>.final.bam = link to the merged CCS BAM.
# Output: $WORK/01_ccs/<sample>.final.bam (input of step 03), <sample>.decontam.tsv, .decontam_hist.tsv, .decontam_reads.tsv.gz
#SBATCH --job-name=vp02b_decontam
#SBATCH --array=25,28,29             # overridden by run_all.sh (decontam_indices)
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=3G
#SBATCH --time=08:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/02b_decontam_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); GT=$(sample_field "$SLURM_ARRAY_TASK_ID" 3)
IN="$WORK/01_ccs/$S.ccs.bam"; OUT="$WORK/01_ccs/$S.final.bam"
is_decontam "$ST" "$GT" "$S" || { echo "ERROR: $S ($ST $GT) is not to be decontaminated (DECONTAM_GROUPS='$DECONTAM_GROUPS', DECONTAM_SKIP='$DECONTAM_SKIP')"; exit 1; }
gdc_modules "$SAMTOOLS_MODULE"; pb_env
pbmm2 --version 2>&1 | head -1 || true
X="$WORK/01_ccs/decontam_$S"; rm -rf "$X"; mkdir -p "$X"; export TMPDIR="$X"
for r in target contam; do
    [[ $r == target ]] && REF=$(ref_of "$ST") || REF=$(ref_of "$DECONTAM_CONTAM")
    echo "[$(date)] $r: $REF"
    pbmm2 align --preset HIFI -j "$SLURM_CPUS_PER_TASK" "$REF.mmi" "$IN" "$X/$r.bam"
    samtools view -F 2308 "$X/$r.bam" | cut -f1-6,12- > "$X/$r.sam.txt"   # no SEQ/QUAL
    rm -f "$X/$r.bam"
done
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/decontam_assign.py "$X/target.sam.txt" "$X/contam.sam.txt" "$X/keep.txt" \
  "$WORK/01_ccs/$S.decontam_reads.tsv.gz" "$WORK/01_ccs/$S.decontam.tsv" "$S" \
  --min-mapq "$DECONTAM_MIN_MAPQ" --margin "$DECONTAM_MARGIN" --hist "$WORK/01_ccs/$S.decontam_hist.tsv"
rm -f "$OUT"
samtools view -b -N "$X/keep.txt" -o "$OUT" "$IN"
n_keep=$(wc -l < "$X/keep.txt"); n_out=$(samtools view -c "$OUT")
[[ $n_keep -eq $n_out ]] || { echo "ERROR: keep list $n_keep != reads written $n_out"; exit 1; }
rm -rf "$X"
echo "$S: $n_out of $(samtools view -c "$IN") reads kept -> $OUT"
