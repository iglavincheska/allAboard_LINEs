#!/bin/bash
# Step 06e (validation caller) - ClairS somatic SNV calling per evolved sample: the sample is the "tumor", the parent of
# the same genotype the "normal" (WT lines vs WT ancestor, dim2 lines vs dim2 parent). Built for variants present in a
# fraction of the cells, so it gives the T27 populations a second caller; single colonies serve as the test set
# (agreement with the AF and Clair3 calls). Nuclear chromosomes only (mt decoy excluded); phasing disabled (haploid).
# Parents are skipped. Needs: step 03 for the sample and its parent; 00_install_clairs.sh.
# Run: sbatch 06e_clairs.slurm.sh   (all; parents exit at once)   Output: $WORK/04_SNPs/clairs/<sample>/output.vcf.gz
#SBATCH --job-name=vp06e_clairs
#SBATCH --array=0-35
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --time=12:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06e_clairs_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); G=$(sample_field "$SLURM_ARRAY_TASK_ID" 3)
[[ "$(sample_type "$S")" == parent ]] && { echo "$S: parent - skipped"; exit 0; }
P=$(rows "$SAMPLES_TSV" | awk -F'\t' -v s="$ST" -v g="$G" '$2 == s && $3 == g && $4 == "True" {print $1}')
[[ -n "$P" ]] || { echo "ERROR: no parent for $ST $G"; exit 1; }
REF=$(ref_of "$ST"); T="$WORK/02_align/$S.bam"; N="$WORK/02_align/$P.bam"
for f in "$T" "$T.bai" "$N" "$N.bai" "$CLAIRS_SIF"; do [[ -s "$f" ]] || { echo "ERROR: missing $f"; exit 1; }; done
C=$(container_cmd)
PLAT="$CLAIRS_PLATFORM"
if [[ "$PLAT" == auto ]]; then
    RN=$("$C" exec -B /cluster "$CLAIRS_SIF" samtools view "$T" 2>/dev/null | head -1 | cut -f1 || true)
    case "$RN" in m84*) PLAT=hifi_revio_ssrs;; m64*|m54*) PLAT=hifi_sequel2;;
        *) echo "ERROR: cannot tell the PacBio instrument from read name '$RN'; set CLAIRS_PLATFORM in 00_config.sh"; exit 1;; esac
    echo "read name $RN -> platform $PLAT"
fi
CTGS=$(cut -f1 "$REF.fai" | grep -vx mt | paste -sd, -)
O="$WORK/04_SNPs/clairs/$S"; rm -rf "$O"; mkdir -p "$O"
echo "$S (tumor) vs $P (normal), $ST, platform $PLAT, snv_min_af $CLAIRS_MIN_AF"
"$C" exec -B /cluster "$CLAIRS_SIF" /opt/bin/run_clairs --version 2>&1 | tail -1 || true
"$C" exec -B /cluster "$CLAIRS_SIF" /opt/bin/run_clairs \
  --tumor_bam_fn "$T" --normal_bam_fn "$N" --ref_fn "$REF" --output_dir "$O" --threads "$SLURM_CPUS_PER_TASK" \
  --platform "$PLAT" --include_all_ctgs --ctg_name "$CTGS" --snv_min_af "$CLAIRS_MIN_AF" --disable_phasing \
  --sample_name "$S"
[[ -s "$O/output.vcf.gz" ]] || { echo "ERROR: no ClairS output in $O"; exit 1; }
echo "$S: $(zcat "$O/output.vcf.gz" | grep -v '^#' | awk -F'\t' '$7 == "PASS"' | wc -l) PASS SNVs"
