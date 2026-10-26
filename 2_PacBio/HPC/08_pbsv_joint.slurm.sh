#!/bin/bash
# Step 08 - pbsv call jointly for all samples of a strain (same loci genotyped in every sample) ->
# PASS, no BND, >= $SV_MIN_SIZE bp, mt decoy / mito chimeras removed -> novel SVs per evolved sample
# (ALT genotype; parent of the same genotype 0/0, no ALT read, >= $SV_PARENT_MIN_DP reads).
# Output: $WORK/05_SVs/<strain>.joint.pbsv(.PASS).vcf.gz; $WORK/05_SVs/novel/<strain>/<sample>.novel_svs.bed
#SBATCH --job-name=vp08_pbsvJ
#SBATCH --array=0-3
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --time=08:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/08_pbsv_joint_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); REF=$(ref_of "$ST"); D="$WORK/05_SVs"
gdc_modules "$BCFTOOLS_MODULE"; pb_env
SIG=(); miss=(); for s in $(strain_samples "$ST"); do
    [[ -s "$D/svsig/$s.svsig.gz" ]] && SIG+=("$D/svsig/$s.svsig.gz") || miss+=("$s"); done
(( ${#miss[@]} == 0 )) || { echo "ERROR: $ST - svsig missing for: ${miss[*]} (run step 07 for them first)"; exit 1; }
echo "$ST: ${#SIG[@]} samples"
pbsv call --hifi -m "$SV_MIN_SIZE" -j "$SLURM_CPUS_PER_TASK" "$REF" "${SIG[@]}" "$D/$ST.joint.pbsv.vcf"
bcftools sort -Oz -o "$D/$ST.joint.pbsv.vcf.gz" "$D/$ST.joint.pbsv.vcf" && rm -f "$D/$ST.joint.pbsv.vcf"
bcftools index -t "$D/$ST.joint.pbsv.vcf.gz"
bcftools view -f PASS -T ^"$(excl_of "$ST")" \
  -i "INFO/SVTYPE!=\"BND\" && (INFO/SVLEN=\".\" || abs(INFO/SVLEN)>=$SV_MIN_SIZE)" \
  -Oz -o "$D/$ST.joint.pbsv.PASS.vcf.gz" "$D/$ST.joint.pbsv.vcf.gz"
bcftools index -t "$D/$ST.joint.pbsv.PASS.vcf.gz"
echo "PASS SVs: $(bcftools view -H "$D/$ST.joint.pbsv.PASS.vcf.gz" | wc -l)"
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/novel_variants.py sv "$D/$ST.joint.pbsv.PASS.vcf.gz" "$SAMPLES_TSV" "$ST" "$D/novel/$ST" \
  --parent-min-dp "$SV_PARENT_MIN_DP"
