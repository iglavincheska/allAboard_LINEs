#!/bin/bash
# Step 05d - GATK Mutect2 per evolved sample: the evolved sample is the "tumor", the parent of the same genotype the
# "normal" (WT lines vs WT ancestor, dim2 lines vs dim2 parent); nuclear chromosomes only. No population germline
# resource, no panel of normals, no orientation model (human / Illumina specific). FilterMutectCalls -> PASS SNVs.
# Input: SNP-calling BAMs (step 03b). Parents are skipped. Output: $WORK/04_SNPs/mutect2/<sample>.filtered.vcf.gz (and .PASS.snvs.vcf.gz)
#SBATCH --job-name=vp05d_mutect2
#SBATCH --array=0-35
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=6G
#SBATCH --time=12:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/05d_mutect2_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2); G=$(sample_field "$SLURM_ARRAY_TASK_ID" 3)
[[ "$(sample_type "$S")" == parent ]] && { echo "$S: parent - skipped"; exit 0; }
P=$(rows "$SAMPLES_TSV" | awk -F'\t' -v s="$ST" -v g="$G" '$2 == s && $3 == g && $4 == "True" {print $1}')
[[ -n "$P" ]] || { echo "ERROR: no parent for $ST $G"; exit 1; }
REF=$(ref_of "$ST"); D="$WORK/04_SNPs/mutect2"; O="$D/$S"
for f in "$(snp_bam_of "$S")" "$(snp_bam_of "$P")"; do [[ -s "$f" ]] || { echo "ERROR: missing $f"; exit 1; }; done
gdc_modules "$GATK_MODULE" "$BCFTOOLS_MODULE"
gatk --version 2>&1 | grep -i "GATK" | head -1 || true
cut -f1 "$REF.fai" | grep -vx mt > "$O.intervals.list"
echo "$S (tumor) vs $P (normal)"
gatk --java-options "-Xmx10g -XX:ParallelGCThreads=1" Mutect2 -R "$REF" \
  -I "$(snp_bam_of "$S")" -I "$(snp_bam_of "$P")" -normal "$P" \
  -L "$O.intervals.list" -O "$O.unfiltered.vcf.gz" --native-pair-hmm-threads "$SLURM_CPUS_PER_TASK"
gatk --java-options "-Xmx8g" FilterMutectCalls -R "$REF" -V "$O.unfiltered.vcf.gz" -O "$O.filtered.vcf.gz"
echo "filters: $(bcftools query -f '%FILTER\n' "$O.filtered.vcf.gz" | tr ';' '\n' | sort | uniq -c | sort -k1,1nr | tr '\n' ' ')"
bcftools view -f PASS -v snps -T ^"$(excl_of "$ST")" "$O.filtered.vcf.gz" -Oz -o "$O.PASS.snvs.vcf.gz"
bcftools index -t "$O.PASS.snvs.vcf.gz"
echo "$S: PASS SNVs $(bcftools view -H "$O.PASS.snvs.vcf.gz" | wc -l)"
