#!/bin/bash
# Step 06b - per strain: (1) read counts per SNP site for all samples jointly (bcftools mpileup; MAPQ >= $AF_MIN_MAPQ,
# base quality >= $AF_MIN_BASEQ, no indels, sites with >= $AF_MIN_ALT alt reads in any sample); (2) new SNPs by allele
# frequency (populations and single colonies), by Clair3 (single colonies) and by GATK (step 06), all vs the parent of
# the same genotype; (3) agreement between callers; (4) sharing classes (private / within_replicate / multi_replicate;
# per-line count = private + within_replicate), C>T/G>A and in_TE per call.          scripts/snp_callers.py
# Output: $WORK/04_SNPs/af/<strain>.mpileup.vcf.gz; $WORK/04_SNPs/novel_callers/<strain>/<sample>.<caller>.bed,
#         $WORK/04_SNPs/novel_callers/<strain>/<sample>.final.bed, caller_comparison.tsv, novel_snp_classes.tsv
#SBATCH --job-name=vp06b_snpaf
#SBATCH --array=0-3
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=3G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06b_snp_af_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
ST=$(strain_field "$SLURM_ARRAY_TASK_ID" 1); REF=$(ref_of "$ST"); D="$WORK/04_SNPs"
gdc_modules "$BCFTOOLS_MODULE"
BL="$D/af/$ST.bams.txt"; : > "$BL"; miss=()
for s in $(strain_samples "$ST"); do
    [[ -s "$(snp_bam_of "$s").bai" ]] && echo "$(snp_bam_of "$s")" >> "$BL" || miss+=("$s (SNP BAM, step 03b)")
    [[ "$(sample_type "$s")" == pop || -s "$D/clair3/$s/merge_output.vcf.gz" ]] || miss+=("$s (Clair3)")
done
(( ${#miss[@]} == 0 )) || { echo "ERROR: $ST missing: ${miss[*]}"; exit 1; }
bcftools --version 2>&1 | head -1 || true
OUT=$(mpileup_of "$ST")   # on the SNP-calling BAMs (step 03b)
if [[ -s "$OUT.tbi" && "${FORCE_MPILEUP:-0}" != 1 ]]; then
    echo "read counts exist, reused: $OUT   (FORCE_MPILEUP=1 sbatch ... to recount, e.g. after new BAMs)"
else
    TMP="$D/af/tmp_$ST"; rm -rf "$TMP"; mkdir -p "$TMP"
    # per chromosome in parallel (mt decoy excluded), then concatenated
    cut -f1 "$REF.fai" | grep -vx mt > "$TMP/chroms.txt"
    xargs -P "$SLURM_CPUS_PER_TASK" -I{} sh -c 'bcftools mpileup -f "$1" -b "$2" -r "$3" -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP \
        -q "$4" -Q "$5" -I -B -d 100000 -Ou 2>/dev/null | bcftools view -i "MAX(FMT/AD[*:1])>=$6" -Oz -o "$7/$3.vcf.gz"' \
        _ "$REF" "$BL" {} "$AF_MIN_MAPQ" "$AF_MIN_BASEQ" "$AF_MIN_ALT" "$TMP" < "$TMP/chroms.txt"
    bcftools concat -Oz -o "$OUT" $(sed "s|^|$TMP/|; s|$|.vcf.gz|" "$TMP/chroms.txt")
    bcftools index -t "$OUT"; rm -rf "$TMP"
fi
echo "sites with >= $AF_MIN_ALT alt reads in any sample: $(bcftools view -H "$OUT" | wc -l)"
python3 /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/snp_callers.py --strain "$ST" --samples "$SAMPLES_TSV" --work "$WORK" --mpileup "$OUT" \
  --exclude "$(excl_of "$ST")" --min-alt "$AF_MIN_ALT" --min-af-pop "$AF_MIN_AF_POP" --min-af-sc "$AF_MIN_AF_SC" \
  --min-dp "$AF_MIN_DP" --parent-max-alt "$AF_PARENT_MAX_ALT" --max-depth-x "$SNP_MAX_DEPTH_X" \
  --clair3-min-af "$CLAIR3_MIN_AF" --share-min-alt "$SHARE_MIN_ALT" --te-bed "$(te_bed_of "$ST")" --clairs-dir "$D/clairs" \
  --out "$D/novel_callers/$ST"
