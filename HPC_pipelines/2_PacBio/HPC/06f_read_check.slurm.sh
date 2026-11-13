#!/bin/bash
# Step 06f (SNP read-level check) - for every candidate SNP of an evolved sample (step 06b: <sample>.final.bed, which
# includes all classes), compare the reads carrying the alternative allele with the reads carrying the reference allele
# at the same site: split alignments (SA tag), clipping near the site, local mismatch density (+-500 bp; excluding the
# site, and excluding all candidate sites of the sample), indels >= 2 bp, whole-read divergence (NM).
# Misplaced reads from another copy (new TE copy, duplication, paralog absent from the reference) carry many other
# differences and/or are split/clipped; real mutations sit in otherwise normal reads.  scripts/read_check.py
# Needs: step 06b for the strain. Parents are skipped.
# Run: sbatch 06f_read_check.slurm.sh   (or --array=<indices>)
# Output: $WORK/04_SNPs/read_check/<strain>/<sample>.read_check.tsv
#SBATCH --job-name=vp06f_rcheck
#SBATCH --array=0-35
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results/logs/06f_read_check_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
S=$(sample_field "$SLURM_ARRAY_TASK_ID" 1); ST=$(sample_field "$SLURM_ARRAY_TASK_ID" 2)
[[ "$(sample_type "$S")" == parent ]] && { echo "$S: parent - skipped"; exit 0; }
# sites: union of the three approaches (step 06h) if available, otherwise the step-06b final calls
SITES="$WORK/04_SNPs/compare/$ST/$S.union.bed"
[[ -s "$SITES" ]] || SITES="$WORK/04_SNPs/novel_callers/$ST/$S.final.bed"
[[ -s "$SITES" ]] || { echo "ERROR: no candidate sites for $S (run 06h or 06b for $ST)"; exit 1; }
echo "sites: $SITES"
O="$WORK/04_SNPs/read_check/$ST"; mkdir -p "$O"
# python with pysam + numpy: the Clair3 env has both (whatshap dependency); no GDC stack (python shadowing)
module purge 2>/dev/null || true; unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME
clair3_env
PY="$CONDA_PREFIX/bin/python3"
"$PY" -c "import pysam, numpy" || { echo "ERROR: pysam/numpy missing in $CLAIR3_ENV"; exit 1; }
"$PY" /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/scripts/read_check.py --bam "$(snp_bam_of "$S")" \
  --ref "$(ref_of "$ST")" --sites "$SITES" --candidates "$SITES" --min-mapq "$AF_MIN_MAPQ" --min-baseq "$AF_MIN_BASEQ" \
  --out "$O/$S.read_check.tsv"
awk -F'\t' 'NR > 1 {n++; p += $NF; split($(NF-1), f, ","); for (i in f) c[f[i]]++} END {printf "%d sites, %d pass;", n, p; for (k in c) if (k != "-") printf " %s=%d", k, c[k]; print ""}' "$O/$S.read_check.tsv"
