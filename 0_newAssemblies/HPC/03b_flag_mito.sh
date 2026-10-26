#!/bin/bash
# Step 03b - flag mitochondrial contigs before scaffolding (as in the runs behind the final assemblies).
# Primary contigs are aligned to the IPO323 mitochondrial genome (minimap2 asm5, MAPQ >= 30); a contig is flagged when
# one alignment covers >= 90 % of its length at >= 90 % identity and the contig is <= 150 kb (larger = nuclear with a
# NUMT). Flagged contigs are renamed "mito_flagged_<contig>" and stay in the RagTag input, so they end up unplaced and are
# dropped with the other unplaced contigs in step 05.
# Usage: bash 03b_flag_mito.sh <sample>
#   Output: $WORK/01_hifiasm/<sample>/<sample>.p_ctg.mitoflagged.fa, <sample>.mito_contigs.tsv
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
gdc_modules minimap2 samtools seqkit
S="$1"; D="$WORK/01_hifiasm/$S"; P="$D/${S}.p_ctg.fa"
MIN_COV=0.90; MIN_ID=90; MAX_LEN=150000
minimap2 -ax asm5 -t 2 "$MITO_REF" "$P" 2>/dev/null | samtools view -F 4 -q 30 - | \
    awk -v mc="$MIN_COV" -v mi="$MIN_ID" -v ml="$MAX_LEN" '{
        cig=$6; aln=0; while (match(cig, /[0-9]+[MID=X]/)) {aln += substr(cig, RSTART, RLENGTH-1); cig = substr(cig, RSTART+RLENGTH)}
        nm=0; for (i=12; i<=NF; i++) if ($i ~ /^NM:i:/) nm = substr($i, 6) + 0
        len = length($10); id = (aln > 0) ? 100 * (1 - nm/aln) : 0; cov = (len > 0) ? aln/len : 0
        if (cov >= mc && id >= mi && len <= ml) printf "%s\t%d\t%.3f\t%.2f\n", $1, len, cov, id}' | \
    sort -u -k1,1 > "$D/${S}.mito_contigs.tsv"
awk 'NR==FNR {f[$1]=1; next} /^>/ {n=substr($1,2); if (n in f) $0=">mito_flagged_"n} {print}' \
    "$D/${S}.mito_contigs.tsv" "$P" > "$D/${S}.p_ctg.mitoflagged.fa"
echo "$S: $(wc -l < "$D/${S}.mito_contigs.tsv") mitochondrial contigs flagged ($(awk '{s+=$2} END{print s+0}' "$D/${S}.mito_contigs.tsv") bp)"
