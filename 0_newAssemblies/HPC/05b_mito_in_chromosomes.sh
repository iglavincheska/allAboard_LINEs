#!/bin/bash
# Step 05b - mitochondrial sequence INSIDE the final chromosomes (e.g. hifiasm chimeras joining mitochondrial reads to a
# chromosome end). The IPO323 mitochondrial genome is aligned to the final assembly (minimap2 asm5); aligned blocks
# > 1 kb are written to a BED to be excluded from variant calls.
# Usage: bash 05b_mito_in_chromosomes.sh <sample>     Output: $WORK/03_final/<sample>.mito_blocks.bed
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
gdc_modules minimap2 bedtools
S="$1"; A="$WORK/03_final/${S}.clean.fasta"
minimap2 -x asm5 "$A" "$MITO_REF" 2>/dev/null | awk -v OFS='\t' '{print $6, $8, $9}' | sort -k1,1 -k2,2n | \
    bedtools merge -d 2000 -i - | awk -v OFS='\t' -v s="$S" '$3-$2 > 1000 {print $1, $2, $3, s}' > "$WORK/03_final/${S}.mito_blocks.bed"
echo "$S: $(wc -l < "$WORK/03_final/${S}.mito_blocks.bed") mitochondrial block(s) > 1 kb in chromosomes"
cat "$WORK/03_final/${S}.mito_blocks.bed"
