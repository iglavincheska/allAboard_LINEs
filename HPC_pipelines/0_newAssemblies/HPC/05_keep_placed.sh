#!/bin/bash
# Step 05 - final assembly = chromosomes placed by RagTag (reference chromosome name + "_RagTag"), plus contigs listed in
# extra_chromosomes.tsv (renamed). Unplaced and mitochondrial contigs (mito_flagged_*, step 03b) are dropped and
# counted separately in <sample>.removed.tsv.
# Usage: bash 05_keep_placed.sh <sample>     Output: $WORK/03_final/<sample>.clean.fasta(.fai) + <sample>.removed.tsv
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
gdc_modules seqkit samtools
S="$1"; D="$WORK/02_ragtag/$S"; O="$WORK/03_final"
REF="$REF_DIR/$(awk -F'\t' -v s="$S" '$1==s{print $3}' "$SAMPLES_TSV")"
grep '^>' "$REF" | sed 's/^>//; s/ .*//; s/$/_RagTag/' > "$O/${S}.placed_names"
seqkit grep -f "$O/${S}.placed_names" "$D/ragtag.scaffold.fasta" > "$O/${S}.clean.fasta"
awk -F'\t' -v s="$S" '!/^#/ && $1==s {print $2"_RagTag\t"$3}' "$EXTRA_TSV" | while IFS=$'\t' read -r old new; do
    seqkit grep -p "$old" "$D/ragtag.scaffold.fasta" | sed "s/^>.*/>$new/" >> "$O/${S}.clean.fasta"
done
samtools faidx "$O/${S}.clean.fasta"
# removed contigs: mitochondrial vs other
seqkit grep -v -f <(cut -f1 "$O/${S}.clean.fasta.fai"; awk -F'\t' -v s="$S" '!/^#/ && $1==s {print $2"_RagTag"}' "$EXTRA_TSV") \
    "$D/ragtag.scaffold.fasta" > "$O/${S}.removed.fa"
grep "^>mito_flagged_" "$O/${S}.removed.fa" | sed 's/^>//' > "$O/${S}.removed_mito.names"   # flagged in step 03b
seqkit fx2tab -n -l "$O/${S}.removed.fa" | awk -v f="$O/${S}.removed_mito.names" \
    'BEGIN{while((getline l<f)>0) mt[l]=1; print "contig\tlength\tclass"} {print $1"\t"$2"\t"(($1 in mt)?"mitochondrial":"unplaced")}' \
    > "$O/${S}.removed.tsv"
echo "$S: $(wc -l < "$O/${S}.clean.fasta.fai") chromosomes kept; removed: $(awk 'NR>1' "$O/${S}.removed.tsv" | cut -f3 | sort | uniq -c | tr '\n' ' ')"
