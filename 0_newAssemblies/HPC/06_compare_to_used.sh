#!/bin/bash
# Step 06 - per-chromosome comparison of the rebuilt final assembly with the assembly used downstream
# (MD5 of the upper-cased sequence; chromosome names compared after stripping "_RagTag" suffixes).
# Usage: bash 06_compare_to_used.sh <sample>     Output: $WORK/04_compare/<sample>.md5_compare.tsv
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
S="$1"; USED=$(find "$USED_DIR" -name "$(awk -F'\t' -v s="$S" '$1==s{print $4}' "$SAMPLES_TSV")" | head -1)
[[ -s "$USED" ]] || { echo "ERROR: used assembly for $S not found under $USED_DIR"; exit 1; }
md5tab() { python3 - "$1" <<'PY'
import hashlib, re, sys
n, b = None, []
def out():
    if n: s = "".join(b).upper(); print(re.sub(r"(_RagTag)+$", "", n), len(s), hashlib.md5(s.encode()).hexdigest(), sep="\t")
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith(">"): out(); n = l[1:].split()[0]; b = []
    else: b.append(l)
out()
PY
}
join -t $'\t' -a1 -a2 -e NA -o 0,1.2,1.3,2.2,2.3 <(md5tab "$WORK/03_final/${S}.clean.fasta" | sort) <(md5tab "$USED" | sort) | \
    awk -F'\t' 'BEGIN{print "chromosome\tlen_rebuilt\tmd5_rebuilt\tlen_used\tmd5_used\tidentical"} {print $0"\t"(($3==$5)?"yes":"NO")}' \
    > "$WORK/04_compare/${S}.md5_compare.tsv"
echo "$S: $(awk -F'\t' 'NR>1 && $6=="yes"' "$WORK/04_compare/${S}.md5_compare.tsv" | wc -l) identical, $(awk -F'\t' 'NR>1 && $6!="yes"' "$WORK/04_compare/${S}.md5_compare.tsv" | wc -l) different"
