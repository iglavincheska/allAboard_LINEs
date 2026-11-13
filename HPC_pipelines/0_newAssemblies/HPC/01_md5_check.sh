#!/bin/bash
# Step 01 - verify the BMK delivery archives against their data_md5.txt manifests (read only).
# Usage: bash 01_md5_check.sh            -> $WORK/logs/01_md5_check.tsv
set -uo pipefail
source "$(dirname "$0")/00_config.sh"
OUT="$WORK/logs/01_md5_check.tsv"
echo -e "manifest\tfile\tstatus" > "$OUT"
find "$RAW_ROOT" -name "data_md5.txt" | while read -r m; do
    ( cd "$(dirname "$m")" && md5sum -c "$(basename "$m")" 2>&1 ) | \
        awk -v m="$m" -F': ' 'NF>=2 {print m"\t"$1"\t"$NF}' >> "$OUT"
done
echo "OK: $(grep -c $'\tOK$' "$OUT")   FAILED/missing: $(grep -vc $'\tOK$' "$OUT")  (header included)"
