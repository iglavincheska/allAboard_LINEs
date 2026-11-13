#!/bin/bash
# Step 00 (login node, read only) - draft sample_archives.tsv: every *_clean.tar under RAW_ROOT is listed;
# archives whose name starts with a sample id ("<sample>_clean.tar", as in the renamed scratch copies) are
# assigned automatically. Everything else goes to sample_archives.unmatched.txt -> assign by hand with the
# BMK sampleName_clientId tables (one line per archive; a sample with several SMRT-cell archives gets several lines).
# Usage: bash /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_make_archive_table.sh   (then check sample_archives.tsv; it is not overwritten if it exists)
set -euo pipefail
source /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
OUT="$ARCHIVES_TSV"; [[ $(rows "$ARCHIVES_TSV" 2>/dev/null | wc -l) -gt 0 ]] && OUT="${ARCHIVES_TSV%.tsv}.draft.tsv"
find "$RAW_ROOT" -type f -name "*_clean.tar*" | sort > "$PIPE_DIR/raw_archives_all.txt"
echo "$(wc -l < "$PIPE_DIR/raw_archives_all.txt") archives under $RAW_ROOT"
find "$RAW_ROOT" -iname "*sampleName_clientId*" | sort > "$PIPE_DIR/bmk_sample_tables.txt" || true
python3 - "$SAMPLES_TSV" "$PIPE_DIR/raw_archives_all.txt" "$OUT" "$PIPE_DIR/sample_archives.unmatched.txt" <<'PY'
import sys, os
samples = [l.split("\t")[0] for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
arch = [l.strip() for l in open(sys.argv[2]) if l.strip()]
hit, used = {s: [] for s in samples}, set()
for a in arch:
    b = os.path.basename(a)
    for s in samples:
        if b == f"{s}_clean.tar" or b.startswith(f"{s}_clean.tar"):
            hit[s].append(a); used.add(a)
with open(sys.argv[3], "w") as fh:
    fh.write("#sample_id\tarchive\n")
    for s in samples:
        for a in hit[s]:
            fh.write(f"{s}\t{a}\n")
with open(sys.argv[4], "w") as fh:
    fh.write("# samples without archive:\n" + "".join(f"{s}\n" for s in samples if not hit[s]))
    fh.write("# archives not assigned:\n" + "".join(f"{a}\n" for a in arch if a not in used))
miss = [s for s in samples if not hit[s]]
print(f"assigned {len(samples) - len(miss)}/{len(samples)} samples -> {sys.argv[3]}")
if miss: print("NOT assigned (see sample_archives.unmatched.txt):", *miss, sep="\n  ")
PY
echo "BMK sample tables: $PIPE_DIR/bmk_sample_tables.txt"
