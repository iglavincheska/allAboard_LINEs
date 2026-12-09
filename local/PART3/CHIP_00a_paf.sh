#!/bin/bash
# PART3 step 0a — whole-genome alignments of the IPO323 WT parent to the evolved / +dim2 assemblies (minimap2 PAF with
# cs tags), used by lib_liftover.py, lib_sc2_insertions.py, CHIP_00c, CHIP_04 and CHIP_12.
# Previously made by hand; same command as documented in lib_liftover.py:
#   minimap2 -x asm5 -c --cs -t 4 <target.fa> <query.fa> > <query>_to_<target>.paf   (query = WT parent)
# Needs: minimap2 on the PATH (local conda env).
# Run:   bash /Users/iglavinchesk/allAboard_LINEs/local/PART3/CHIP_00a_paf.sh
set -euo pipefail
WP2_ROOT=${WP2_ROOT:-/Users/iglavinchesk/WP2}
LOCAL_OUT=${LOCAL_OUT:-"$WP2_ROOT/FINAL/local/out"}
G="$WP2_ROOT/data/00_genomes/post_evol_assemblies/ragtag"
O="$LOCAL_OUT/CHIP"
T=4
WT=$G/IPO323_WT_parent.clean.fasta
mkdir -p "$O"
# name of the target | assembly (plain list: macOS ships bash 3.2, no associative arrays)
for pair in "SC2|$G/IPO323_WT_18C_R3_sc.renamed.clean.fa" \
            "dim2_parent|$G/IPO323_dim2_parent.clean.fasta" \
            "dim2_SC1|$G/IPO323_dim2_18C_R2_sc.renamed.clean.fa"; do
  k=${pair%%|*}; f=${pair#*|}
  [[ -s "$f" ]] || { echo "missing $f" >&2; exit 1; }
  echo "WT parent -> $k ($f)"
  minimap2 -x asm5 -c --cs -t "$T" "$f" "$WT" > "$O/IPO323_WT_parent_to_${k}.paf"
done
minimap2 --version > "$O/IPO323_WT_parent_to_paf.minimap2_version.txt"
ls -l "$O"/IPO323_WT_parent_to_*.paf
