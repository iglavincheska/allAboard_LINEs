#!/usr/bin/env bash
# Assemble the full-analysis archive.  Copies only; nothing outside
# _release_final/full_pipeline is written, and symlinks are dereferenced.
set -euo pipefail

REPO="${REPO:-/Users/iglavinchesk/allAboard_LINEs}"
DEST="$REPO/_release_final/full_pipeline"
WP2="${WP2:-$HOME/WP2}"
# Assembly-time derivation scripts live outside the deposit (not shipped).
VERIFY="${VERIFY:-$REPO/_release_final/_verify}"

echo "assembling $DEST"
mkdir -p "$DEST/local" "$DEST/input_data" "$DEST/reference"

# --- code ---------------------------------------------------------------
# -L dereferences: PART2/lib5mc.py is a symlink to PART1's, and six files
# under input_data/WWpopulation are symlinks too.  .snakemake is 1695 files
# and 213 MB of cached conda environments, rebuilt from envs/*.yaml instead.
# NO --delete of any kind, and -u (skip files newer in the archive).  The
# archive is hand-curated now: --delete-excluded used to delete exactly the
# files it was meant to protect (it deletes *excluded* destination files, so
# local/Snakefile and local/config.yaml were removed on every rebuild), and
# plain --delete removes anything absent from the source, which would take
# PART5/MFS1_01_amplicon_blast.py and PART5/mfs1_isolate_ids.tsv with it.
# The cost is that files from an older build linger; losing edits is worse.
rsync -auL \
  --exclude '.snakemake/' --exclude '__pycache__/' --exclude '*.pyc' \
  --exclude '.DS_Store' --exclude 'backup/' \
  --exclude '/Snakefile' --exclude '/config.yaml' \
  "$REPO/local/" "$DEST/local/"
echo "  code: $(find "$DEST/local" -type f | wc -l | tr -d ' ') files"
# PART5 holds the Figure 5 pre-analysis (MFS1_01); ensure it exists.
mkdir -p "$DEST/local/PART5"

# Snakefile and config.yaml are the rebuilt ones already in $DEST/local;
# --exclude above keeps rsync from overwriting them with the originals.
for f in Snakefile config.yaml; do
  [ -f "$DEST/local/$f" ] || { echo "MISSING $DEST/local/$f"; exit 1; }
done
for f in PART1/te_merge_pipeline/config/config.yaml \
         PART1/te_merge_pipeline/workflow/Snakefile; do
  [ -f "$DEST/local/$f" ] || { echo "MISSING $DEST/local/$f"; exit 1; }
done

[ -f "$DEST/.build_keepout" ] || { echo "MISSING $DEST/.build_keepout"; exit 1; }

# --- figure and table scripts ------------------------------------------
# The workflow runs figures/*.py directly, so they are part of the pipeline,
# not a separate deliverable.  Everything they *produce* is excluded: output/
# and source_data_renumbered/ are regenerated, and figures/source_data and
# figures/output are symlinks into the shared trees which must not be
# dereferenced into the archive.
# -u and the keep-out list: files deleted from or edited in the archive by
# hand must not come back or be overwritten.  See .build_keepout.
rsync -auL --exclude-from="$DEST/.build_keepout" \
  --exclude '__pycache__/' --exclude '*.pyc' --exclude '.DS_Store' \
  --exclude '_old_figures/' --exclude '_reorg/' --exclude 'backup/' \
  --exclude 'FINALMainFigs/' --exclude 'plot_only/' \
  --exclude 'source_data' --exclude 'source_data_renumbered' \
  --exclude 'output' --exclude 'output_renumbered' \
  --exclude 'Rplots.pdf' --exclude 'z' \
  "$REPO/figures/" "$DEST/figures/"
echo "  figure scripts: $(find "$DEST/figures" -type f | wc -l | tr -d ' ') files"

# The analysis writes here and the figure scripts read from here: in the
# original those are the same tree via a symlink, so keep them the same tree.
mkdir -p "$DEST/figures/source_data/Fig5" "$DEST/figure_source_data"

# Figure 5's supplied inputs: the reference, the measured EC50 phenotypes and
# the two curated insert-type tables.  The two BLAST tables are NOT copied --
# MFS1_01 derives them.
for f in mfs1_atg_plus2000.fasta phenotypes_mfs1.txt map_rows.tsv all_types.tsv; do
  if [ -f "$REPO/figures/source_data/Fig5/$f" ]; then
    cp -c "$REPO/figures/source_data/Fig5/$f" "$DEST/figures/source_data/Fig5/" \
      2>/dev/null || cp "$REPO/figures/source_data/Fig5/$f" \
                        "$DEST/figures/source_data/Fig5/"
  else
    echo "  MISSING Fig5 input: $f"
  fi
done
[ -f "$DEST/local/PART5/mfs1_isolate_ids.tsv" ] \
  || echo "  NOTE: local/PART5/mfs1_isolate_ids.tsv absent -- MFS1_01 needs it"

# --- inputs -------------------------------------------------------------
# Hard links, not copies: input_data is ~3.4 GB and a second copy needs space
# the disk does not have.  The links cost nothing, point at the same blocks,
# and tar -h writes real files into the archive.  LINK=0 forces real copies.
if [ "${LINK:-1}" = "1" ]; then
  # macOS cp has no -l (hard link); it has -c, which clones on APFS -- a
  # copy-on-write reference that costs no space until something is written.
  cp -Rc "$REPO/input_data/." "$DEST/input_data/" 2>/dev/null || {
    echo "  clone unavailable (not APFS?); falling back to a real copy"
    rsync -aL --exclude '.DS_Store' "$REPO/input_data/" "$DEST/input_data/"; }
  # the six WWpopulation symlinks cannot be hard-linked, so resolve them
  find "$DEST/input_data" -type l | while read -r l; do
    # allIsolatesAssigned.tsv is deliberately not resolved: the archive ships
    # the derived subset instead, written below.  Resolving it here would copy
    # 1.25 GB only to delete it again.
    case "$(basename "$l")" in allIsolatesAssigned.tsv) continue;; esac
    t=$(cd "$(dirname "$l")" && readlink "$l"); t=$(cd "$(dirname "$l")" && \
      cd "$(dirname "$t")" 2>/dev/null && pwd)/$(basename "$t")
    [ -f "$t" ] && { rm -f "$l"; cp "$t" "$l"; echo "  resolved $(basename "$l")"; }
  done
else
  rsync -aL --exclude '.DS_Store' "$REPO/input_data/" "$DEST/input_data/"
fi
find "$DEST/input_data" -name '.DS_Store' -delete 2>/dev/null || true

# --- methods_qc: small QC/stats inputs for Supplementary Tables 13-16 ------
# EulerTables.py + 00.methods_tables.py build the PacBio / assembly / RNA-seq /
# ChIP stats tables from these.  They are small QC summaries (~2 MB), copied
# from WP2 into a WP2-mirroring subtree so EulerTables' FIGURE_INPUTS_ROOT
# resolves every path.  Not in input_manifest.txt -- staged here instead.
MQC="$DEST/input_data/methods_qc"
mkdir -p "$MQC"
for rel in \
  data/09_PacBio/FINAL/pacbio_samples.tsv \
  data/09_PacBio/FINAL/pacbio_strains.tsv \
  FINAL/HPC_pipelines/methods/00.assembly_stats.tsv \
  FINAL/HPC_pipelines/methods/00.assembly_stats_per_chromosome.tsv \
  FINAL/HPC_pipelines/methods/00.assembly_mito_blocks.bed \
  data/05_RNAseq/FINAL/qc/qc_summary.tsv \
  data/05_RNAseq/FINAL/telocal_version.txt \
  data/05_RNAseq/FINAL/tetranscripts_version.txt \
  data/08_ChIPseq/FINAL/qc/read_table.tsv \
  data/08_ChIPseq/FINAL/qc/peak_overlap.tsv \
  data/08_ChIPseq/FINAL/tool_versions_chip_env.txt; do
  if [ -e "$WP2/$rel" ]; then
    mkdir -p "$MQC/$(dirname "$rel")"; cp "$WP2/$rel" "$MQC/$rel"
  else
    echo "  methods_qc: missing $rel"
  fi
done
# globbed QC sets (per-mark metrics/correlation, diffbind offsets)
for g in \
  "data/08_ChIPseq/FINAL/qc/2wtParent/per_mark/*_fingerprint_metrics.tsv" \
  "data/08_ChIPseq/FINAL/qc/2wtParent/per_mark/*_correlation.tsv" \
  "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/*_OFFSETS.csv"; do
  for s in $WP2/$g; do
    [ -e "$s" ] || continue
    rel="${s#$WP2/}"; mkdir -p "$MQC/$(dirname "$rel")"; cp "$s" "$MQC/$rel"
  done
done
echo "  methods_qc: $(find "$MQC" -type f | wc -l | tr -d ' ') file(s), $(du -sh "$MQC" | cut -f1)"

# --- WWpopulation calls: ship the derived subset ------------------------
# WWpop_common.R reads nine of the 25 columns and filters to the metadata
# isolates one line later, so the archive carries that subset: 56 MB gzipped
# against 1.25 GB, and Supplementary Figure 12 becomes reproducible without
# >10 GB of RAM for base read.table().  The table is CC BY 4.0, so this is a
# permitted adaptation; the derivation is recorded in _verify/ (not shipped) and
# README.txt carries the attribution and the DOI of the full table.
WWP="$DEST/input_data/WWpopulation"
SUB="$WWP/allIsolatesAssigned.subset.tsv.gz"
CALLS="$WWP/allIsolatesAssigned.tsv"
if [ -e "$CALLS" ]; then
  # the entry is normally a symlink into WP2; follow it to the real table
  FULL=$(python3 -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$CALLS")
  if [ ! -f "$FULL" ]; then
    echo "  WARNING: $CALLS does not resolve to a file; subset not written"
  else
    echo "  deriving the WWpopulation call subset"
    python3 "$VERIFY/WWPOP_00_subset.py" \
      --calls "$FULL" --metadata "$WWP/Metadata_WWpopulation.txt" --out "$SUB"
    rm -f "$CALLS"
  fi
elif [ -f "$SUB" ]; then
  echo "  WWpopulation subset already present, kept"
else
  echo "  WARNING: neither the full call table nor the subset is present"
fi
[ -f "$SUB" ] || echo "  WARNING: $SUB missing -- SuppFig12 and Fig5a-d will not run"

# --- phenotyping: drop the rows nothing reads ---------------------------
# The post-evolution plates also carried ISY92, a fifth strain that appears
# in no script here, the lines evolved at 28 C, and the evolved lines of
# 3D7 / IR0126B / IR0148B, of which only the ancestors are used.  Both
# consumers discard them before any eAUC, ratio, test or BH correction, so
# removing them cannot change a result -- and that was verified by running
# PHENO_00 / 01 / 02 before and after and diffing the output TSVs, which
# came out identical.  --drop-og-isy92 also unlabels ISY92 in the Dec 2023
# layout, which keeps its growth parameters out of the deposited
# PHENO_ancestor_growth_fits.tsv; its raw OD readings stay in the workbooks.
# The bixafen / propiconazole plates are kept: nothing reads them either,
# but they are the raw readings behind the EC50 column that IS reported.
if [ -f "$VERIFY/PHENO_00_prune_inputs.py" ]; then
  python3 "$VERIFY/PHENO_00_prune_inputs.py" \
    --inputs "$DEST/input_data" --drop-og-isy92
else
  echo "  WARNING: PHENO_00_prune_inputs.py absent -- phenotyping not pruned"
fi

# --- MFS1 amplicons: derive the tables, do not redistribute the fastas ---
# The 83 per-isolate amplicon consensuses are deposited separately, so the
# archive does not carry a second copy of them.  The two BLAST tables they
# produce are derived here instead, with the same script and the same flags
# the workflow would use, and shipped in figures/source_data/Fig5.  Anyone
# who fetches the amplicons into
# input_data/PART4/data/MFS1/2021_Elza/2_Consensus can regenerate and compare
# them: rule MFS1_01 appears as soon as that directory holds *.fasta.
AMP="$WP2/data/MFS1/2021_Elza/2_Consensus"
FIG5SRC="$DEST/figures/source_data/Fig5"
MFS1_SCRIPT="$DEST/local/PART5/MFS1_01_amplicon_blast.py"
IDS="$DEST/local/PART5/mfs1_isolate_ids.tsv"
if ! [ -f "$IDS" ]; then
  echo "  NOTE: $IDS absent -- generate it with"
  echo "        MFS1_01_amplicon_blast.py --write-id-map first"
elif ! ls "$AMP"/*.fasta >/dev/null 2>&1; then
  echo "  NOTE: no amplicon fastas in $AMP"
  for f in amplicons_vs_mfs1ref.tsv mfs1_w2020_vs_ZymTri_2023.full.tsv; do
    [ -f "$FIG5SRC/$f" ] || echo "  WARNING: $FIG5SRC/$f missing and cannot be derived"
  done
elif [ -f "$FIG5SRC/amplicons_vs_mfs1ref.tsv" ] \
     && [ -f "$FIG5SRC/mfs1_w2020_vs_ZymTri_2023.full.tsv" ] \
     && [ "${REDERIVE_MFS1:-0}" != "1" ]; then
  echo "  MFS1 BLAST tables already present, kept (REDERIVE_MFS1=1 to redo)"
else
  echo "  deriving the MFS1 BLAST tables from $(ls "$AMP"/*.fasta | wc -l | tr -d ' ') amplicon(s)"
  python3 "$MFS1_SCRIPT" --amplicons "$AMP"/*.fasta \
    --id-map "$IDS" --mfs1-ref "$FIG5SRC/mfs1_atg_plus2000.fasta" \
    --te-library "$DEST/input_data/PART1/data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta" \
    --out "$FIG5SRC" --no-dust --orient-to-ref --evalue-mfs1 1e-3 --evalue-te 10
fi
# the amplicons must not be in input_data, and the manifest must not list them:
# earlier builds staged them under PART4/data/MFS1, so clear both idempotently
rm -rf "$DEST/input_data/PART4/data/MFS1"
MAN="$DEST/local/input_manifest.txt"
grep -v '^PART4/data/MFS1/' "$MAN" | grep -v '^# added for Figure 5' \
  > "$MAN.tmp" && mv "$MAN.tmp" "$MAN"

echo "  inputs: $(find "$DEST/input_data" -type f | wc -l | tr -d ' ') files, \
$(du -sh "$DEST/input_data" | cut -f1)"

# --- the frozen references to regenerate towards ------------------------
rsync -aL --exclude '.DS_Store' \
  "$REPO/_release_final/zenodo/source_data/" "$DEST/reference/figure_source_data/"
mkdir -p "$DEST/reference/tables"
echo "  reference: figure source data from the Zenodo archive"
echo "             put the 16 frozen supplementary tables in reference/tables/"

# --- anything still symlinked is a bug ----------------------------------
n=$(find "$DEST" -type l | wc -l | tr -d ' ')
if [ "$n" != "0" ]; then
  echo "  WARNING: $n symlink(s) survived:"; find "$DEST" -type l
else
  echo "  no symlinks: every file is real"
fi

echo
echo "next: cd $DEST/local && snakemake --list --use-conda --cores 1"
echo "      tar with -h so the archive holds real files, not links:"
echo "        tar -czhvf allAboard_LINEs_full_pipeline.tar.gz -C $(dirname "$DEST") $(basename "$DEST")"
