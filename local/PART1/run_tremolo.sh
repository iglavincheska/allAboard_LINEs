#!/usr/bin/env bash
# TrEMOLO (OUTSIDER mode) on every PacBio HiFi sample used by the TE merge pipeline (18 C; parents + evolved).
# One TrEMOLO run per sample, all samples against the WT-parent assembly of their strain, i.e. the reference of 
# the pbsv calls (PacBio pipeline v2).
#
# TrEMOLO: fork github.com/iglavincheska/TrEMOLO, commit cb46ee0
# Output per sample: $OUT_DIR/<sample>.ccs.merged/{TE_INFOS.bed, LIST_HEADER_DB_TE.csv, ...}
#   -> read by te_merge_pipeline (config/samples_v3.tsv, column tremolo_dir).
#
# Usage:
#   bash run_tremolo.sh                      all 36 samples (skips samples whose TE_INFOS.bed already exists)
#   bash run_tremolo.sh 1_IPO323-WT_18C_T27_R1 5_3D7-WT_parent      only these samples
# Settings (environment variables; defaults = the paths used for the paper runs):
#   TREMOLO_DIR  TrEMOLO checkout (cloned at TREMOLO_COMMIT if missing)   default ~/packages/TrEMOLO
#   FASTQ_DIR    <sample>.ccs.merged.fastq.gz                             default ~/WP2/data/09_PacBio/00_merged_fastq
#   REF_DIR      <strain>_WT_parent.clean.fasta (same assemblies as pbsv)  default ~/WP2/data/09_PacBio/parent_assemblies
#   TE_DB        TE library                                               default ~/WP2/data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta
#   OUT_DIR      output root                                              default $TREMOLO_DIR/results
#   CONDA_ENV    env with snakemake + TrEMOLO dependencies                default tremolo_test
#   THREADS      default 8
#   FORCE=1      rerun samples that already have a TE_INFOS.bed
set -euo pipefail

TREMOLO_REPO="https://github.com/iglavincheska/TrEMOLO.git"
TREMOLO_COMMIT="cb46ee0"
TREMOLO_DIR="${TREMOLO_DIR:-$HOME/packages/TrEMOLO}"
FASTQ_DIR="${FASTQ_DIR:-$HOME/WP2/data/09_PacBio/00_merged_fastq}"
REF_DIR="${REF_DIR:-$HOME/WP2/data/09_PacBio/parent_assemblies}"
TE_DB="${TE_DB:-$HOME/WP2/data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta}"
OUT_DIR="${OUT_DIR:-$TREMOLO_DIR/results}"
CONDA_ENV="${CONDA_ENV:-tremolo_test}"
THREADS="${THREADS:-8}"

SAMPLES_ALL=(
  1-IPO323-WT-PB 1_IPO323-WT_18C_R1_SC4 1_IPO323-WT_18C_R2_SC1 1_IPO323-WT_18C_R3_SC2
  1_IPO323-WT_18C_T27_R1 1_IPO323-WT_18C_T27_R2 1_IPO323-WT_18C_T27_R3
  2-IPO323+dim2-PB 2_IPO323_+dim2_18C_R1_SC3 2_IPO323_+dim2_18C_R2_SC1 2_IPO323_+dim2_18C_T27_R1 2_IPO323_+dim2_18C_T27_R3
  3-IR0126B-WT-PB 3_IR0126B-WT_18C_R1_SC1 3_IR0126B-WT_18C_R2_SC2 3_IR0126B-WT_18C_R3_SC1
  3_IR0126B-WT_18C_T27_R1 3_IR0126B-WT_18C_T27_R2 3_IR0126B-WT_18C_T27_R3
  4-IR0126B-dim2-PB 4_IR0126B_-dim2_18C_R2_SC3 4_IR0126B_-dim2_18C_R3_SC1 4_IR0126B_-dim2_18C_T27_R2 4_IR0126B_-dim2_18C_T27_R3
  5_3D7-WT_parent 5_3D7-WT_18C_T27_R2 5_3D7-WT_18C_T27_R3
  6_3D7+dim2_c13 6_3D7_+dim2_c13_18C_T27_R2 6_3D7_+dim2_c13_18C_T27_R3
  9_IR0148B-WT_parent 9_IR0148B-WT_18C_T27_R1 9_IR0148B-WT_18C_T27_R3
  10_IR0148B-dim2_c219_parent 10_IR0148B_-dim2_c219_18C_T27_R1 10_IR0148B_-dim2_c219_18C_T27_R2
)
if [[ $# -gt 0 ]]; then SAMPLES=("$@"); else SAMPLES=("${SAMPLES_ALL[@]}"); fi

die() { echo "ERROR: $*" >&2; exit 1; }

# --- TrEMOLO checkout at the pinned commit
if [[ ! -d "$TREMOLO_DIR/.git" ]]; then
  git clone "$TREMOLO_REPO" "$TREMOLO_DIR"
fi
have=$(git -C "$TREMOLO_DIR" rev-parse --short HEAD)
if [[ "$(git -C "$TREMOLO_DIR" rev-parse HEAD)" != "$(git -C "$TREMOLO_DIR" rev-parse "$TREMOLO_COMMIT" 2>/dev/null || echo x)" ]]; then
  die "TrEMOLO checkout is at $have, expected $TREMOLO_COMMIT (git -C $TREMOLO_DIR checkout $TREMOLO_COMMIT)"
fi
git -C "$TREMOLO_DIR" diff --quiet -- rules.snk run.snk || die "uncommitted changes in $TREMOLO_DIR/rules.snk or run.snk"

[[ -s "$TE_DB" ]] || die "TE library not found: $TE_DB"
command -v conda >/dev/null || die "conda not on PATH"
conda run -n "$CONDA_ENV" snakemake --version >/dev/null 2>&1 || die "snakemake not found in conda env $CONDA_ENV"

reference_for() {   # every sample -> WT-parent assembly of its strain
  case "$1" in
    *IPO323*)  echo "$REF_DIR/IPO323_WT_parent.clean.fasta" ;;
    *IR0126B*) echo "$REF_DIR/IR0126B_WT_parent.clean.fasta" ;;
    *IR0148B*) echo "$REF_DIR/IR0148B_WT_parent.clean.fasta" ;;
    *3D7*)     echo "$REF_DIR/3D7_WT_parent.clean.fasta" ;;
    *) die "cannot infer strain for $1" ;;
  esac
}

CONF_DIR="$OUT_DIR/configs"; mkdir -p "$CONF_DIR"
for s in "${SAMPLES[@]}"; do
  fq="$FASTQ_DIR/$s.ccs.merged.fastq.gz"
  ref=$(reference_for "$s")
  work="$OUT_DIR/$s.ccs.merged"
  [[ -s "$fq" ]]  || die "FASTQ not found: $fq"
  [[ -s "$ref" ]] || die "reference not found: $ref"
  if [[ -s "$work/TE_INFOS.bed" && "${FORCE:-0}" != 1 ]]; then
    echo "== $s: TE_INFOS.bed exists, skipped (FORCE=1 to rerun)"; continue
  fi
  conf="$CONF_DIR/$s.yaml"
  cat > "$conf" <<YAML
DATA:
    GENOME: "$ref"
    SAMPLE: "$fq"
    WORK_DIRECTORY: "$work"
    TE_DB: "$TE_DB"
CHOICE:
    PIPELINE:
        OUTSIDER_VARIANT: True
        INSIDER_VARIANT: False
        REPORT: False
    OUTSIDER_VARIANT:
        CALL_SV: "sniffles"
        INTEGRATE_TE_TO_GENOME: False
        CLIPPED_READS: False
    INSIDER_VARIANT:
        DETECT_ALL_TE: False
    INTERMEDIATE_FILE: True
PARAMS:
    THREADS: $THREADS
    OUTSIDER_VARIANT:
        MINIMAP2:
            PRESET_OPTION: 'map-hifi'
            OPTION: '-z 400 -A 2 --secondary=no'
        SAMTOOLS_VIEW:
            PRESET_OPTION: '-q 10 -F 0x804'
        SAMTOOLS_SORT:
            PRESET_OPTION: ''
        SAMTOOLS_CALLMD:
            PRESET_OPTION: ''
        TSD:
            SIZE_FLANK: 20
        TE_DETECTION:
            CHROM_KEEP: "."
            GET_SEQ_REPORT_OPTION: "-m 30"
            TIME_LIMIT: 0
        PARS_BLN_OPTION: "--min-size-percent 80 --min-pident 80 -k 'INS|DEL'"
        SNIFFLES_OPTION: "--minsupport 1 --output-rnames"
        MIN_FREQ: 0
        MIN_RS: 1
    INSIDER_VARIANT:
        PARS_BLN_OPTION: "--min-size-percent 80 --min-pident 80"
        MINIMAP2:
            PRESET_OPTION: 'asm5'
            OPTION: '--cs'
YAML
  echo "== $s  (reference $(basename "$ref"))"
  ( cd "$TREMOLO_DIR" && conda run --no-capture-output -n "$CONDA_ENV" \
      snakemake --snakefile "$TREMOLO_DIR/run.snk" --configfile "$conf" --rerun-incomplete -j "$THREADS" )
  [[ -s "$work/TE_INFOS.bed" ]] || die "$s: no TE_INFOS.bed written"
  ncol=$(head -1 "$work/TE_INFOS.bed" | awk -F'\t' '{print NF}')
  [[ "$ncol" == 16 ]] || die "$s: TE_INFOS.bed has $ncol columns, expected 16 (incl. RS) - wrong TrEMOLO version?"
done
echo "Done. Results in $OUT_DIR"
