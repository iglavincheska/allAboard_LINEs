#!/usr/bin/env bash
# ============================================================================
# ChIP-seq pipeline v2 (IPO323 post-evolution; BMK delivery BMK_DATA_20260521145910_1)
#   BMK fastq (copied to scratch) -> Trimmomatic -> bowtie2 (best alignment) -> Picard dedup
#   -> two BAM sets from the SAME alignment:
#        unique : both mates MAPQ >= 30   -> peaks, DiffBind, genes / insertion flanks
#        all    : every mapped pair (multimappers at one random best locus) -> TE-family / TE-body coverage
#   -> bigwigs (RPGC, log2 ChIP/input) -> MACS2 -> peak sets -> DiffBind (offsets) -> QC
# Two mapping modes: 2wtParent (all lines on the IPO323 WT ancestor) and 2own (each line on its own
# assembly; WT-ancestor samples are identical in both modes and are only processed once).
# Sourced by every step. Fill EDIT_ME before the first run.
# ============================================================================

# --- locations (raw data read-only in work; everything else in scratch) -------
BMK_DIR=/cluster/work/gdc/shared/p958/9_postEvol_chipseq/0_raw_data/BMK_DATA_20260521145910_1/Data
PROJECT=/cluster/scratch/iglavinchesk/9_ChIPseq_pipeline_v2
SCRIPTS=${PROJECT}/1_scripts                      # copy this folder here
OUT=${PROJECT}/pipeline_v2
LOG_DIR=${OUT}/logs
REF_IN=${PROJECT}/0_ref_inputs                    # genome FASTAs (see genomes.tsv / README)
SAMPLES_TSV=${SCRIPTS}/samples.tsv                # sample  bmk_id  line  mark  rep  client_id
GENOMES_TSV=${SCRIPTS}/genomes.tsv                # line  fasta

# --- software ------------------------------------------------------------------
MOD_ALIGN="stack/2024-06 gcc/12.2.0 samtools bowtie2/2.5.1-u2j3omo"   # as in the original run
MOD_TRIM="stack/2024-06 gcc/12.2.0 trimmomatic/0.39"
MOD_PICARD="stack/2024-06 gcc/12.2.0 samtools picard/2.26.2"
CHIP_ENV=/cluster/scratch/iglavinchesk/conda_envs/chip_tools      # MACS2 2.2.9.1, deepTools 3.5.5, bedtools, samtools
DIFFBIND_ENV=/cluster/scratch/iglavinchesk/conda_envs/diffbind    # R + DiffBind   (both installed by run_all.sh)
if [[ -z "${CONDA_SH:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then CONDA_SH="$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh"
  else CONDA_SH=/cluster/scratch/iglavinchesk/.conda/etc/profile.d/conda.sh; fi
fi
use_env() { module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"; conda activate "$1"; }

# --- parameters (original run unless noted) --------------------------------------
ADAPTERS=${SCRIPTS}/TruSeq3-PE.fa                 # = Trimmomatic's TruSeq3-PE.fa, shipped with this folder
TRIM_ARGS="ILLUMINACLIP:${ADAPTERS}:2:30:10 LEADING:5 TRAILING:5 SLIDINGWINDOW:4:20 AVGQUAL:20 MINLEN:30"
BT2_ARGS="--no-mixed --no-discordant --no-unal"    # default best-alignment search (NOT -k 1 as originally)
MAPQ=30                                           # both mates, for the 'unique' set
BIN=10; EXTEND=150; SMOOTH=150                    # bamCoverage (original)
PSEUDO=0.05                                       # bigwigCompare pseudocount, log2(ChIP/input)
NARROW_Q=0.05; BROAD_CUTOFF=0.1                   # MACS2: narrow H3K4me2, broad H3K9me3/H3K27me3
UNION_GAP_NARROW=500; UNION_GAP_BROAD=1000        # bedtools merge -d for the DiffBind feature sets
FDR_TH=0.05; LOG2FOLD_TH=1.5                      # DiffBind significance (Fold is log2)
QC_BIN=5000                                       # multiBamSummary bin size for replicate QC
KINDS=(unique all)
# max. tasks of one array running at the same time (SLURM "%N"); keeps I/O-heavy steps from flooding scratch/work
declare -A ARRAY_LIMIT=( [01_copy_raw.sh]=5 [02_prepare_refs.sh]=4 [03_trim.sh]=10 [04_map.sh]=10 [05_dedup.sh]=8
                         [06_bigwig.sh]=10 [07_log2ratio.sh]=12 [08_macs2.sh]=12 [10_diffbind.sh]=6 )

MODES=(2wtParent 2own)
MARKS=(H3K4me2 H3K9me3 H3K27me3)
CONTRASTS=(WT dim2)                               # WT: WT_parent vs WT_18C_R3_SC2 ; dim2: dim2_parent vs dim2_18C_R2_SC1
REF_PARENT=IPO323_WT_parent

# --- helpers -------------------------------------------------------------------------
col()    { awk -F'\t' -v s="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} $1==s{print $k}' "${SAMPLES_TSV}"; }   # col <sample> <column name>
mapfile -t SAMPLES < <(awk -F'\t' 'NR>1 && $1!=""{print $1}' "${SAMPLES_TSV}")
mapfile -t CHIPS   < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="mark") m=i; next} $m!="input"{print $1}' "${SAMPLES_TSV}")
mapfile -t LINES   < <(awk -F'\t' 'NR>1{print $1}' "${GENOMES_TSV}")
sample_line()  { col "$1" line; }
sample_mark()  { col "$1" mark; }
genome_fasta() { local f; f=$(awk -F'\t' -v l="$1" '$1==l{print $2}' "${GENOMES_TSV}"); eval echo "$f"; }
ref_line()     { [[ "$2" == "2wtParent" ]] && echo "${REF_PARENT}" || echo "$1"; }   # ref_line <line> <mode>
ref_dir()      { echo "${OUT}/0_ref/$1"; }
egs()          { cat "$(ref_dir "$1")/effective_genome_size.txt"; }
input_of()     { echo "$(sample_line "$1")_input"; }
contrast_lines(){ case "$1" in WT) echo "IPO323_WT_parent IPO323_WT_18C_R3_SC2";; dim2) echo "IPO323_dim2_parent IPO323_dim2_18C_R2_SC1";; esac; }
# WT-ancestor samples are identical in both modes: 2own reads them from 2wtParent
src_mode()     { [[ "$1" == "2own" && "$(sample_line "$2")" == "${REF_PARENT}" ]] && echo 2wtParent || echo "$1"; }
pick() {  # pick <1-based index> <array-name> -> MODE, ITEM (index runs over MODES x items)
  local -n arr="$2"; local n=${#arr[@]} i=$(( $1 - 1 ))
  (( i >= 0 && i < n * ${#MODES[@]} )) || { echo "ERROR: index $1 out of range 1-$(( n * ${#MODES[@]} ))" >&2; exit 1; }
  MODE=${MODES[$(( i / n ))]}; ITEM=${arr[$(( i % n ))]}
}
pick1() { local -n arr="$2"; local i=$(( $1 - 1 )); (( i >= 0 && i < ${#arr[@]} )) || { echo "index $1 out of range" >&2; exit 1; }; ITEM=${arr[$i]}; }
need() { for f in "$@"; do [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done; }
mark_done() { mkdir -p "$(dirname "$1")"; date > "$1"; }

# --- file names + completion checks (marker written last + key outputs present) ------
bam_raw()   { echo "${OUT}/$1/2_bam/$2.raw.bam"; }                       # <mode> <sample>
bam_dedup() { echo "${OUT}/$(src_mode "$1" "$3")/3_dedup/$3.$2.bam"; }   # <mode> <kind> <sample>
bw_cov()    { echo "${OUT}/$(src_mode "$1" "$3")/4_bigwig/$3.$2.1x.bw"; }
bw_ratio()  { echo "${OUT}/$(src_mode "$1" "$3")/4_bigwig/$3.$2.log2ratio.bw"; }
done_copy()  { [[ -e "${OUT}/0_raw/$1.done" && -s "${OUT}/0_raw/$1_1.fq.gz" && -s "${OUT}/0_raw/$1_2.fq.gz" ]]; }
done_ref()   { local d; d=$(ref_dir "$1"); [[ -e "$d/.done" && -s "$d/chrom.sizes" && ( -s "$d/genome.1.bt2" || -s "$d/genome.1.bt2l" ) ]]; }
done_trim()  { local t=${OUT}/1_trim; [[ -e "$t/$1.done" && -s "$t/$1_1.trimmed.fq.gz" && -s "$t/$1_2.trimmed.fq.gz" ]]; }
done_map()   { local m; m=$(src_mode "$1" "$2"); [[ -e "${OUT}/$m/2_bam/$2.done" && -s "$(bam_raw "$m" "$2")" ]]; }
done_dedup() { local m; m=$(src_mode "$1" "$2"); [[ -e "${OUT}/$m/3_dedup/$2.done" && -s "$(bam_dedup "$1" unique "$2").bai" && -s "$(bam_dedup "$1" all "$2").bai" ]]; }
done_bw()    { local m; m=$(src_mode "$1" "$2"); [[ -e "${OUT}/$m/4_bigwig/$2.cov.done" && -s "$(bw_cov "$1" unique "$2")" && -s "$(bw_cov "$1" all "$2")" ]]; }
done_ratio() { local m; m=$(src_mode "$1" "$2"); [[ -e "${OUT}/$m/4_bigwig/$2.ratio.done" && -s "$(bw_ratio "$1" unique "$2")" && -s "$(bw_ratio "$1" all "$2")" ]]; }
macs_dir()   { echo "${OUT}/$(src_mode "$1" "$2")/5_macs2/$(sample_mark "$2")/$(sample_line "$2")"; }   # <mode> <chip sample>
peak_file()  { local e=broadPeak; [[ "$(sample_mark "$2")" == "H3K4me2" ]] && e=narrowPeak; echo "$(macs_dir "$1" "$2")/$2_peaks.$e"; }
done_macs()  { [[ -e "$(macs_dir "$1" "$2")/$2.done" && -e "$(peak_file "$1" "$2")" ]]; }
done_peaks() { [[ -e "${OUT}/peaksets.done" ]]; }
done_db()    { [[ -e "${OUT}/2wtParent/7_diffbind/$2_$1.done" ]]; }                 # <contrast> <mark>
done_qc()    { [[ -e "${OUT}/qc/.done" && -s "${OUT}/qc/read_table.tsv" ]]; }
mkdir -p "${LOG_DIR}"
