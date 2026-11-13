#!/usr/bin/env bash
# ============================================================================
# RNA-seq pipeline v2 (BMK delivery BMK_DATA_20260928170146_1)
#   raw BMK fastq -> rename (symlinks) -> Trimmomatic -> STAR 2-pass -> TElocal (stranded reverse)
# Sourced by every step. Fill EDIT_ME before the first run.
# ============================================================================

# --- locations ------------------------------------------------------------------
# Raw data stay where BMK delivered them (shared work, READ ONLY - nothing is written there).
# Scripts, references and all outputs live in personal scratch.
# !! Scratch is purged (old files are deleted): copy 3_TElocal/, 2_STAR/*Log.final.out,
#    1_trimmomatic/*.log and strand_check.tsv to the Mac when the run is done (see README).
BMK_DIR=/cluster/work/gdc/shared/p958/10_postEvol_RNAseq/BMK_DATA_20260928170146_1/Data
PROJECT=/cluster/scratch/iglavinchesk/06_RNAseq
SCRIPTS=${PROJECT}/1_scripts/
OUT=${PROJECT}/pipeline_v2
LOG_DIR=${OUT}/logs
REF_IN=${PROJECT}/0_ref_inputs                    # rsync the assembly/annotation files here (see README)

SAMPLES_TSV=${SCRIPTS}/samples.tsv                # sample <TAB> bmk_id <TAB> ref   (made by 01, CHECK BY HAND)
REFS_TSV=${SCRIPTS}/refs.tsv                      # ref <TAB> fasta <TAB> gene_gtf <TAB> te_bed <TAB> te_gff

# --- software ----------------------------------------------------------------
# Original run: STAR 2.7.10b, samtools 1.17. Fill in the Euler module line you used.
MODULES="stack/2024-06  gcc/12.2.0 samtools/1.17 star/2.7.10b"                                 # e.g. "stack/2024-06 star/2.7.10b samtools/1.17"
TRIM_MODULES="stack trimmomatic/0.39"             # as in RNAreads_to_kallisto_counts.sh (GDC stack)
QC_MODULES="fastqc/0.12.1    multiqc/1"
GDC_STACK=/cluster/project/gdc/shared/stack/GDCstack.sh
TELOCAL_ENV=/cluster/scratch/iglavinchesk/conda_envs/telocal
# conda.sh of your conda installation (found automatically when conda is on PATH)
if [[ -z "${CONDA_SH:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then CONDA_SH="$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh"
  else CONDA_SH=/cluster/scratch/iglavinchesk/.conda/etc/profile.d/conda.sh; fi
fi
load_tools() { [[ "${MODULES}" != EDIT_ME ]] && source ${GDC_STACK}; module load ${MODULES}; true; }

# --- parameters --------------------------------------------------------------
READ_LEN=150
SA_NBASES=11            # STAR: min(14, log2(genome)/2 - 1); Z. tritici ~39-40 Mb -> 11
INTRON_MIN=20           # lifted IPO323/IR0126B models: median intron 57 bp, p99 300-600 bp, max ~3.1 kb
INTRON_MAX=5000
MATES_GAP_MAX=5000
MULTIMAP_MAX=100        # keep multimappers for TElocal EM (TEtranscripts/TElocal recommendation)
STRANDED=reverse        # dUTP library: read1 antisense. Verified 96.8% on IPO323_wt_18C_R1 (old data)
TE_ITER=100
# Trimmomatic settings taken from RNAreads_to_kallisto_counts.sh (adapters_novogene.fa ships with this folder;
# both sequences are the standard Illumina AGATCGGAAGAGC adapters, so they also fit BMK libraries)
ADAPTERS=${SCRIPTS}/adapters_novogene.fa
TRIM_ARGS="ILLUMINACLIP:${ADAPTERS}:2:28:10 LEADING:28 SLIDINGWINDOW:4:28 AVGQUAL:28 MINLEN:50"

# --- helpers -----------------------------------------------------------------
mapfile -t SAMPLES < <(awk -F'\t' 'NR>1 && $1!=""{print $1}' "${SAMPLES_TSV}" 2>/dev/null)
mapfile -t REFS    < <(awk -F'\t' 'NR>1 && $1!=""{print $1}' "${REFS_TSV}")
sfield() { awk -F'\t' -v s="$1" -v c="$2" '$1==s{print $c}' "${SAMPLES_TSV}"; }
rfield() { awk -F'\t' -v r="$1" -v c="$2" '$1==r{print $c}' "${REFS_TSV}"; }
sample_ref() { sfield "$1" 3; }
ref_dir()    { echo "${OUT}/0_ref/$1"; }
pick_sample(){ local i=$(( $1 - 1 )); (( i>=0 && i<${#SAMPLES[@]} )) || { echo "index $1 out of 1-${#SAMPLES[@]}" >&2; exit 1; }; SAMPLE=${SAMPLES[$i]}; }
need() { for f in "$@"; do [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done; }
mkdir -p "${LOG_DIR}"

# --- TEcount and sample-QC helpers --------------------------------------------
TETRANSCRIPTS_ENV=/cluster/scratch/iglavinchesk/conda_envs/tetranscripts
R_ENV=/cluster/scratch/iglavinchesk/conda_envs/r_deseq2
# Family-level TE GTF for TEtranscripts/TEcount, made from the same stranded
# copy set as the TElocal index.
te_family_gtf() { echo "$(ref_dir "$1")/$1.TE.stranded.family.gtf"; }
make_family_gtf() {
  local g x; g=$(ref_dir "$1")/$1.TE.stranded.locInd.gtf; x=$(te_family_gtf "$1")
  [[ -s "$g" ]] || return 0
  [[ -s "$x" && "$x" -nt "$g" ]] && return 0
  awk -F'\t' 'BEGIN{OFS="\t"} {match($9,/family_id "[^"]+"/); fam=substr($9,RSTART+11,RLENGTH-12)
       match($9,/gene_id "[^"]+"/); cp=substr($9,RSTART+9,RLENGTH-10)
       match($9,/class_id "[^"]+"/); cl=substr($9,RSTART+10,RLENGTH-11)
       $9="gene_id \"" fam "\"; transcript_id \"" cp "\"; family_id \"" fam "\"; class_id \"" cl "\";"; print}' "$g" > "$x.tmp" && mv "$x.tmp" "$x"
  echo "$x: $(cut -f9 "$x" | grep -o 'gene_id "[^"]*"' | sort -u | wc -l) families, $(wc -l < "$x") copies"
}

FC_MODULES="subread/2.0.8"
done_tet() { local o=${OUT}/4_TEcount/$(sample_ref "$1"); [[ -e "$o/$1.done" && -s "$o/$1.cntTable" ]]; }
done_fc() { local o=${OUT}/5_featureCounts/$(sample_ref "$1"); [[ -e "$o/$1.done" && -s "$o/$1.unique.txt" && -s "$o/$1.all.txt" ]]; }
done_sqc() { local o=${OUT}/qc/sample_qc; [[ -e "$o/.done" && -s "$o/pca_coordinates.tsv" ]]; }

# --- completion checks (used by run_all.sh to skip finished work and by each step to skip itself) ---
# a step counts as done only if its .done marker (written as the LAST command of the step) AND its
# key outputs exist - a half-written file from a killed job never counts as done
star_prefix() { echo "${OUT}/2_STAR/$(sample_ref "$1")/$1."; }
done_ref()   { local d; d=$(ref_dir "$1"); [[ -e "$d/.done" && -s "$d/STAR/SA" && -s "$d/$1.TE.stranded.locInd.gtf" && -s "$d/$1.genes.exons.gtf" ]]; }
done_copy()  { [[ -e "${OUT}/0_raw/$1.done" && -s "${OUT}/0_raw/$1_R1.fq.gz" && -s "${OUT}/0_raw/$1_R2.fq.gz" ]]; }
done_trim()  { local o=${OUT}/1_trimmomatic; [[ -e "$o/$1.done" && -s "$o/$1_R1_P.fq.gz" && -s "$o/$1_R2_P.fq.gz" ]]; }
done_fqc()   { [[ -e "${OUT}/qc/fastqc_raw/$1.done" && -e "${OUT}/qc/fastqc_trimmed/$1.done" ]]; }
done_star()  { local p; p=$(star_prefix "$1"); [[ -e "${p}done" && -s "${p}Aligned.unsorted.bam" && -s "${p}Log.final.out" ]]; }
done_tel()   { local o=${OUT}/3_TElocal/$(sample_ref "$1"); [[ -e "$o/$1.done" && -s "$o/$1.cntTable" ]]; }
mark_done()  { mkdir -p "$(dirname "$1")"; date > "$1"; }
mkdir -p "${LOG_DIR}"
