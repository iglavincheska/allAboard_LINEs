#!/bin/bash
# =============================================================================
# Variant pipeline (FINAL) - shared settings. Sourced by every step.
# All lines of a strain (WT ancestor, dim2 parent, 18 C evolved lines/single colonies) are mapped
# to the WT-ancestor assembly of the strain:
#   CCS BAM -> pbmm2 -> 5mC (pb-CpG-tools) | SNPs (GATK, joint per strain) | SVs (pbsv, joint per strain)
# Raw data and assemblies in GDC shared work are READ ONLY: copied to $WORK (scratch) before use.
# =============================================================================
RAW_ROOT="/cluster/work/gdc/shared/p958/6_postEvol_PacBio_analyses/1_postevol_analyses/0_raw_data"   # <sample>_clean.tar (renamed BMK archives)
MD5_FILE="${RAW_ROOT}/data_md5.renamed.txt"                          # checksums of the archives (copy verified in step 02)
MITO_REF="/cluster/work/gdc/shared/p958/evolution_assemblies_wip/2_RNAseq/2_reference_genomes/mito/IPO323_mito.fa"   # [CHECK]
PIPE_DIR="/cluster/scratch/iglavinchesk/PacBio_pipeline_v2"
WORK="/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results"
SAMPLES_TSV="${PIPE_DIR}/samples.tsv"     # sample_id  strain  genotype  is_parent  raw_tar (name of the renamed copy; informative)
ARCHIVES_TSV="${PIPE_DIR}/sample_archives.tsv"   # sample_id  archive path under RAW_ROOT (one line per tar; several per sample allowed)
STRAINS_TSV="${PIPE_DIR}/strains.tsv"     # strain  wt_ancestor_assembly
EXCL_DIR="${PIPE_DIR}/exclude_regions"    # <strain>.bed: regions removed from SNP/SV calls (mito chimeras)

SAMTOOLS_MODULE="samtools/1.22.1"
BCFTOOLS_MODULE="bcftools/1.22"
GATK_MODULE="gatk/4.6.1.0"
CONDA_ACTIVATE="/cluster/home/iglavinchesk/miniconda/bin/activate"   # env with pbmm2, pbsv, pb-CpG-tools
CONDA_ENV="vp_pacbio"                                                # created by 00_install_env.sh

# thresholds
MAX_N_FRACTION=0.5          # reference check: stop if a chromosome is > 50 % N (IR0126B chr22)
SNP_MIN_GQ=20; SNP_MIN_DP=15
SNP_MAX_DEPTH_X=2.5         # all callers: sites/genotypes deeper than this x the sample's mean nuclear depth are removed
#                             (collapsed repeats, duplicated segments -> paralogous differences, not mutations)
# second caller (single colonies, parents): Clair3, haploid mode, HiFi model
CLAIR3_ENV="vp_clair3"      # created by 00_install_env.sh
CLAIR3_MODEL="hifi"         # model directory in $CONDA_PREFIX/bin/models/ ("hifi" = Sequel II, "hifi_revio" = Revio) [CHECK chemistry]
CLAIR3_MODE="--haploid_precise"

CLAIRS_VERSION="v0.5.1"
CLAIRS_ENV="vp_clairs"
CLAIRS_DIR="/cluster/scratch/iglavinchesk/software/ClairS_${CLAIRS_VERSION}"   # cloned repository (run_clairs)
CLAIRS_PLATFORM="auto"      # auto: from the read names (m84... Revio -> hifi_revio_ssrs; m64/m54... Sequel II -> hifi_sequel2)
CLAIRS_MIN_AF=0.05          # ClairS --snv_min_af (its default); compared with the AF calls at the AF thresholds above


# allele-frequency calls from read counts (bcftools mpileup; all samples of a strain jointly)

AF_MIN_MAPQ=20; AF_MIN_BASEQ=20
AF_MIN_ALT=4                # alt reads in the evolved sample
AF_MIN_AF_POP=0.10          # T27 populations: alt allele frequency >= this
AF_MIN_AF_SC=0.80           # single colonies (one genome): near-fixed
AF_MIN_DP=15                # depth in the evolved sample and in the parent
AF_PARENT_MAX_ALT=-1        # parent: at most this many alt reads; -1 = no limit (step 06h; parental evidence judged by Mutect2 normal_artifact)
AF_BOTH_STRANDS=0           # 1: >= 1 alt read on each strand required (step 06h); 0: not required (HiFi reads are two-strand consensus)
CLAIR3_MIN_AF=0.7           # Clair3 calls of single colonies: AF in the read counts >= this (duplicated copies ~0.5)
SHARE_MIN_ALT=2             # sharing classes: another evolved sample "carries" a site if it has >= this many alt reads
te_bed_of() { echo "$PIPE_DIR/annot/$1_WT.TEs.bed"; }   # Earl Grey TEs of the WT ancestor (in_TE flag of new SNPs, step 06b)
# GATK for mixed samples (populations), compared side by side (steps 05c/06g, 05d, 06h):
#   HaplotypeCaller with ploidy GATK_POOL_PLOIDY (sample treated as a pool of that many genomes; alleles >= ~1/ploidy)
#   Mutect2, evolved sample ("tumor") vs parent of the same genotype ("normal"); allele fraction modelled continuously
# For both, frequencies and the evolved/parent criteria come from the read counts (step 06b mpileup).
GATK_POOL_PLOIDY=10
# SNP-calling BAMs (step 03b; used by 06b read counts, 05c, 05d, 06f): primary, MAPQ >= AF_MIN_MAPQ, not split (SA),
# total clipping <= SNPBAM_MAX_CLIP bp, NM <= SNPBAM_MAX_DIV x aligned length
SNPBAM_MAX_CLIP=50
SNPBAM_MAX_DIV=0.01
snp_bam_of() { echo "$WORK/02_align/$1.snp.bam"; }
mpileup_of() { echo "$WORK/04_SNPs/af/$1.snpbam.mpileup.vcf.gz"; }   # read counts on the SNP-calling BAMs (step 06b)
SV_MIN_SIZE=50; SV_PARENT_MIN_DP=5
# decontamination (step 02b; stringent competitive mapping, see scripts/decontam_assign.py)
DECONTAM_GROUPS="IR0126B:dim2"   # strain:genotype groups that are cleaned (IR0126B -dim2 parent + T27 populations)
DECONTAM_SKIP="_SC"              # ... except samples whose id contains this (single colonies); all others skip 02b
DECONTAM_CONTAM="IPO323"         # contaminant = WT-ancestor reference of this strain (built in step 01)
DECONTAM_MIN_MAPQ=20; DECONTAM_MARGIN=10   # keep only if IPO323 penalty - own penalty >= 10
CPG_MODSITES="reference"    # 'reference': CpGs of the reference only (same sites in all lines); tool default 'denovo'

mkdir -p "$WORK"/{logs,refs,01_ccs,02_align,03_5mC,04_SNPs/gvcf,04_SNPs/clair3,04_SNPs/gvcf_p10,04_SNPs/mutect2,04_SNPs/compare,04_SNPs/read_check,04_SNPs/af,05_SVs/svsig,05_SVs/per_sample}

gdc_modules() {                      # GDC software stack; avoid personal library leakage
    module purge 2>/dev/null || true
    unset LD_LIBRARY_PATH
    source /cluster/project/gdc/shared/stack/GDCstack.sh
    [[ $# -gt 0 ]] && module load "$@"
    return 0
}
pb_env() { set +u; source "$CONDA_ACTIVATE" "$CONDA_ENV"; set -u; }   # pbmm2 / pbsv / aligned_bam_to_cpg_scores
clair3_env() { set +u; source "$CONDA_ACTIVATE" "$CLAIR3_ENV"; set -u; }
clairs_env() { set +u; source "$CONDA_ACTIVATE" "$CLAIRS_ENV"; set -u; }

sample_type() { case "$1" in *-PB|*_parent|6_3D7+dim2_c13) echo parent;; *_SC*) echo SC;; *) echo pop;; esac; }

rows() { awk -F'\t' '!/^#/ && NF' "$1"; }
sample_field() { awk -F'\t' -v i="$1" -v c="$2" '!/^#/ && NF {n++; if (n == i + 1) print $c}' "$SAMPLES_TSV"; }  # <0-based idx> <col>
strain_field() { awk -F'\t' -v i="$1" -v c="$2" '!/^#/ && NF {n++; if (n == i + 1) print $c}' "$STRAINS_TSV"; }
strain_samples() { rows "$SAMPLES_TSV" | awk -F'\t' -v s="$1" '$2 == s {print $1}'; }
ref_of() { echo "$WORK/refs/$1.WT_ancestor.mt.fa"; }        # WT ancestor + decoy mt
is_decontam() { [[ " $DECONTAM_GROUPS " == *" $1:$2 "* && "$3" != *"$DECONTAM_SKIP"* ]]; }   # is_decontam <strain> <genotype> <sample>
decontam_indices() { rows "$SAMPLES_TSV" | awk -F'\t' -v g=" $DECONTAM_GROUPS " -v x="$DECONTAM_SKIP" \
    'index(g, " " $2 ":" $3 " ") && !index($1, x) {printf "%s%d", (n++ ? "," : ""), NR-1}'; }
ccs_for() {                                                     # input BAM of step 03: decontaminated or merged CCS
    if is_decontam "$(sample_field "$1" 2)" "$(sample_field "$1" 3)" "$(sample_field "$1" 1)"; then echo "$WORK/01_ccs/$(sample_field "$1" 1).final.bam"
    else echo "$WORK/01_ccs/$(sample_field "$1" 1).ccs.bam"; fi
}
excl_of() { echo "$WORK/refs/$1.exclude.bed"; }              # mt + mito chimeras
n_samples() { rows "$SAMPLES_TSV" | wc -l; }
n_strains() { rows "$STRAINS_TSV" | wc -l; }
