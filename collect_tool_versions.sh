#!/usr/bin/env bash
# Euler (login node): versions of every tool used by the four HPC pipelines, loaded the way each pipeline loads them
# (GDC/ETH modules from the pipeline configs, the pipelines' conda envs). Read-only: nothing in the pipelines changes.
# Output: /cluster/scratch/iglavinchesk/tool_versions/
#   tool_versions.tsv          pipeline  tool  version  source (module / conda env)  used in
#   conda/<env>.txt            full 'conda list' of each env (exact builds, for the Methods / Zenodo)
#   envs/<env>.yml             conda env export --no-builds (exact versions, linux-64)
#   envs/<env>.min.yml         conda env export --from-history (explicitly installed packages only; portable)
#                              recreate: conda env create -f envs/<env>.yml -p <prefix>   (fall back to .min.yml)
#   modules.txt                the module strings from the configs (module tools are not in the YAMLs)
# Usage: bash /cluster/scratch/iglavinchesk/collect_tool_versions.sh
# Then on the Mac:
#   rsync -av iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/tool_versions/ /Users/iglavinchesk/WP2/FINAL/HPC_pipelines/tool_versions/
set -uo pipefail
OUT=/cluster/scratch/iglavinchesk/tool_versions; mkdir -p "$OUT/conda" "$OUT/envs"
T="$OUT/tool_versions.tsv"; printf "pipeline\ttool\tversion\tsource\tused in\n" > "$T"
GDC=/cluster/project/gdc/shared/stack/GDCstack.sh
CONDA_BASE=$(conda info --base 2>/dev/null || echo /cluster/scratch/iglavinchesk/.conda)
PB_ACT=/cluster/home/iglavinchesk/miniconda/bin/activate                 # PacBio pipeline's conda (CONDA_ACTIVATE)
ENVS=/cluster/scratch/iglavinchesk/conda_envs

# pipeline configs (values read from them, not sourced: sourcing creates output folders)
CFG_RNA=/cluster/scratch/iglavinchesk/06_RNAseq/1_scripts/00_config.sh
CFG_PB=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/00_config.sh
CFG_CHIP=/cluster/scratch/iglavinchesk/9_ChIPseq_pipeline_v2/1_scripts/00_config.sh
CFG_ASM=/cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/00_config.sh
val() { local v; v=$(grep -E "^$2=" "$1" 2>/dev/null | head -1 | sed -E "s/^$2=//; s/[[:space:]]+#.*$//; s/^\"//; s/\"$//"); echo "${v:-$3}"; }
HIFIASM=$(val "$CFG_ASM" HIFIASM_MODULE hifiasm/0.25.0); RAGTAG=$(val "$CFG_ASM" RAGTAG_MODULE ragtag/2.1.0)
RNA_MODS=$(val "$CFG_RNA" MODULES "stack/2024-06 gcc/12.2.0 samtools/1.17 star/2.7.10b")
RNA_TRIM=$(val "$CFG_RNA" TRIM_MODULES "stack trimmomatic/0.39"); RNA_QC=$(val "$CFG_RNA" QC_MODULES "fastqc/0.12.1 multiqc/1")
RNA_FC=$(val "$CFG_RNA" FC_MODULES "subread/2.0.8")
TELOCAL=$(val "$CFG_RNA" TELOCAL_ENV $ENVS/telocal); TETR=$(val "$CFG_RNA" TETRANSCRIPTS_ENV $ENVS/tetranscripts); RENV=$(val "$CFG_RNA" R_ENV $ENVS/r_deseq2)
PB_SAM=$(val "$CFG_PB" SAMTOOLS_MODULE samtools/1.22.1); PB_BCF=$(val "$CFG_PB" BCFTOOLS_MODULE bcftools/1.22); PB_GATK=$(val "$CFG_PB" GATK_MODULE gatk/4.6.1.0)
PB_ENV=$(val "$CFG_PB" CONDA_ENV vp_pacbio); CL3_ENV=$(val "$CFG_PB" CLAIR3_ENV vp_clair3)
CH_ALIGN=$(val "$CFG_CHIP" MOD_ALIGN "stack/2024-06 gcc/12.2.0 samtools bowtie2/2.5.1-u2j3omo")
CH_TRIM=$(val "$CFG_CHIP" MOD_TRIM "stack/2024-06 gcc/12.2.0 trimmomatic/0.39"); CH_PIC=$(val "$CFG_CHIP" MOD_PICARD "stack/2024-06 gcc/12.2.0 samtools picard/2.26.2")
CH_ENV=$(val "$CFG_CHIP" CHIP_ENV $ENVS/chip_tools); DB_ENV=$(val "$CFG_CHIP" DIFFBIND_ENV $ENVS/diffbind)
{ echo "assemblies: $HIFIASM | $RAGTAG | GDC: seqkit minimap2 samtools"; echo "RNA-seq: $RNA_MODS | $RNA_TRIM | $RNA_QC | $RNA_FC"
  echo "PacBio: $PB_SAM | $PB_BCF | $PB_GATK"; echo "ChIP-seq: $CH_ALIGN | $CH_TRIM | $CH_PIC"
  echo "conda: $PB_ENV $CL3_ENV (PacBio, $PB_ACT) | $TELOCAL $TETR $RENV (RNA-seq) | $CH_ENV $DB_ENV (ChIP-seq)"; } > "$OUT/modules.txt"

# ver <pipeline> <tool> <source label> <used in> <setup> <command>   (login shell, so 'module' exists; first line kept)
ver() {
  local v; v=$(timeout 120 bash -lc "module purge >/dev/null 2>&1; unset LD_LIBRARY_PATH; $5 >/dev/null 2>&1; $6" 2>&1 \
    | grep -v -iE '^(warning|lmod|the following|  [0-9]+\)|$)' | head -1 | tr '\t' ' ' | sed 's/[[:space:]]\+$//')
  printf "%s\t%s\t%s\t%s\t%s\n" "$1" "$2" "${v:-NOT FOUND}" "$3" "$4" >> "$T"
  printf "  %-10s %-24s %s\n" "$1" "$2" "${v:-NOT FOUND}"
}
gdc() { echo "source $GDC; module load $*"; }
eth() { echo "module load $*"; }
rna() { echo "module load stack; source $GDC; module load $*"; }
cenv() { echo "source $CONDA_BASE/etc/profile.d/conda.sh; conda activate $1"; }
penv() { echo "set +u; source $PB_ACT $1"; }
# clist <name> <setup>: conda list + two env YAMLs (name set to <name>, machine-specific 'prefix:' line removed)
#   envs/<name>.yml      exact: all packages + versions incl. dependencies and pip packages (linux-64; may not solve elsewhere)
#   envs/<name>.min.yml  minimal: only the explicitly installed packages (portable recipe; dependencies re-solved;
#                        pip-installed packages, e.g. TElocal/TEtranscripts, are NOT in it - take them from <name>.yml)
clist() {
  local run="module purge >/dev/null 2>&1; unset LD_LIBRARY_PATH; $2 >/dev/null 2>&1"
  timeout 300 bash -lc "$run; conda list" > "$OUT/conda/$1.txt" 2>&1 \
    && echo "  conda list -> conda/$1.txt" || echo "  WARNING: conda list failed for $1"
  for m in full min; do
    local f="$OUT/envs/$1.yml" opt="--no-builds"; [[ $m == min ]] && { f="$OUT/envs/$1.min.yml"; opt="--from-history"; }
    if timeout 300 bash -lc "$run; conda env export $opt" 2>/dev/null | grep -v '^prefix:' | sed -E "1s/^name: .*/name: $1/" > "$f.tmp" \
       && grep -q '^dependencies:' "$f.tmp"; then mv "$f.tmp" "$f"; echo "  env export ($m) -> envs/$(basename "$f")"
    else rm -f "$f.tmp"; echo "  WARNING: conda env export ($m) failed for $1"; fi
  done
}
RV='for (p in commandArgs(TRUE)) cat(p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "missing", "| "); cat(R.version.string, "\n")'

echo "== assemblies"
ver assemblies hifiasm "module $HIFIASM" "03" "$(gdc $HIFIASM)" "hifiasm --version"
ver assemblies RagTag "module $RAGTAG" "04" "$(gdc $RAGTAG)" "ragtag.py --version"
ver assemblies minimap2 "GDC module (default)" "03b" "$(gdc minimap2)" "minimap2 --version"
ver assemblies samtools "GDC module (default)" "03b, 05" "$(gdc samtools)" "samtools --version | head -1"
ver assemblies seqkit "GDC module (default)" "02, 03b, 05" "$(gdc seqkit)" "seqkit version"

echo "== RNA-seq"
ver RNAseq Trimmomatic "$RNA_TRIM" "03" "$(rna $RNA_TRIM)" "trimmomatic -version 2>/dev/null || java -jar \$EBROOTTRIMMOMATIC/trimmomatic*.jar -version 2>/dev/null || module list 2>&1 | grep -o 'trimmomatic/[^ ]*'"
ver RNAseq FastQC "$RNA_QC" "03b" "$(rna $RNA_QC)" "fastqc --version"
ver RNAseq MultiQC "$RNA_QC" "07" "$(rna $RNA_QC)" "multiqc --version"
ver RNAseq STAR "$RNA_MODS" "04" "source $GDC; module load $RNA_MODS" "STAR --version"
ver RNAseq samtools "$RNA_MODS" "04" "source $GDC; module load $RNA_MODS" "samtools --version | head -1"
ver RNAseq featureCounts "$RNA_FC" "06c" "$(rna $RNA_FC)" "featureCounts -v 2>&1 | grep -i featurecounts"
ver RNAseq TElocal "conda $TELOCAL" "06" "$(cenv $TELOCAL)" "TElocal --version 2>&1 || pip show TElocal | grep -i '^version'"
ver RNAseq TEcount "conda $TETR" "06b" "$(cenv $TETR)" "TEcount --version 2>&1 || pip show TEtranscripts | grep -i '^version'"
ver RNAseq pysam "conda $TELOCAL" "08" "$(cenv $TELOCAL)" "python -c 'import pysam; print(\"pysam\", pysam.__version__)'"
ver RNAseq "R / DESeq2 (QC)" "conda $RENV" "09" "$(cenv $RENV)" "Rscript --no-environ -e '$RV' DESeq2 ggplot2 pheatmap ggrepel"
clist telocal "$(cenv $TELOCAL)"; clist tetranscripts "$(cenv $TETR)"; clist r_deseq2 "$(cenv $RENV)"

echo "== PacBio"
ver PacBio samtools "module $PB_SAM" "01-03, 09" "$(gdc $PB_SAM)" "samtools --version | head -1"
ver PacBio bcftools "module $PB_BCF" "05d, 06*, 07, 08" "$(gdc $PB_BCF)" "bcftools --version | head -1"
ver PacBio GATK "module $PB_GATK" "05, 05c, 05d, 06, 06g" "$(gdc $PB_GATK)" "gatk --version 2>&1 | grep -i 'GATK'"
ver PacBio pbmm2 "conda $PB_ENV" "01, 03" "$(penv $PB_ENV)" "pbmm2 --version | head -1"
ver PacBio pbsv "conda $PB_ENV" "07, 08" "$(penv $PB_ENV)" "pbsv --version | head -1"
ver PacBio pb-CpG-tools "conda $PB_ENV" "04" "$(penv $PB_ENV)" "aligned_bam_to_cpg_scores --version | head -1"
ver PacBio Clair3 "conda $CL3_ENV" "05b" "$(penv $CL3_ENV)" "run_clair3.sh --version"
ver PacBio pysam "conda $CL3_ENV" "02b, 03b, 06f" "$(penv $CL3_ENV)" "python -c 'import pysam; print(\"pysam\", pysam.__version__)'"
ver PacBio python "GDC stack" "02, 06b, 06h, 08, 09 (scripts/*.py)" "source $GDC" "python3 --version"
clist "$PB_ENV" "$(penv $PB_ENV)"; clist "$CL3_ENV" "$(penv $CL3_ENV)"

echo "== ChIP-seq"
ver ChIPseq Trimmomatic "$CH_TRIM" "03" "$(eth $CH_TRIM)" "trimmomatic -version 2>/dev/null || module list 2>&1 | grep -o 'trimmomatic/[^ ]*'"
ver ChIPseq Bowtie2 "$CH_ALIGN" "04" "$(eth $CH_ALIGN)" "bowtie2 --version | head -1"
ver ChIPseq samtools "$CH_ALIGN" "04, 05" "$(eth $CH_ALIGN)" "samtools --version | head -1"
ver ChIPseq "Picard MarkDuplicates" "$CH_PIC" "05" "$(eth $CH_PIC)" "picard MarkDuplicates --version 2>&1 | tail -1 || module list 2>&1 | grep -o 'picard/[^ ]*'"
ver ChIPseq MACS2 "conda $CH_ENV" "08" "$(cenv $CH_ENV)" "macs2 --version"
ver ChIPseq deepTools "conda $CH_ENV" "06, 07, 09, 11" "$(cenv $CH_ENV)" "bamCoverage --version"
ver ChIPseq bedtools "conda $CH_ENV" "09, 11" "$(cenv $CH_ENV)" "bedtools --version"
ver ChIPseq "samtools (env)" "conda $CH_ENV" "11" "$(cenv $CH_ENV)" "samtools --version | head -1"
ver ChIPseq "R / DiffBind" "conda $DB_ENV" "10" "$(cenv $DB_ENV)" "Rscript --no-environ -e '$RV' DiffBind DESeq2 edgeR csaw GenomicAlignments Rsamtools"
clist chip_tools "$(cenv $CH_ENV)"; clist diffbind "$(cenv $DB_ENV)"

echo; echo "wrote $T, $OUT/conda/, $OUT/envs/, $OUT/modules.txt"
# DiffBind/edgeR/csaw were added to the diffbind env later: check the minimal recipe pins them
for p in bioconductor-diffbind bioconductor-edger bioconductor-csaw; do
  grep -q "$p" "$OUT/envs/diffbind.min.yml" 2>/dev/null || echo "NOTE: $p not in envs/diffbind.min.yml - add it with its version from envs/diffbind.yml"
done
grep -c "NOT FOUND" "$T" | xargs -I{} echo "{} tool(s) NOT FOUND - see $T (check the module / env name)"
