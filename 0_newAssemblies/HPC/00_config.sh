#!/bin/bash
# =============================================================================
# Assembly pipeline (FINAL) - shared settings. Sourced by every step.
# Reproduces the assemblies used as references for the experimental evolution:
#   merged HiFi reads -> hifiasm -> RagTag (strain reference) -> placed chromosomes only
# Raw data are READ ONLY (GDC shared work); everything is written under $WORK (scratch).
# =============================================================================
RAW_ROOT="/cluster/work/gdc/shared/p958/0_raw_data/4_PacBio"                   # BMK deliveries (tar archives)
REF_DIR="/cluster/work/gdc/shared/p958/0_raw_data/2_RNAseq/2_reference_genomes/assemblies"
MITO_REF="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/mito/IPO323_mito.fa"
USED_DIR="/cluster/work/gdc/shared/p958/10_post_evol_assemblies"               # assemblies used downstream (for 07)
PIPE_DIR="/cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL"
WORK="/cluster/scratch/iglavinchesk/3_PacBio/assembly_FINAL"
SAMPLES_TSV="${PIPE_DIR}/samples.tsv"            # sample  strain  reference  used_assembly
ARCHIVES_TSV="${PIPE_DIR}/sample_archives.tsv"   # sample  archive (one line per tar; several lines per sample allowed)
EXTRA_TSV="${PIPE_DIR}/extra_chromosomes.tsv"    # sample  contig  new_name  (contigs kept although not placed)

HIFIASM_MODULE="hifiasm/0.25.0"
RAGTAG_MODULE="ragtag/2.1.0"
COMPLEASM_MODULE="compleasm/0.2.7"
COMPLEASM_LINEAGE="pezizomycotina_odb10"
export COMPLEASM_DB="/cluster/scratch/iglavinchesk/3_PacBio/compleasm_db"

mkdir -p "$WORK"/{logs,00_reads,01_hifiasm,02_ragtag,03_final,04_compare,05_compleasm,refs}

gdc_modules() {                      # GDC software stack; avoid personal library leakage
    module purge 2>/dev/null || true
    unset LD_LIBRARY_PATH
    source /cluster/project/gdc/shared/stack/GDCstack.sh
    module load "$@"
}

sample_field() {                     # sample_field <array index (0-based)> <column 1-4>
    awk -F'\t' -v i="$1" -v c="$2" '!/^#/ && NF {n++; if (n == i + 1) {print $c; exit}}' "$SAMPLES_TSV"
}
n_samples() { awk -F'\t' '!/^#/ && NF' "$SAMPLES_TSV" | wc -l; }
