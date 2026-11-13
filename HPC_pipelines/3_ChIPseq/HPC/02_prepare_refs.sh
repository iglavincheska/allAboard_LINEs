#!/usr/bin/env bash
#SBATCH --job-name=chip02_refs
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
# array 1..4 genomes: genome copy (no symlink), faidx, chrom.sizes, effective genome size (non-N bases), bowtie2 index.
set -euo pipefail
source "${SCRIPTS}/00_config.sh"; pick1 "${SLURM_ARRAY_TASK_ID}" LINES; L=${ITEM}
done_ref "$L" && { echo "skip $L"; exit 0; }
module load ${MOD_ALIGN}
FA=$(genome_fasta "$L"); need "$FA"; D=$(ref_dir "$L"); mkdir -p "$D"
cp "$FA" "$D/genome.fa"; samtools faidx "$D/genome.fa"; cut -f1,2 "$D/genome.fa.fai" > "$D/chrom.sizes"
grep -v '^>' "$D/genome.fa" | tr -d '\nNn' | wc -c > "$D/effective_genome_size.txt"
bowtie2-build --threads "${SLURM_CPUS_PER_TASK}" "$D/genome.fa" "$D/genome" > "$D/bowtie2-build.log" 2>&1
bowtie2 --version | head -1 > "$D/bowtie2_version.txt"
echo "$L: $(wc -l < "$D/chrom.sizes") sequences, eGS=$(cat "$D/effective_genome_size.txt")"
mark_done "$D/.done"
