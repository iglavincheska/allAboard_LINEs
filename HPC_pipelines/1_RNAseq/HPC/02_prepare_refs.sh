#!/usr/bin/env bash
#SBATCH --job-name=rna_refs
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --output=%x_%j.out
# One job builds, per reference: stranded TE locInd + STAR index (with gene GTF splice junctions)
set -euo pipefail
source "${SCRIPTS:-$(dirname "$0")}/00_config.sh"; load_tools
for ref in "${REFS[@]}"; do
  done_ref "$ref" && { echo "skip $ref (references built)"; continue; }
  fa=$(eval echo "$(rfield "$ref" 2)"); gtf=$(eval echo "$(rfield "$ref" 3)")
  bed=$(eval echo "$(rfield "$ref" 4)"); tegff=$(eval echo "$(rfield "$ref" 5)")
  need "$fa" "$gtf" "$bed" "$tegff"
  d=$(ref_dir "$ref"); mkdir -p "$d/STAR"
  # contig names must agree between fasta and annotations
  comm -13 <(grep '>' "$fa" | sed 's/>//;s/ .*//' | sort -u) <(cut -f1 "$gtf" "$bed" | grep -v '^#' | sort -u) > "$d/contigs_not_in_fasta.txt"
  [[ -s "$d/contigs_not_in_fasta.txt" ]] && { echo "ERROR $ref: annotation contigs absent from fasta:"; head "$d/contigs_not_in_fasta.txt"; exit 1; }
  python3 "${SCRIPTS}/build_TE_locInd.py" --bed "$bed" --gff "$tegff" --out "$d/${ref}.TE.stranded.locInd.gtf"
  awk -F'\t' '$3=="exon"' "$gtf" > "$d/${ref}.genes.exons.gtf"
  STAR --runMode genomeGenerate --runThreadN "${SLURM_CPUS_PER_TASK:-8}" \
       --genomeDir "$d/STAR" --genomeFastaFiles "$fa" \
       --sjdbGTFfile "$d/${ref}.genes.exons.gtf" --sjdbOverhang $(( READ_LEN - 1 )) \
       --genomeSAindexNbases ${SA_NBASES} --outFileNamePrefix "$d/STAR/"
  ( set +u; module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}"
    python "${SCRIPTS}/build_TElocal_index.py" --te-gtf "$d/${ref}.TE.stranded.locInd.gtf" --out "$d/${ref}.TE.stranded.locInd" )
  mark_done "$d/.done"
done
