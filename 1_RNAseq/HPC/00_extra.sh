#!/usr/bin/env bash
# Settings added after 00_config.sh (kept separate so an edited 00_config.sh on Euler stays untouched).
# Sourced by run_all.sh, 00_install_tetranscripts.sh, 06b_tecount.sh and 07_qc_report.sh AFTER 00_config.sh.
TETRANSCRIPTS_ENV=/cluster/scratch/iglavinchesk/conda_envs/tetranscripts   # installed by run_all.sh if missing
R_ENV=/cluster/scratch/iglavinchesk/conda_envs/r_deseq2   # installed by 00_install_r.sh if missing
# family-level TE GTF for TEtranscripts/TEcount, made from the SAME stranded copy set as the TElocal index:
#   gene_id = family (TEcount sums copies per family), transcript_id = copy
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
# --- sample-level QC on Euler (09): PCA, sample distances, replicate correlation ---
R_ENV=/cluster/scratch/iglavinchesk/conda_envs/r_deseq2       # installed by run_all.sh if missing
done_sqc() { local o=${OUT}/qc/sample_qc; [[ -e "$o/.done" && -s "$o/pca_coordinates.tsv" ]]; }
