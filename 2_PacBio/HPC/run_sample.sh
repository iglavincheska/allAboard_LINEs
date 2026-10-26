#!/bin/bash
# Run the per-sample steps for ONE sample (test run, or rerun of a failed sample):
#   [01 reference of its strain (+ IPO323 if decontaminated)] -> 02 CCS BAM -> [02b decontam: IR0126B -dim2 parent + populations] -> 03 align
#   -> 04 5mC | 05 HaplotypeCaller | 05b Clair3 | 07 pbsv per sample
# Joint SNP/SV calling (06, 08) needs all samples of a strain -> run_all.sh, or afterwards:
#   bash run_joint.sh <strain>   (waits for this strain's queued 05/07 jobs; 06/08 check that all inputs exist)
# Usage: bash /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/run_sample.sh <sample_id | row index> [--with-ref]
#   --with-ref : also (re)build the reference(s); omit if $WORK/refs already has them
set -euo pipefail
P=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2
source "$P/00_config.sh"
[[ $# -ge 1 ]] || { echo "usage: $0 <sample_id|index> [--with-ref]"; rows "$SAMPLES_TSV" | awk -F'\t' '{print NR-1"\t"$1}'; exit 1; }
if [[ "$1" =~ ^[0-9]+$ ]]; then i=$1; else
    i=$(rows "$SAMPLES_TSV" | awk -F'\t' -v s="$1" '$1 == s {print NR-1; exit}')
    [[ -n "$i" ]] || { echo "sample '$1' not in samples.tsv"; exit 1; }
fi
S=$(sample_field "$i" 1); ST=$(sample_field "$i" 2)
echo "sample $S (index $i, strain $ST)"
dep=""
if [[ "${2:-}" == "--with-ref" ]]; then
    is_decontam "$ST" "$(sample_field "$i" 3)" "$S" && need="$DECONTAM_CONTAM" || need=""
    idx=$(rows "$STRAINS_TSV" | awk -F'\t' -v s="$ST" -v c="$need" '$1 == s || $1 == c {printf "%s%d", (n++ ? "," : ""), NR-1}')
    j1=$(sbatch --parsable --array="$idx" "$P/01_reference.slurm.sh"); dep="afterok:$j1"; echo "01 reference (strains $idx): $j1"
else
    for r in "$(ref_of "$ST").mmi" "$(excl_of "$ST")"; do [[ -s "$r" ]] || { echo "missing $r -> add --with-ref"; exit 1; }; done
fi
j2=$(sbatch --parsable --array="$i" "$P/02_ccs_bam.slurm.sh")
if is_decontam "$ST" "$(sample_field "$i" 3)" "$S"; then
    j2b=$(sbatch --parsable --array="$i" --dependency="${dep:+$dep,}afterok:$j2" "$P/02b_decontam.slurm.sh")
    j3=$(sbatch --parsable --array="$i" --dependency=afterok:$j2b "$P/03_align.slurm.sh")
else
    j2b="skipped"
    j3=$(sbatch --parsable --array="$i" --dependency="${dep:+$dep,}afterok:$j2" "$P/03_align.slurm.sh")
fi
j4=$(sbatch --parsable --array="$i" --dependency=afterok:$j3 "$P/04_5mC.slurm.sh")
j5=$(sbatch --parsable --array="$i" --dependency=afterok:$j3 "$P/05_haplotypecaller.slurm.sh")
j7=$(sbatch --parsable --array="$i" --dependency=afterok:$j3 "$P/07_pbsv_sample.slurm.sh")
j5b=$(sbatch --parsable --array="$i" --dependency=afterok:$j3 "$P/05b_clair3.slurm.sh")
echo "submitted: ccs $j2 -> decontam $j2b -> align $j3 -> 5mC $j4 | HC $j5 | Clair3 $j5b | pbsv $j7"
echo "logs: $WORK/logs/*_${j2}_$i.log etc.;  squeue -u $USER"
