#!/bin/bash
# Joint steps for ONE strain, after its samples were run one by one (run_sample.sh):
#   06 joint SNP calling + novel SNPs, 06b AF calls + Clair3/GATK comparison, 08 joint pbsv + novel SVs, then 09 summary.
# Each step only starts when ALL samples of the strain have their input (gVCF / svsig); 06 and 08 check this
# themselves and stop with the list of missing samples.
# Samples still running are waited for: their pending/running step-05 / step-07 jobs are found with squeue and
# used as dependencies (afterok), so you can launch this right after the last run_sample.sh.
# Usage: bash /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/run_joint.sh <3D7|IPO323|IR0126B|IR0148B>
set -euo pipefail
P=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2
source "$P/00_config.sh"
ST="${1:?usage: $0 <strain>}"
si=$(rows "$STRAINS_TSV" | awk -F'\t' -v s="$ST" '$1 == s {print NR-1; exit}')
[[ -n "$si" ]] || { echo "strain $ST not in strains.tsv"; exit 1; }
idx=$(rows "$SAMPLES_TSV" | awk -F'\t' -v s="$ST" '$2 == s {print NR-1}')
# running / pending jobs of this strain's samples (array tasks <jobid>_<index>)
deps() {   # deps <job name> -> afterok:<id>_<idx>:... for tasks of this strain still in the queue
    { squeue -u "$USER" -h -r -n "$1" -o "%i" || true; } \
      | awk -v ids=" $(echo $idx) " '{t = $1; sub(/.*_/, "", t)} index(ids, " " t " ")' | paste -sd: - || true
}
d5=$(deps vp05_hc); d7=$(deps vp07_pbsv); d5b=$(deps vp05b_clair3)
# 05/07 jobs that are still waiting on 03 have names vp05_hc / vp07_pbsv too, so they are included
miss5=""; miss7=""
for i in $idx; do s=$(sample_field "$i" 1)
    [[ -s "$WORK/04_SNPs/gvcf/$s.g.vcf.gz" ]] || [[ ":$d5:" == *"_$i:"* ]] || miss5+=" $s"
    [[ -s "$WORK/05_SVs/svsig/$s.svsig.gz" ]] || [[ ":$d7:" == *"_$i:"* ]] || miss7+=" $s"
done
[[ -z "$miss5$miss7" ]] || { echo "not done and not queued:"; [[ -n "$miss5" ]] && echo "  gVCF :$miss5"; [[ -n "$miss7" ]] && echo "  svsig:$miss7"; echo "-> run_sample.sh for these first"; exit 1; }
j6=$(sbatch --parsable --array="$si" ${d5:+--dependency=afterok:$d5} "$P/06_joint_snps.slurm.sh")
j8=$(sbatch --parsable --array="$si" ${d7:+--dependency=afterok:$d7} "$P/08_pbsv_joint.slurm.sh")
j6b=$(sbatch --parsable --array="$si" --dependency=afterok:$j6${d5b:+:$d5b} "$P/06b_snp_af_compare.slurm.sh")
j9=$(sbatch --parsable --dependency=afterany:$j6b:$j8 "$P/09_summary.slurm.sh")
echo "$ST: joint SNPs $j6 (after: ${d5:-none}) -> AF/Clair3/compare $j6b (Clair3 jobs: ${d5b:-none}) | joint SVs $j8 (after: ${d7:-none}) -> summary $j9"
