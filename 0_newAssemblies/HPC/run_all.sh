#!/bin/bash
# Submit the whole pipeline with dependencies. Fill sample_archives.tsv first (step 02 input).
# Usage: bash /cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL/run_all.sh
set -euo pipefail
P=/cluster/scratch/iglavinchesk/3_PacBio/1_scripts/assembly_pipeline/FINAL
source "$P/00_config.sh"
bash "$P/01_md5_check.sh"
j2=$(sbatch --parsable "$P/02_merge_reads.slurm.sh")
j3=$(sbatch --parsable --dependency=afterok:$j2 "$P/03_hifiasm.slurm.sh")
j4=$(sbatch --parsable --dependency=afterok:$j3 "$P/04_ragtag.slurm.sh")
j5=$(sbatch --parsable --dependency=afterok:$j4 --wrap "for s in \$(awk -F'\t' '!/^#/ && NF{print \$1}' $SAMPLES_TSV); do bash $P/05_keep_placed.sh \$s && bash $P/05b_mito_in_chromosomes.sh \$s && bash $P/06_compare_to_used.sh \$s; done" \
     --time=01:00:00 --mem-per-cpu=4G --output="$WORK/logs/05_06_%j.log")
j7=$(sbatch --parsable "$P/07_compleasm.slurm.sh")         # independent: runs on the assemblies already in use
echo "submitted: merge $j2 -> hifiasm $j3 -> ragtag $j4 -> keep+compare $j5;  compleasm $j7"
