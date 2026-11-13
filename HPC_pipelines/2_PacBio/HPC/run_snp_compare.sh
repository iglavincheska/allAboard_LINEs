#!/bin/bash
# Submit the SNP comparison chain, one chain of jobs per strain:
#   03b SNP BAMs (samples of the strain) ─┬─> 06b read counts + AF calls ───────────────────────────┐
#                                          ├─> 05c HaplotypeCaller ploidy-N -> 06g joint genotyping ─┼─> 06h compare -> 06f read check
#                                          └─> 05d Mutect2 (evolved vs parent) ──────────────────────┘
# Resume-safe: skipped where the output exists (03b .snp.bam.bai, 05c .g.vcf.gz.tbi, 05d .PASS.snvs.vcf.gz.tbi,
# 06g .pool.snps.PASS.vcf.gz.tbi, 06b caller_comparison.tsv newer than its read counts, 06h method_comparison.tsv,
# 06f .read_check.tsv). Anything downstream of a submitted step is resubmitted.
# Usage: bash run_snp_compare.sh [--strain IPO323[,3D7]] [--max N] [-n]
#   --strain  only these strains (default: all)   --max N  at most N running tasks per per-sample array   -n  dry run
# Needs: steps 03 (BAMs) and 05b (Clair3, single colonies) done.
set -euo pipefail
P=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2
source "$P/00_config.sh"
DRY=0; MAXP=""; ONLY=""
while [[ $# -gt 0 ]]; do case "$1" in -n) DRY=1;; --max) MAXP="%$2"; shift;; --strain) ONLY=",$2,"; shift;;
    *) echo "unknown option $1"; exit 1;; esac; shift; done
sub() { if [[ $DRY -eq 1 ]]; then echo "      sbatch $*" >&2; echo "DRY$RANDOM"; else sbatch --parsable "$@"; fi; }
dep() { local d="" j; for j in "$@"; do [[ -n "$j" ]] && d="$d:$j"; done; [[ -n "$d" ]] && echo "--dependency=afterok$d" || true; }
todo() {   # todo <file pattern with {s}> <indices...> -> comma list of the indices whose file is missing
    local pat=$1; shift; local out=() i s
    for i in "$@"; do s=$(sample_field "$i" 1); [[ -s "${pat//\{s\}/$s}" ]] || out+=("$i"); done
    (IFS=,; echo "${out[*]:-}")
}
D="$WORK/04_SNPs"
for ti in $(seq 0 $(( $(n_strains) - 1 ))); do
    ST=$(strain_field "$ti" 1)
    [[ -z "$ONLY" || "$ONLY" == *",$ST,"* ]] || continue
    echo "== $ST"
    IDX=(); EVO=()
    while IFS=$'\t' read -r i s; do IDX+=("$i"); [[ "$(sample_type "$s")" != parent ]] && EVO+=("$i"); done < <(
        rows "$SAMPLES_TSV" | awk -F'\t' -v st="$ST" '$2 == st {print NR - 1 "\t" $1}')
    ALL=$(IFS=,; echo "${IDX[*]}"); ALLE=$(IFS=,; echo "${EVO[*]}")
    J3b=""; J5c=""; J5d=""; J6g=""; J6b=""; J6h=""
    T=$(todo "$WORK/02_align/{s}.snp.bam.bai" "${IDX[@]}")
    if [[ -n "$T" ]]; then J3b=$(sub --array="$T$MAXP" "$P/03b_snp_bam.slurm.sh"); echo "  03b SNP BAMs     [$T]: $J3b"; else echo "  03b SNP BAMs: done"; fi
    T=$(todo "$D/gvcf_p10/{s}.g.vcf.gz.tbi" "${IDX[@]}"); [[ -n "$J3b" ]] && T=$ALL
    if [[ -n "$T" ]]; then J5c=$(sub --array="$T$MAXP" $(dep "$J3b") "$P/05c_hc_pool.slurm.sh"); echo "  05c HC pool      [$T]: $J5c"; else echo "  05c HC pool: done"; fi
    if [[ -n "$J5c" || ! -s "$D/$ST.pool.snps.PASS.vcf.gz.tbi" ]]; then
        J6g=$(sub --array="$ti" $(dep "$J5c") "$P/06g_joint_pool.slurm.sh"); echo "  06g joint pool: $J6g"; else echo "  06g joint pool: done"; fi
    T=$(todo "$D/mutect2/{s}.PASS.snvs.vcf.gz.tbi" "${EVO[@]}"); [[ -n "$J3b" ]] && T=$ALLE
    if [[ -n "$T" ]]; then J5d=$(sub --array="$T$MAXP" $(dep "$J3b") "$P/05d_mutect2.slurm.sh"); echo "  05d Mutect2      [$T]: $J5d"; else echo "  05d Mutect2: done"; fi
    CC="$D/novel_callers/$ST/caller_comparison.tsv"; MP="$(mpileup_of "$ST").tbi"
    if [[ -n "$J3b" || ! -s "$MP" || ! -s "$CC" || "$CC" -ot "$MP" ]]; then
        J6b=$(sub --array="$ti" $(dep "$J3b") "$P/06b_snp_af_compare.slurm.sh"); echo "  06b read counts: $J6b"; else echo "  06b read counts: done"; fi
    if [[ -n "$J6b$J6g$J5d" || ! -s "$D/compare/$ST/method_comparison.tsv" ]]; then
        J6h=$(sub --array="$ti" $(dep "$J6b" "$J6g" "$J5d") "$P/06h_snp_compare.slurm.sh"); echo "  06h compare: $J6h"; else echo "  06h compare: done"; fi
    T=$(todo "$D/read_check/$ST/{s}.read_check.tsv" "${EVO[@]}"); [[ -n "$J6h" ]] && T=$ALLE
    if [[ -n "$T" ]]; then J6f=$(sub --array="$T$MAXP" $(dep "$J6h") "$P/06f_read_check.slurm.sh"); echo "  06f read check   [$T]: $J6f"; else echo "  06f read check: done"; fi
done
