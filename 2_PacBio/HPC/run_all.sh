#!/bin/bash
# Submit the pipeline, skipping work that is already done or already in the queue (resume-safe).
# Usage: bash /cluster/scratch/iglavinchesk/PacBio_pipeline_v2/run_all.sh [-n] [--force] [--max N] [--strain S[,S2]]
#   -n         dry run: print what would be submitted, submit nothing
#   --force    ignore existing outputs (redo everything that is not queued)
#   --max N    at most N tasks of each per-sample array running at once (array throttle %N; default: no limit)
#   --strain S only these strains (comma-separated, e.g. IPO323); default: all
#
#   01 reference (per strain) ─┐
#   02 CCS BAM (per sample) ───┴─> 02b decontam (IR0126B -dim2 parent + populations) ─> 03 align ─┬─> 04 5mC
#                                            ├─> 05 HaplotypeCaller ─> 06 joint SNPs + novel (per strain) ─┐
#                                            ├─> 05b Clair3 (per sample) ──────────────────────────────────┴─> 06b AF calls + caller comparison
#                                            └─> 07 pbsv per sample ─> 08 joint pbsv + novel (per strain)
#   04 + 06b + 08 ─> 09 summary tables
#
# "Done" = the LAST file a step writes exists (written only after all its checks passed):
#   01 refs/<strain>.exclude.bed   02 01_ccs/<s>.read_qc.tsv   02b 01_ccs/<s>.decontam.tsv   03 02_align/<s>.coverage.tsv
#   04 03_5mC/<s>.cpg.combined.bw  05 gvcf/<s>.g.vcf.gz.tbi    05b clair3/<s>/merge_output.vcf.gz
#   07 per_sample/<s>.pbsv.vcf.gz.tbi   06 novel/<strain>/novel_snp_counts.tsv   06b novel_callers/<strain>/caller_comparison.tsv
#   08 novel/<strain>/novel_sv_counts.tsv
# "Queued" = a pending/running task of that step (job name + array index) -> not resubmitted, used as dependency.
# A step is submitted only for the samples/strains that need it, and waits (afterok) for the jobs of the steps it
# needs that were submitted or are queued in this run. Joint steps (06, 06b, 08) rerun for a strain whenever one of its
# samples gets new per-sample output.
set -euo pipefail
trap 'echo "run_all.sh: ERROR at line $LINENO: $BASH_COMMAND (exit $?)" >&2' ERR
P=/cluster/scratch/iglavinchesk/PacBio_pipeline_v2
source "$P/00_config.sh"
DRY=0; FORCE=0; MAXP=""; ONLY=""
while [[ $# -gt 0 ]]; do case "$1" in -n) DRY=1;; --force) FORCE=1;; --max) MAXP="%$2"; shift;; --strain) ONLY=",$2,"; shift;; *) echo "unknown option $1"; exit 1;; esac; shift; done

NS=$(n_samples); NT=$(n_strains)
miss=$(rows "$SAMPLES_TSV" | cut -f1 | while read s; do rows "$ARCHIVES_TSV" | awk -F'\t' -v s="$s" '$1==s{f=1} END{exit !f}' || echo "$s"; done)
[[ -z "$miss" ]] || { echo "no archive in sample_archives.tsv for:"; echo "$miss"; exit 1; }

S_() { sample_field "$1" 1; }; ST_() { sample_field "$1" 2; }; T_() { strain_field "$1" 1; }
done_file() {   # done_file <step> <index>
    local s; case "$1" in
        01) excl_of "$(T_ "$2")";;
        02) s=$(S_ "$2"); echo "$WORK/01_ccs/$s.read_qc.tsv";;
        02b) s=$(S_ "$2"); echo "$WORK/01_ccs/$s.decontam.tsv";;
        03) s=$(S_ "$2"); echo "$WORK/02_align/$s.coverage.tsv";;
        04) s=$(S_ "$2"); echo "$WORK/03_5mC/$s.cpg.combined.bw";;
        05) s=$(S_ "$2"); echo "$WORK/04_SNPs/gvcf/$s.g.vcf.gz.tbi";;
        05b) s=$(S_ "$2"); echo "$WORK/04_SNPs/clair3/$s/merge_output.vcf.gz";;
        07) s=$(S_ "$2"); echo "$WORK/05_SVs/per_sample/$s.pbsv.vcf.gz.tbi";;
        06) echo "$WORK/04_SNPs/novel/$(T_ "$2")/novel_snp_counts.tsv";;
        06b) echo "$WORK/04_SNPs/novel_callers/$(T_ "$2")/caller_comparison.tsv";;
        08) echo "$WORK/05_SVs/novel/$(T_ "$2")/novel_sv_counts.tsv";;
    esac
}
declare -A JOB=([01]=vp01_ref [02]=vp02_ccs [02b]=vp02b_decontam [03]=vp03_align [04]=vp04_5mC [05]=vp05_hc
                [05b]=vp05b_clair3 [07]=vp07_pbsv [06]=vp06_snps [06b]=vp06b_snpaf [08]=vp08_pbsvJ)
declare -A SCRIPT=([01]=01_reference [02]=02_ccs_bam [02b]=02b_decontam [03]=03_align [04]=04_5mC [05]=05_haplotypecaller
                   [05b]=05b_clair3 [07]=07_pbsv_sample [06]=06_joint_snps [06b]=06b_snp_af_compare [08]=08_pbsv_joint)
queued() { squeue -u "$USER" -h -r -n "${JOB[$1]}" -o "%i" 2>/dev/null || true; }    # <jobid>_<index> lines
declare -A TODO DEPS J

plan() {   # plan <step> <candidate indices...>  -> TODO[step] (to submit), DEPS[step] (queued tasks)
    local st=$1; shift; local q; q=$(queued "$st"); local todo=() dep=() i qi
    for i in "$@"; do
        qi=$(echo "$q" | awk -F_ -v i="$i" 'NF > 1 && $NF == i && !f {print; f = 1}')
        if [[ -n "$qi" ]]; then dep+=("$qi")
        elif [[ $FORCE -eq 1 || ! -s "$(done_file "$st" "$i")" ]]; then todo+=("$i"); fi
    done
    TODO[$st]=$(IFS=,; echo "${todo[*]:-}"); DEPS[$st]=$(IFS=:; echo "${dep[*]:-}")
}
submit() {   # submit <step> <throttle> <steps it depends on...>
    local st=$1 thr=$2; shift 2; local d=() u
    for u in "$@"; do [[ -n "${J[$u]:-}" ]] && d+=("${J[$u]}"); [[ -n "${DEPS[$u]:-}" ]] && d+=("${DEPS[$u]}"); done
    [[ -n "${DEPS[$st]:-}" ]] && echo "  $st: already queued: ${DEPS[$st]//:/ }"
    if [[ -z "${TODO[$st]:-}" ]]; then echo "  $st: nothing to submit"; return 0; fi
    local dep=""; [[ ${#d[@]} -gt 0 ]] && dep="--dependency=afterok:$(IFS=:; echo "${d[*]}")"
    local arr="--array=${TODO[$st]}$thr"
    if [[ $DRY -eq 1 ]]; then echo "  $st: sbatch $arr $dep ${SCRIPT[$st]}.slurm.sh"; J[$st]="DRY$st"
    else J[$st]=$(sbatch --parsable $arr $dep "$P/${SCRIPT[$st]}.slurm.sh"); echo "  $st: job ${J[$st]}, tasks ${TODO[$st]}"; fi
}
merge_idx() { echo "$@" | tr ', ' '\n\n' | grep -v '^$' | sort -nu | paste -sd, - || true; }
strain_idx() { rows "$STRAINS_TSV" | awk -F'\t' -v s="$1" '$1 == s {print NR - 1}'; }
touched_strains() {   # strains whose samples have something submitted or queued in the given steps
    local st i x
    for st in "$@"; do
        for i in ${TODO[$st]//,/ }; do ST_ "$i"; done
        for x in ${DEPS[$st]//:/ }; do ST_ "${x##*_}"; done
    done | sort -u
}
joint() {   # joint <step> <per-sample steps feeding it...>
    local st=$1 s; shift; plan "$st" $ALL_T
    TODO[$st]=$(merge_idx "${TODO[$st]}" $(for s in $(touched_strains 02 02b 03 "$@"); do strain_idx "$s"; done))
}

ALL_S=$(seq 0 $((NS - 1))); ALL_T=$(seq 0 $((NT - 1)))
DI=$(decontam_indices | tr ',' ' ')
if [[ -n "$ONLY" ]]; then
    keep_s() { for i in "$@"; do if [[ "$ONLY" == *",$(ST_ "$i"),"* ]]; then echo "$i"; fi; done; }
    ALL_S=$(keep_s $ALL_S); DI=$(keep_s $DI)
    ALL_T=$(for i in $ALL_T; do if [[ "$ONLY" == *",$(T_ "$i"),"* ]]; then echo "$i"; fi; done)
    [[ -n "$ALL_T" ]] || { echo "no strain matches --strain ${ONLY//,/ }"; exit 1; }
    echo "restricted to: ${ONLY//,/ }"
fi
echo "$NS samples, $NT strains; decontamination: ${DI:-none}"
plan 01 $ALL_T
plan 02 $ALL_S
plan 02b $DI
plan 03 $ALL_S
# a sample whose input changes (02/02b/03 redone) must also redo its downstream per-sample steps
REDO=$(merge_idx "${TODO[02]}" "${TODO[02b]}" "${TODO[03]}")
for st in 04 05 05b 07; do plan "$st" $ALL_S; TODO[$st]=$(merge_idx "${TODO[$st]}" $(
    for i in ${REDO//,/ }; do [[ ":${DEPS[$st]}:" == *"_$i:"* ]] || echo "$i"; done)); done
TODO[03]=$(merge_idx "${TODO[03]}" "${TODO[02b]}" "${TODO[02]}")
joint 06 05; joint 08 07; joint 06b 05 05b
TODO[06b]=$(merge_idx "${TODO[06b]}" "${TODO[06]}")

echo "plan ($([[ $DRY -eq 1 ]] && echo "dry run, nothing submitted" || echo submitting)):"
submit 01 ""
submit 02 "$MAXP"
submit 02b "$MAXP" 01 02
submit 03 "$MAXP" 01 02 02b
submit 04 "$MAXP" 03
submit 05 "$MAXP" 03
submit 05b "$MAXP" 03
submit 07 "$MAXP" 03
submit 06 "" 05
submit 08 "" 07
submit 06b "" 05 05b 06
d=$(for x in "${J[04]:-}" "${J[06b]:-}" "${J[08]:-}" "${DEPS[04]:-}" "${DEPS[06b]:-}" "${DEPS[08]:-}"; do [[ -n "$x" ]] && echo "$x"; done | paste -sd: - || true)
if [[ -n "$d" ]]; then
    if [[ $DRY -eq 1 ]]; then echo "  09: sbatch --dependency=afterany:$d 09_summary.slurm.sh"
    else echo "  09: job $(sbatch --parsable --dependency=afterany:$d "$P/09_summary.slurm.sh")"; fi
else echo "  09: nothing new (sbatch 09_summary.slurm.sh refreshes the tables)"; fi
