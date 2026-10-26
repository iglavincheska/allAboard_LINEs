#!/usr/bin/env bash
# Usage (login node):
#   export SCRIPTS=/cluster/scratch/iglavinchesk/06_RNAseq/1_scripts
#   bash $SCRIPTS/run_all.sh            # submit only what is missing
#   bash $SCRIPTS/run_all.sh --dry-run  # only show what is done / would be submitted
#   bash $SCRIPTS/run_all.sh --force    # submit even if rna_* jobs are still in the queue
#   bash $SCRIPTS/run_all.sh --qc-only  # only FastQC (samples still missing it) + the QC summary/MultiQC report
# Safe to rerun at any time: finished work (".done" marker + outputs present) is skipped per sample and
# per step, and only the missing tasks are submitted, chained with SLURM dependencies.
set -euo pipefail
DRY=0; FORCE=0; QCONLY=0
for a in "$@"; do [[ "$a" == "--dry-run" ]] && DRY=1; [[ "$a" == "--force" ]] && FORCE=1; [[ "$a" == "--qc-only" ]] && QCONLY=1; done
# never submit a second copy of work that is still queued/running (it is not .done yet, so it would look missing)
if (( ! DRY && ! FORCE )) && command -v squeue >/dev/null; then
  q=$(squeue -u "$USER" -h -o '%i %j %T' | awk '$2 ~ /^rna_/' || true)
  if [[ -n "$q" ]]; then echo "Pipeline jobs are still queued/running:"; echo "$q"
    echo "Wait for them (or scancel), then rerun. Use --force to submit anyway."; exit 1; fi
fi
source "${SCRIPTS}/00_config.sh"; source "${SCRIPTS}/00_extra.sh"
for v in MODULES QC_MODULES FC_MODULES; do [[ "${!v}" == EDIT_ME ]] && { echo "Set $v in 00_config.sh"; exit 1; }; done
N=${#SAMPLES[@]}; echo "$N samples in $(basename "${SAMPLES_TSV}")"

# ---------- 0. TElocal available? (installs into scratch if not) ----------
if (( DRY )); then echo "(TElocal/TEtranscripts/R checks skipped)"; elif (( QCONLY )); then bash "${SCRIPTS}/00_install_r.sh"; else bash "${SCRIPTS}/00_install_telocal.sh"; bash "${SCRIPTS}/00_install_tetranscripts.sh"; bash "${SCRIPTS}/00_install_r.sh"; fi

# ---------- 0b. pickled TElocal TE index (.locInd) per reference, built with the TElocal env ----------
build_locind() {
  local r=$1 d g x; d=$(ref_dir "$r"); g=$d/$r.TE.stranded.locInd.gtf; x=$d/$r.TE.stranded.locInd
  [[ -s "$g" ]] || return 0                               # GTF not built yet -> 02 builds it; rerun run_all after
  [[ -s "$x" && "$x" -nt "$g" ]] && return 0
  ( module purge 2>/dev/null || true; unset LD_LIBRARY_PATH; source "${CONDA_SH}"; conda activate "${TELOCAL_ENV}"
    python "${SCRIPTS}/build_TElocal_index.py" --te-gtf "$g" --out "$x" )
}
if (( ! DRY && ! QCONLY )); then for r in "${REFS[@]}"; do build_locind "$r"; make_family_gtf "$r"; done; fi

# ---------- what still has to be done, per sample ----------
# work is needed only where something downstream still needs it, e.g. raw files purged from scratch
# are not copied again if trimming (and FastQC) for that sample are already complete
I_COPY=(); I_TRIM=(); I_FQC=(); I_STAR=(); I_TEL=(); I_TET=(); I_FC=()
printf "\n%-30s %-6s %-6s %-6s %-6s %-7s %-7s %-7s  (ok = done, todo = will run, - = not needed)\n" sample copy trim fastqc STAR TElocal TEcount featCnt
for i in $(seq 1 "$N"); do
  s=${SAMPLES[$((i-1))]}
  nt=0; done_tel  "$s" || nt=1
  ne=0; done_tet  "$s" || ne=1
  nk=0; done_fc   "$s" || nk=1
  ns=0; done_star "$s" || { (( nt || ne || nk )) && ns=1; }
  nf=0; done_fqc  "$s" || nf=1
  nr=0; done_trim "$s" || { (( ns || nf )) && nr=1; }
  nc=0; done_copy "$s" || { (( nr || nf )) && nc=1; }
  (( nc )) && I_COPY+=("$i"); (( nr )) && I_TRIM+=("$i"); (( nf )) && I_FQC+=("$i")
  (( ns )) && I_STAR+=("$i"); (( nt )) && I_TEL+=("$i"); (( ne )) && I_TET+=("$i"); (( nk )) && I_FC+=("$i")
  st() { if (( $1 )); then echo todo; elif $2 "$s"; then echo ok; else echo "-"; fi; }   # "-" = not done, not needed
  printf "%-30s %-6s %-6s %-6s %-6s %-7s %-7s %-7s\n" "$s" "$(st $nc done_copy)" "$(st $nr done_trim)" "$(st $nf done_fqc)" "$(st $ns done_star)" "$(st $nt done_tel)" "$(st $ne done_tet)" "$(st $nk done_fc)"
done
NEED_REF=0                                              # references only needed for mapping/counting
if (( ${#I_STAR[@]} + ${#I_TEL[@]} + ${#I_TET[@]} + ${#I_FC[@]} )); then for r in "${REFS[@]}"; do done_ref "$r" || NEED_REF=1; done; fi
echo; echo "to do: copy ${#I_COPY[@]} | trim ${#I_TRIM[@]} | fastqc ${#I_FQC[@]} | STAR ${#I_STAR[@]} | TElocal ${#I_TEL[@]} | TEcount ${#I_TET[@]} | featureCounts ${#I_FC[@]} | references $( ((NEED_REF)) && echo build || echo ok)"
(( DRY )) && exit 0
if (( QCONLY )); then   # FastQC needs raw copies + trimmed reads: only samples that still have them can be done
  miss=(); for i in ${I_FQC[@]+"${I_FQC[@]}"}; do s=${SAMPLES[$((i-1))]}
    done_copy "$s" && done_trim "$s" && miss+=("$i") || echo "  FastQC not possible for $s (raw copy or trimmed reads missing) - run without --qc-only"; done
  I_COPY=(); I_TRIM=(); I_STAR=(); I_TEL=(); I_TET=(); I_FC=(); I_FQC=(${miss[@]+"${miss[@]}"}); NEED_REF=0
  echo "QC only: FastQC for ${#I_FQC[@]} samples, then the QC report"
fi

# ---------- submit only the missing tasks ----------
csv() { local IFS=,; echo "$*"; }
dep() { local d=""; for j in "$@"; do [[ -n "$j" ]] && d+=":$j"; done; [[ -n "$d" ]] && echo "--dependency=afterok$d"; true; }
sub_array() { # sub_array <indices...> -- <dependency job ids...> -- script
  local idx=() deps=() script; while [[ "$1" != "--" ]]; do idx+=("$1"); shift; done; shift
  while [[ "$1" != "--" ]]; do deps+=("$1"); shift; done; shift; script=$1
  (( ${#idx[@]} )) || { echo ""; return; }
  sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%A_%a.out" \
         --array="$(csv "${idx[@]}")" $(dep "${deps[@]:-}") "${SCRIPTS}/${script}"
}
jR=""; (( NEED_REF )) && jR=$(sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%j.out" "${SCRIPTS}/02_prepare_refs.sh")
jC=$(sub_array ${I_COPY[@]+"${I_COPY[@]}"} -- -- 01_copy_raw.sh)
jT=$(sub_array ${I_TRIM[@]+"${I_TRIM[@]}"} -- "$jC" -- 03_trim.sh)
jF=$(sub_array ${I_FQC[@]+"${I_FQC[@]}"}  -- "$jC" "$jT" -- 03b_fastqc.sh)
jS=$(sub_array ${I_STAR[@]+"${I_STAR[@]}"} -- "$jR" "$jT" -- 04_star.sh)
jL=$(sub_array ${I_TEL[@]+"${I_TEL[@]}"}  -- "$jR" "$jS" -- 06_telocal.sh)
jE=$(sub_array ${I_TET[@]+"${I_TET[@]}"}  -- "$jR" "$jS" -- 06b_tecount.sh)
jK=$(sub_array ${I_FC[@]+"${I_FC[@]}"}   -- "$jR" "$jS" -- 06c_featurecounts.sh)
d=""; for j in "$jF" "$jL" "$jE" "$jK"; do [[ -n "$j" ]] && d+=":$j"; done
jQ=$(sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%j.out" ${d:+--dependency=afterany$d} "${SCRIPTS}/07_qc_report.sh")
# sample-level QC (PCA etc.) needs all TElocal tables; rerun whenever TElocal ran, or if never done
jP=""; if [[ -n "$jL" ]] || ! done_sqc; then
  jP=$(sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%j.out" ${jL:+--dependency=afterok:$jL} "${SCRIPTS}/09_sample_qc.sh"); fi
echo "submitted: refs ${jR:--} | copy ${jC:--} | trim ${jT:--} | fastqc ${jF:--} | STAR ${jS:--} | TElocal ${jL:--} | TEcount ${jE:--} | featureCounts ${jK:--} | QC report $jQ | sample QC ${jP:--}"
echo "watch:  squeue -u $USER -o '%.12i %.18j %.8T %.25r'"
echo "early strandedness check once STAR is done: bash ${SCRIPTS}/05_strand_check.sh"
