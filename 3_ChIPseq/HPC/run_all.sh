#!/usr/bin/env bash
# Usage (login node):
#   export SCRIPTS=/cluster/scratch/iglavinchesk/09_ChIPseq/1_scripts
#   bash $SCRIPTS/run_all.sh [--dry-run] [--force] [--qc-only]
# Submits only what is missing (".done" marker + outputs), chained with SLURM dependencies.
# --dry-run: status only. --force: submit even if chip* jobs are queued. --qc-only: only 11_qc.
set -euo pipefail
DRY=0; FORCE=0; QCONLY=0
for a in "$@"; do case "$a" in --dry-run) DRY=1;; --force) FORCE=1;; --qc-only) QCONLY=1;; esac; done
source "${SCRIPTS}/00_config.sh"
grep -q $'\tEDIT_ME\|=EDIT_ME' "${SCRIPTS}/00_config.sh" "${GENOMES_TSV}" && { echo "fill EDIT_ME first"; exit 1; }
head -1 "${SAMPLES_TSV}" | grep -q bmk_id || { echo "samples.tsv needs a bmk_id column"; exit 1; }
if (( ! DRY && ! FORCE )) && command -v squeue >/dev/null; then
  q=$(squeue -u "$USER" -h -o '%i %j %T' | awk '$2 ~ /^chip[0-9]/' || true)
  [[ -n "$q" ]] && { echo "chip* jobs still queued/running:"; echo "$q"; echo "wait or scancel (or --force)"; exit 1; }
fi
(( DRY )) || bash "${SCRIPTS}/00_install_envs.sh"
NS=${#SAMPLES[@]}; NC=${#CHIPS[@]}; NM=${#MODES[@]}
I_COPY=(); I_TRIM=(); I_REF=(); I_MAP=(); I_DED=(); I_BW=(); I_RAT=(); I_MAC=(); I_DB=()
# per mode x sample (index = mode_index * NS + sample_index + 1); WT ancestor in 2own skipped (from 2wtParent)
for mi in $(seq 0 $((NM-1))); do MODE=${MODES[$mi]}
  for si in $(seq 0 $((NS-1))); do S=${SAMPLES[$si]}; i=$(( mi*NS + si + 1 ))
    [[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && continue
    done_map   "$MODE" "$S" || I_MAP+=("$i")
    done_dedup "$MODE" "$S" || I_DED+=("$i")
    done_bw    "$MODE" "$S" || I_BW+=("$i")
  done
  for ci in $(seq 0 $((NC-1))); do S=${CHIPS[$ci]}; i=$(( mi*NC + ci + 1 ))
    [[ "$(src_mode "$MODE" "$S")" != "$MODE" ]] && continue
    done_ratio "$MODE" "$S" || I_RAT+=("$i")
    done_macs  "$MODE" "$S" || I_MAC+=("$i")
  done
done
# trimming / raw copies only where a mapping is still needed (or trimming itself is missing for a sample)
declare -A NEEDMAP=(); for i in ${I_MAP[@]+"${I_MAP[@]}"}; do NEEDMAP[${SAMPLES[$(( (i-1) % NS ))]}]=1; done
for si in $(seq 0 $((NS-1))); do S=${SAMPLES[$si]}
  if ! done_trim "$S" && [[ -n "${NEEDMAP[$S]:-}" ]]; then I_TRIM+=("$((si+1))"); done_copy "$S" || I_COPY+=("$((si+1))"); fi
done
for li in $(seq 0 $((${#LINES[@]}-1))); do done_ref "${LINES[$li]}" || I_REF+=("$((li+1))"); done
for ci in 0 1; do for mk in 0 1 2; do done_db "${CONTRASTS[$ci]}" "${MARKS[$mk]}" || I_DB+=("$(( ci*3 + mk + 1 ))"); done; done
NP=0; done_peaks || NP=1; (( ${#I_MAC[@]} + ${#I_RAT[@]} )) && NP=1
NQ=0; done_qc || NQ=1; (( ${#I_MAC[@]} + ${#I_DED[@]} + NP )) && NQ=1
if (( QCONLY )); then I_COPY=(); I_TRIM=(); I_REF=(); I_MAP=(); I_DED=(); I_BW=(); I_RAT=(); I_MAC=(); I_DB=(); NP=0; NQ=1; fi
echo "to do: copy ${#I_COPY[@]} | refs ${#I_REF[@]} | trim ${#I_TRIM[@]} | map ${#I_MAP[@]} | dedup ${#I_DED[@]} | bigwig ${#I_BW[@]} | log2ratio ${#I_RAT[@]} | macs2 ${#I_MAC[@]} | peaksets $NP | diffbind ${#I_DB[@]} | qc $NQ"
(( DRY )) && exit 0

csv() { local IFS=,; echo "$*"; }
deps() { local d=""; for j in "$@"; do [[ -n "$j" ]] && d+=":$j"; done; [[ -n "$d" ]] && echo "--dependency=afterok$d"; true; }
sub() {  # sub <script> <indices csv or ""> <dep ids...>; returns job id or ""
  local script=$1 idx=$2; shift 2
  [[ "$idx" == "-" ]] && idx=""
  if [[ "$idx" == "none" ]]; then echo ""; return; fi
  local lim=${ARRAY_LIMIT[$script]:-}; [[ -n "$idx" && -n "$lim" ]] && idx="${idx}%${lim}"
  sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%A_%a.out" ${idx:+--array=$idx} $(deps "$@") "${SCRIPTS}/$script"
}
arr() { (( $# )) && csv "$@" || echo none; }
jC=$(sub 01_copy_raw.sh     "$(arr ${I_COPY[@]+"${I_COPY[@]}"})")
jR=$(sub 02_prepare_refs.sh "$(arr ${I_REF[@]+"${I_REF[@]}"})")
jT=$(sub 03_trim.sh         "$(arr ${I_TRIM[@]+"${I_TRIM[@]}"})" "$jC")
jM=$(sub 04_map.sh          "$(arr ${I_MAP[@]+"${I_MAP[@]}"})"  "$jR" "$jT")
jD=$(sub 05_dedup.sh        "$(arr ${I_DED[@]+"${I_DED[@]}"})"  "$jM")
jB=$(sub 06_bigwig.sh       "$(arr ${I_BW[@]+"${I_BW[@]}"})"    "$jR" "$jD")
jL=$(sub 07_log2ratio.sh    "$(arr ${I_RAT[@]+"${I_RAT[@]}"})"  "$jB")
jS=$(sub 08_macs2.sh        "$(arr ${I_MAC[@]+"${I_MAC[@]}"})"  "$jR" "$jD")
jP=""; (( NP )) && jP=$(sub 09_peaksets.sh "-" "$jS" "$jL")
(( NP )) && I_DB=(1 2 3 4 5 6)                      # new peak sets -> DiffBind again
for i in ${I_DB[@]+"${I_DB[@]}"}; do c=${CONTRASTS[$(( (i-1)/3 ))]}; m=${MARKS[$(( (i-1)%3 ))]}; rm -f "${OUT}/2wtParent/7_diffbind/${m}_${c}.done"; done
jF=$(sub 10_diffbind.sh     "$(arr ${I_DB[@]+"${I_DB[@]}"})"   "$jP" "$jD")
jQ=""; if (( NQ )); then rm -f "${OUT}/qc/.done"; jQ=$(sub 11_qc.sh "-" "$jP" "$jS" "$jD"); fi
echo "submitted: copy ${jC:--} | refs ${jR:--} | trim ${jT:--} | map ${jM:--} | dedup ${jD:--} | bigwig ${jB:--} | log2ratio ${jL:--} | macs2 ${jS:--} | peaksets ${jP:--} | diffbind ${jF:--} | qc ${jQ:--}"
echo "watch: squeue -u $USER -o '%.12i %.18j %.8T %.25r'"
