#!/usr/bin/env bash
# Rerun the log2(ChIP/input) bigwigs with pseudocount 0.05 and (re)run the missing DiffBind jobs (ChIP-seq pipeline v2,
# Euler login node). Uses the scripts folder this file sits in.
#   1. config: PSEUDO=0.05; 07_log2ratio.sh: --pseudocount "${PSEUDO}"                       (backups *.bak_<date>)
#   2. delete *.log2ratio.bw, *.ratio.done, *_mean.*.bw (both modes) and peaksets.done
#   3. submit 07_log2ratio (all modes x ChIP samples) -> 09_peaksets (replicate means; union/consensus beds rebuilt
#      from the unchanged MACS2 peaks)
#   4. DiffBind: env -> diffbind_env3 (has edgeR; the 'diffbind' env lacks it), 2 cores x 24G (OOM with 4 x 8G in
#      counting), 8 h; missing contrast x mark jobs submitted after 09 (09 rewrites the union beds DiffBind reads)
# Usage: bash <scripts folder>/rerun_pseudocount.sh          dry run
#        bash <scripts folder>/rerun_pseudocount.sh --go     apply
set -euo pipefail
GO=0; [[ "${1:-}" == "--go" ]] && GO=1
export SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "${SCRIPTS}/00_config.sh"
echo "scripts: ${SCRIPTS}"; echo "outputs: ${OUT}"
PSEUDO_NEW=0.05; D=$(date +%Y%m%d)
DB_ENV_NEW=/cluster/scratch/iglavinchesk/conda_envs/diffbind
backup() { for f in "$@"; do [[ -e "$f.bak_$D" ]] || cp "$f" "$f.bak_$D"; done; }

echo "== 1. pseudocount"
grep -n '^PSEUDO=' "${SCRIPTS}/00_config.sh" || echo "   config: no PSEUDO line yet -> will add PSEUDO=${PSEUDO_NEW}"
grep -n -- '--pseudocount' "${SCRIPTS}/07_log2ratio.sh"
if (( GO )); then
  backup "${SCRIPTS}/00_config.sh" "${SCRIPTS}/07_log2ratio.sh"
  if grep -q '^PSEUDO=' "${SCRIPTS}/00_config.sh"; then sed -i "s/^PSEUDO=[^ ]*/PSEUDO=${PSEUDO_NEW}/" "${SCRIPTS}/00_config.sh"
  else sed -i "/^BIN=/a PSEUDO=${PSEUDO_NEW}                                       # bigwigCompare pseudocount, log2(ChIP/input)" "${SCRIPTS}/00_config.sh"; fi
  sed -i 's/--pseudocount [^ ]*/--pseudocount "${PSEUDO}"/' "${SCRIPTS}/07_log2ratio.sh"
  source "${SCRIPTS}/00_config.sh"; [[ "${PSEUDO:-}" == "${PSEUDO_NEW}" ]] || { echo "ERROR: PSEUDO not set"; exit 1; }
  echo "   now:"; grep -n '^PSEUDO=' "${SCRIPTS}/00_config.sh"; grep -n -- '--pseudocount' "${SCRIPTS}/07_log2ratio.sh"
fi

echo "== 2. old ratio / mean bigwigs"
mapfile -t OLD < <(find "${OUT}/2wtParent/4_bigwig" "${OUT}/2own/4_bigwig" -maxdepth 1 -type f \
  \( -name '*.log2ratio.bw' -o -name '*.ratio.done' -o -name '*_mean.*.bw' \) 2>/dev/null | sort)
echo "   ${#OLD[@]} files ($(printf '%s\n' "${OLD[@]}" | grep -c 'log2ratio.bw$' || true) log2ratio, $(printf '%s\n' "${OLD[@]}" | grep -c '_mean\.' || true) mean, $(printf '%s\n' "${OLD[@]}" | grep -c 'ratio.done$' || true) done flags) + peaksets.done"
(( GO )) && { rm -f -- "${OLD[@]}" "${OUT}/peaksets.done"; echo "   deleted"; }

echo "== 3. DiffBind environment and resources"
echo "   config now: DIFFBIND_ENV=${DIFFBIND_ENV}"; grep -n '^#SBATCH --\(cpus\|mem\|time\)' "${SCRIPTS}/10_diffbind.sh" | sed 's/^/   /'
if "${DB_ENV_NEW}/bin/Rscript" --no-environ -e 'suppressMessages({library(DiffBind); library(edgeR); library(DESeq2); library(GenomicAlignments); library(Rsamtools)}); cat("   ", "DiffBind", as.character(packageVersion("DiffBind")), "| edgeR", as.character(packageVersion("edgeR")), "| DESeq2", as.character(packageVersion("DESeq2")), "\n")' 2>/dev/null; then
  DB_OK=1; echo "   ${DB_ENV_NEW}: all packages load"
else
  DB_OK=0; echo "   WARNING: ${DB_ENV_NEW} cannot load DiffBind/edgeR/DESeq2/GenomicAlignments/Rsamtools - DiffBind NOT submitted."
  echo "   fix: conda install -p ${DIFFBIND_ENV} -c conda-forge -c bioconda bioconductor-edger   (then rerun this script)"
fi
if (( GO && DB_OK )); then
  backup "${SCRIPTS}/10_diffbind.sh"
  sed -i "s#^DIFFBIND_ENV=[^ ]*#DIFFBIND_ENV=${DB_ENV_NEW}#" "${SCRIPTS}/00_config.sh"
  sed -i 's/^#SBATCH --cpus-per-task=.*/#SBATCH --cpus-per-task=2/; s/^#SBATCH --mem-per-cpu=.*/#SBATCH --mem-per-cpu=24G/; s/^#SBATCH --time=.*/#SBATCH --time=08:00:00/' "${SCRIPTS}/10_diffbind.sh"
  source "${SCRIPTS}/00_config.sh"
  echo "   now: DIFFBIND_ENV=${DIFFBIND_ENV}"; grep -n '^#SBATCH --\(cpus\|mem\|time\)' "${SCRIPTS}/10_diffbind.sh" | sed 's/^/   /'
fi

I_DB=()
for ci in "${!CONTRASTS[@]}"; do for mk in "${!MARKS[@]}"; do
  done_db "${CONTRASTS[$ci]}" "${MARKS[$mk]}" && echo "   OK      ${CONTRASTS[$ci]} ${MARKS[$mk]}" \
    || { echo "   MISSING ${CONTRASTS[$ci]} ${MARKS[$mk]}"; I_DB+=("$(( ci*3 + mk + 1 ))"); }
done; done

NJ=$(( ${#MODES[@]} * ${#CHIPS[@]} ))
echo "== 4. jobs: 07_log2ratio array 1-${NJ}%${ARRAY_LIMIT[07_log2ratio.sh]} -> 09_peaksets -> 10_diffbind [${I_DB[*]:-none}]"
if (( GO )); then
  jL=$(sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%A_%a.out" \
       --array=1-${NJ}%${ARRAY_LIMIT[07_log2ratio.sh]} "${SCRIPTS}/07_log2ratio.sh")
  jP=$(sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%j.out" \
       --dependency=afterok:${jL} "${SCRIPTS}/09_peaksets.sh")
  jF=-
  if (( DB_OK && ${#I_DB[@]} )); then
    jF=$(IFS=,; sbatch --parsable --export=ALL,SCRIPTS="${SCRIPTS}" -o "${LOG_DIR}/%x_%A_%a.out" \
         --array="${I_DB[*]}%${ARRAY_LIMIT[10_diffbind.sh]}" --dependency=afterok:${jP} "${SCRIPTS}/10_diffbind.sh")
  fi
  echo "   submitted 07: $jL | 09: $jP | 10: $jF   (watch: squeue -u $USER)"
else
  echo -e "\nDry run only. Run again with --go to apply."
fi
