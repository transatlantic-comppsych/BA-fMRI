#!/bin/bash
#SBATCH --time=00:30:00 --mem=2g --cpus-per-task=1 --job-name=grepsel
# Search for the scan-selection code (Biowulf AGENTS.md: recursive scans in Slurm, not on login node)
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
for d in ${NEDA_DIR} ${MID_SHARE_DIR}/notebooks ${MID_SHARE_DIR}/code ${MID_SHARE_DIR}/scripts; do
  [ -d "$d" ] && grep -rlI --include=*.ipynb --include=*.py --include=*.R --include=*.Rmd --include=*.r --include=*.sh \
     -e "sinceFirstScan" -e "hasOutpatientScan" -e "forafnirunMFQ" -e "outpatient_data_with_scanner" -e "s_mfq_tot_to_use" "$d" 2>/dev/null
done
exit 0   # grep returns 1 when the last folder has no match; the list above is the result
