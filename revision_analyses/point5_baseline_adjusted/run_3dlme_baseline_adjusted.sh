#!/bin/bash
# Reviewer point 5: voxelwise sensitivity analysis. Outcome = post-baseline consummatory maps,
# covariate = same subject's baseline (day-0) map (voxelwise, -vVars), plus group and days since baseline.
# Restricted to striatum+GP ∩ GM search mask. See ../AGENTS_biowulf.md. Run on a compute node.
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
set -euo pipefail
need_tools 'afni R' 3dLME R
J=${1:-${SLURM_CPUS_ON_NODE:-4}}
fit_needed ba-baseline-adjusted-consummatory || exit 0
3dLME -prefix ba-baseline-adjusted-consummatory -jobs $J -mask ../3dlme_rerun/mask_striatum_gp_gm.nii.gz \
  -model 'group+sinceFirstScan+baseline' -qVars 'sinceFirstScan' -vVars 'baseline' \
  -ranEff '~1' -SS_type 3 -num_glt 3 \
  -gltLabel 1 'BA-minus-nonBA-adjusted' -gltCode 1 'group : 1*CBT -1*notCBT' \
  -gltLabel 2 'baseline' -gltCode 2 'baseline :' \
  -gltLabel 3 'sinceFirstScan' -gltCode 3 'sinceFirstScan :' \
  -dataTable @datatable_followup_consummatory.txt > log_3dlme_baseline_adjusted.txt 2>&1 || fit_failed log_3dlme_baseline_adjusted.txt
