#!/bin/bash
# Re-run Neda's 3dLME with time uncentered (-qVarCenters 0) so group terms are evaluated at day 0,
# plus a default-centered run to verify the current AFNI version reproduces the original output.
# Restricted to the striatal+GP ∩ GM search region (voxelwise fits are independent, so values match a whole-GM run).
# Biowulf guidance: see ../AGENTS_biowulf.md. Run on a compute node.
# Usage: bash run_3dlme.sh [njobs]          -> builds datatable_{consummatory,anticipatory}.txt and mask_striatum_gp_gm.nii.gz
#        RUN_ORIGINAL_MODELS=1 bash run_3dlme.sh [njobs]  -> also refits the original-sample 3dLME models (superseded; not needed
#        for the label-fix analyses)
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
set -euo pipefail
need_tools 'afni R' 3dcalc 3dLME R
J=${1:-${SLURM_CPUS_ON_NODE:-4}}
P=${NEDA_DIR}/CBT-for-paper
L=${NEDA_DIR}/CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask-corrected
3dcalc -overwrite -prefix mask_striatum_gp_gm.nii.gz -a $P/caudate_putamen_nac_gp_resampled_MNI+tlrc -b $P/MNI152-gm-mask.nii.gz -expr 'step(a)*step(b)'
for c in consummatory anticipatory; do
  grep -v '^\s*$' $L/forafnirunMFQ_${c}_compareCBTtoNot-corrected.txt > datatable_$c.txt
  for mode in uncentered centered; do
    if [ $mode = uncentered ]; then CEN="-qVarCenters 0"; else CEN=""; fi
    out=cbt-time-$c-$mode
    [ "${RUN_ORIGINAL_MODELS:-0}" = 1 ] || continue
    fit_needed $out || continue
    3dLME -prefix $out -jobs $J -mask mask_striatum_gp_gm.nii.gz -model 'group*sinceFirstScan' \
      -qVars sinceFirstScan $CEN -ranEff '~1' -SS_type 3 -num_glt 7 \
      -gltLabel 1 'CBT' -gltCode 1 'group : 1*CBT' \
      -gltLabel 2 'notCBT' -gltCode 2 'group : 1*notCBT' \
      -gltLabel 3 'sinceFirstScan' -gltCode 3 'sinceFirstScan' \
      -gltLabel 4 'sinceFirstScan-CBT' -gltCode 4 'group : 1*CBT sinceFirstScan :' \
      -gltLabel 5 'sinceFirstScan-notCBT' -gltCode 5 'group : 1*notCBT sinceFirstScan :' \
      -gltLabel 6 'CBT-minus-notCBT' -gltCode 6 'group : 1*CBT -1*notCBT' \
      -gltLabel 7 'CBT-minus-notCBT-int-time' -gltCode 7 'group : 1*CBT -1*notCBT sinceFirstScan :' \
      -dataTable @datatable_$c.txt > log_$out.txt 2>&1 || fit_failed log_$out.txt
  done
done
