#!/bin/bash
# Rebuild Brainnetome striatal ROIs and extract per-scan mean PSC for the CBT/BA paper.
# Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md). Run on a compute node (sinteractive), not a login node.
# Usage: bash extract_roi_psc.sh <outdir>
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
set -euo pipefail
need_tools afni 3dcalc 3dresample 3dROIstats
OUT=${1:-$PWD}; mkdir -p "$OUT/roi_masks"; cd "$OUT/roi_masks"
P=${NEDA_DIR}/CBT-for-paper
M=$P/caudate_putamen_nac_gp_resampled_MNI+tlrc      # analysis-mask grid (2 mm MNI2009c)
GM=$P/MNI152-gm-mask.nii.gz                          # GM mask used by 3dLME
L=${NEDA_DIR}/CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask-corrected

# Labels: 1 NAc_L 2 NAc_R 3 Caudate_L 4 Caudate_R 5 Putamen_L 6 Putamen_R ; GP: 7 GP_L 8 GP_R
3dcalc -overwrite -prefix rois_1mm.nii.gz \
  -a Brainnetome_1.0::NAC_left -b Brainnetome_1.0::NAC_right \
  -c Brainnetome_1.0::vCA_left -d Brainnetome_1.0::dCA_left \
  -e Brainnetome_1.0::vCA_right -f Brainnetome_1.0::dCA_right \
  -g Brainnetome_1.0::vmPu_left -h Brainnetome_1.0::dlPu_left \
  -i Brainnetome_1.0::vmPu_right -j Brainnetome_1.0::dlPu_right \
  -expr '1*step(a)+2*step(b)+3*step(c+d)+4*step(e+f)+5*step(g+h)+6*step(i+j)'
3dcalc -overwrite -prefix gp_1mm.nii.gz -a Brainnetome_1.0::GP_left -b Brainnetome_1.0::GP_right -expr '7*step(a)+8*step(b)'
for r in rois gp; do
  3dresample -overwrite -rmode NN -master $M -input ${r}_1mm.nii.gz -prefix ${r}_2mm.nii.gz
  3dcalc -overwrite -prefix ${r}_2mm_gm.nii.gz -a ${r}_2mm.nii.gz -b $GM -expr 'a*step(b)'
done

for c in consummatory anticipatory; do
  out=$OUT/roi7_psc_$c.tsv
  echo -e "Subj\tsmfq\tsinceFirstScan\tgroup\tNAc_L\tNAc_R\tCaudate_L\tCaudate_R\tPutamen_L\tPutamen_R\tGP_L\tGP_R" > $out
  tail -n +2 $L/forafnirunMFQ_${c}_compareCBTtoNot-corrected.txt | grep -v '^\s*$' | while read su sm t g f; do
    a=$(3dROIstats -quiet -mask rois_2mm_gm.nii.gz "$f" 2>/dev/null | tr -s ' \t' '\t' | sed 's/^\t//')
    b=$(3dROIstats -quiet -mask gp_2mm_gm.nii.gz  "$f" 2>/dev/null | tr -s ' \t' '\t' | sed 's/^\t//')
    echo -e "$su\t$sm\t$t\t$g\t$a\t$b" >> $out
  done
done
