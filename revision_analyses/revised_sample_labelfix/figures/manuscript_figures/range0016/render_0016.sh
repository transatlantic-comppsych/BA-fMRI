#!/bin/bash
# Figure 2 panels for the label-fix data with -func_range 0.016 (all other settings as BA-fMRI/do_chauffeur.tcsh / run_labelfix_imaging.sh).
# Biowulf agent rules: revision_analyses/AGENTS_biowulf.md. Writes only to this directory.
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
set -euo pipefail
module load afni >/dev/null 2>&1
mkdir -p ${REV_DIR}/revised_sample_labelfix/figures/manuscript_figures/range0016
cd ${REV_DIR}/revised_sample_labelfix/figures/manuscript_figures/range0016
ulay=$(@FindAfniDsetPath MNI152_2009_template.nii.gz)/MNI152_2009_template.nii.gz
@chauffeur_afni -ulay $ulay -box_focus_slices AMASK_FOCUS_ULAY \
  -olay ${REV_DIR}/revised_sample_labelfix/3dlme_rerun/cbt-time-consummatory-centered+tlrc.HEAD \
  -cbar Reds_and_Blues_Inv -func_range 0.016 -set_subbricks -1 16 17 -clusterize "-NN 2 -clust_nvox 17" -thr_olay_p2stat 0.01 \
  -thr_olay_pside bisided -olay_alpha Linear -olay_boxed Yes -opacity 9 -prefix fig2_labelfix_r0016_img_16-17 \
  -pbar_saveim fig2_labelfix_r0016_img_16-17.pbar.jpg -pbar_thr_alpha Yes -set_xhairs OFF -set_dicom_xyz -5 -11 -3 \
  -montx 1 -monty 1 -label_mode 1 -label_size 4 -do_clean
echo done
