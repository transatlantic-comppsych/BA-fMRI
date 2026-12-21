#!/bin/bash
#SBATCH --job-name=lme_labelfix --cpus-per-task=8 --mem=16g --time=04:00:00 --gres=lscratch:5
# Label-fix sample (24065 times +35 d): voxelwise group x time 3dLME (same models as ../revised_sample/run_3dlme_revised.sh),
# 3dClusterize as in the paper (|Z| > 2.5758 bisided, NN2, >= 17 voxels), then Figure 2 rendered with the settings of
# BA-fMRI/do_chauffeur.tcsh (unchanged except input/output names). The point-5 follow-up table is identical to the
# original, so that model is not rerun. Outputs only in revised_sample_labelfix/. Biowulf guidance: ../AGENTS_biowulf.md
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
set -euo pipefail
need_tools 'afni R' 3dLME 3dClusterize @chauffeur_afni R
P=${REV_DIR}; L=$P/revised_sample_labelfix; J=${SLURM_CPUS_PER_TASK:-4}
M=$P/3dlme_rerun/mask_striatum_gp_gm.nii.gz
cd $L/3dlme_rerun
for c in consummatory anticipatory; do
  for mode in centered uncentered; do
    if [ $mode = uncentered ]; then CEN="-qVarCenters 0"; else CEN=""; fi
    out=cbt-time-$c-$mode; fit_needed $out || continue
    3dLME -prefix $out -jobs $J -mask $M -model 'group*sinceFirstScan' \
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
  rm -f clust_map_${c}_labelfix.nii.gz   # 3dClusterize writes no map (and exits 0) when there are no clusters
  3dClusterize -overwrite -inset cbt-time-$c-centered+tlrc -idat 16 -ithr 17 -NN 2 -clust_nvox 17 -bisided -2.5758 2.5758 \
    -mask $M -pref_map clust_map_${c}_labelfix.nii.gz > clusters_${c}_labelfix.1D 2>&1 ||
    { echo "ERROR: 3dClusterize failed; see $PWD/clusters_${c}_labelfix.1D" >&2; exit 1; }
  [ -e clust_map_${c}_labelfix.nii.gz ] || echo "$c: no clusters survive the threshold"
done
# ---- Figure 2 (do_chauffeur.tcsh settings). Render label-fix, our original rerun, and Neda's original dataset (check).
mkdir -p $L/figures; cd $L/figures
ulay=$(@FindAfniDsetPath MNI152_2009_template.nii.gz)/MNI152_2009_template.nii.gz
render() {  # $1 overlay dataset, $2 output prefix
  @chauffeur_afni -ulay $ulay -box_focus_slices AMASK_FOCUS_ULAY -olay "$1" -cbar Reds_and_Blues_Inv \
    -func_range 0.008 -set_subbricks -1 16 17 -clusterize "-NN 2 -clust_nvox 17" -thr_olay_p2stat 0.01 \
    -thr_olay_pside bisided -olay_alpha Linear -olay_boxed Yes -opacity 9 -prefix "$2" -pbar_saveim "$2.pbar.jpg" \
    -pbar_thr_alpha Yes -set_xhairs OFF -set_dicom_xyz -5 -11 -3 -montx 1 -monty 1 -label_mode 1 -label_size 4 \
    -do_clean
}
render $L/3dlme_rerun/cbt-time-consummatory-centered+tlrc.HEAD fig2_labelfix_img_16-17
render ${BA_FMRI_DIR}/cbt-time-consummatory-mask-caudate_putamen_nac_gp_MNI152_gm_mask+tlrc.HEAD fig2_neda_original_img_16-17
echo done
