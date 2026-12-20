#!/bin/tcsh

set ulay = MNI152_2009_template.nii.gz
set olay = cbt-time-consummatory-mask-caudate_putamen_nac_gp_MNI152_gm_mask+tlrc.HEAD

# ==============================================================================

# run chauffeur:
# + clustering is on
# + transparent thresholding and outlining (boxing) is on
#   - fading is linear with thr val
# + the central slice location is set with set_dicom_xyz
# + the subbrick selectors are used to specify olay+thr vols
# + the colorbar (palettebar/pbar) is output
#   - it has alpha fading showing that transparency is applied by sep thr vol
# + can set the ulay range darker, but not necessary (commenting that out here)
# + label_mode is on, so you see the slice number in the upper left
#   - can be turned off by setting it to 0 

set opref = img_16-17
@chauffeur_afni                                                       \
    -ulay              ${ulay}                                        \
    -box_focus_slices  AMASK_FOCUS_ULAY                               \
    -olay              ${olay}                                        \
    -cbar              Reds_and_Blues_Inv                             \
    ###-ulay_range        0% 120%                                        \
    -func_range        0.008                                          \
    -set_subbricks     -1 16 17                                       \
    -clusterize        "-NN 2 -clust_nvox 17"                         \
    -thr_olay_p2stat   0.01                                           \
    -thr_olay_pside    bisided                                        \
    -olay_alpha        Linear                                         \
    -olay_boxed        Yes                                            \
    -opacity           9                                              \
    -prefix            ${opref}                                       \
    -pbar_saveim       ${opref}.pbar.jpg                              \
    -pbar_thr_alpha    Yes                                            \
    -set_xhairs        OFF                                            \
    -set_dicom_xyz     -5  -11 -3                                     \
    -montx             1                                              \
    -monty             1                                              \
    -label_mode        1                                              \
    -label_size        4
