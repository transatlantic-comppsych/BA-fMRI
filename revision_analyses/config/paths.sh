# Configurable roots for the revision analyses (bash). Override any of them by exporting the variable first
# (for sbatch: sbatch --export=ALL,REV_DIR=... script.sh). Defaults are the Biowulf locations used for the revision.
: "${REV_DIR:=/data/MBDU/ainielsond/claude_help_with_CBT_paper}"   # analysis inputs/outputs
: "${MID_SHARE_DIR:=/data/MBDU/mid_share}"                          # BIDS, fMRIPrep, FitLins
: "${NEDA_DIR:=/data/MBDU/neda}"                                    # original paper inputs
: "${CLINICAL_DIR:=/data/MBDU/ainielsond/CBT_clinical_analsysis}"  # de-identified clinical DBs
: "${BA_FMRI_DIR:=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"   # this repository (default: where this file is)
export REV_DIR MID_SHARE_DIR NEDA_DIR CLINICAL_DIR BA_FMRI_DIR
