# Configurable roots for the revision analyses (bash). Override any of them by exporting the variable first
# (for sbatch: sbatch --export=ALL,REV_DIR=... script.sh). Defaults are the Biowulf locations used for the revision.
: "${REV_DIR:=/data/MBDU/ainielsond/claude_help_with_CBT_paper}"   # analysis inputs/outputs
: "${MID_SHARE_DIR:=/data/MBDU/mid_share}"                          # BIDS, fMRIPrep, FitLins
: "${NEDA_DIR:=/data/MBDU/neda}"                                    # original paper inputs
: "${CLINICAL_DIR:=/data/MBDU/ainielsond/CBT_clinical_analsysis}"  # de-identified clinical DBs
: "${BA_FMRI_DIR:=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"   # this repository (default: where this file is)
export REV_DIR MID_SHARE_DIR NEDA_DIR CLINICAL_DIR BA_FMRI_DIR
case "$REV_DIR$NEDA_DIR$BA_FMRI_DIR" in *[[:space:]]*)
  echo "ERROR: REV_DIR, NEDA_DIR and the repository path must not contain spaces (AFNI data tables are space-separated)" >&2; exit 1;; esac

# need_tools MODULES COMMAND...: load the Lmod modules where Lmod exists (Biowulf), then check the commands are on PATH
need_tools() {
  local mods=$1 c; shift
  if command -v module >/dev/null 2>&1; then module load $mods >/dev/null 2>&1 || true; fi
  for c in "$@"; do
    command -v "$c" >/dev/null 2>&1 || { echo "ERROR: $c not found on PATH (needs: $mods)" >&2; exit 1; }
  done
}

# fit_needed PREFIX: true if the 3dLME model has to be fitted. If its output already exists, EXISTING decides:
# reuse (keep it), refit (delete it and fit again), or unset (stop, so old results are neither reused nor lost silently)
fit_needed() {
  [ -e "$1+tlrc.HEAD" ] || return 0
  case "${EXISTING:-}" in
    reuse) echo "reusing existing $PWD/$1+tlrc"; return 1;;
    refit) echo "refitting $1"; rm -f "$1"+tlrc.HEAD "$1"+tlrc.BRIK "$1"+tlrc.BRIK.gz; return 0;;
    *) echo "ERROR: $PWD/$1+tlrc already exists. Set EXISTING=refit to replace it (e.g. after the inputs changed)," >&2
       echo "       EXISTING=reuse to keep it, or use a new REV_DIR." >&2; exit 1;;
  esac
}

# fit_failed LOG: report a failed 3dLME call and stop
fit_failed() { echo "ERROR: 3dLME failed; end of $PWD/$1:" >&2; tail -n 15 "$1" >&2; exit 1; }
