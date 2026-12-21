# Configurable roots for the revision analyses (R). Override any of them with an environment variable,
# e.g. in ~/.Renviron. Defaults are the Biowulf locations used for the revision.
env_or <- function(var, default) { v <- Sys.getenv(var, ""); if (nzchar(v)) v else default }
REV_DIR       <- env_or("REV_DIR",       "/data/MBDU/ainielsond/claude_help_with_CBT_paper")  # analysis inputs/outputs (same layout as this folder)
MID_SHARE_DIR <- env_or("MID_SHARE_DIR", "/data/MBDU/mid_share")                              # BIDS, fMRIPrep, FitLins derivatives
NEDA_DIR      <- env_or("NEDA_DIR",      "/data/MBDU/neda")                                   # original paper inputs (masks, tables)
CLINICAL_DIR  <- env_or("CLINICAL_DIR",  "/data/MBDU/ainielsond/CBT_clinical_analsysis")      # de-identified clinical/behavioural DBs
BA_FMRI_DIR   <- env_or("BA_FMRI_DIR",   dirname(Sys.getenv("REVISION_ANALYSES_DIR", "/data/MBDU/ainielsond/BA-fMRI/revision_analyses")))  # this repository
# Run a script inside the data folder that mirrors its location in revision_analyses/, so its relative paths work.
rev_enter <- function(script_dir, root) {
  script_dir <- normalizePath(script_dir); root <- normalizePath(root)
  if (startsWith(script_dir, root)) {
    w <- file.path(REV_DIR, substring(script_dir, nchar(root) + 2))
    dir.create(w, recursive = TRUE, showWarnings = FALSE); setwd(w)
  }
}
