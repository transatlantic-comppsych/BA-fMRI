"""Configurable roots for the revision analyses (Python). Override any of them with an environment variable.
Defaults are the Biowulf locations used for the revision."""
import os
REV_DIR = os.environ.get("REV_DIR", "/data/MBDU/ainielsond/claude_help_with_CBT_paper")        # analysis inputs/outputs
MID_SHARE_DIR = os.environ.get("MID_SHARE_DIR", "/data/MBDU/mid_share")                         # BIDS, fMRIPrep, FitLins
NEDA_DIR = os.environ.get("NEDA_DIR", "/data/MBDU/neda")                                        # original paper inputs
CLINICAL_DIR = os.environ.get("CLINICAL_DIR", "/data/MBDU/ainielsond/CBT_clinical_analsysis")   # de-identified clinical DBs
BA_FMRI_DIR = os.environ.get("BA_FMRI_DIR", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))  # this repository
