#!/usr/bin/env python3
"""Max DVARS / std_DVARS / FD for the analysed MID runs, from fMRIPrep v21 confounds (confounds_fix rerun if present).
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).  Usage: python3 -I scan_dvars.py <datatable.txt> <out.csv>
"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import os, re, sys
import pandas as pd
dt_f, out_f = sys.argv[1:3]
D = MID_SHARE_DIR + "/data/derivatives/fmriprep/"
dt = pd.read_csv(dt_f, sep=r"\s+")
rows = []
for _, r in dt.iterrows():
    s, ses, run = re.search(r"(sub-\d+)_(ses-\w+?)_task-mid_(run-\d+)", r.InputFile).groups()
    src = None
    for v in ["fmriprep_v21.0.0_confounds_fix", "fmriprep_v21.0.0"]:
        f = f"{D}{v}/{s}/out/{s}/{ses}/func/{s}_{ses}_task-mid_{run}_desc-confounds_timeseries.tsv"
        if os.path.exists(f): src = v; break
    if src is None: rows.append(dict(sub=s, ses=ses, run=run, group=r.group, source="missing")); continue
    c = pd.read_csv(f, sep="\t", usecols=["dvars", "std_dvars", "framewise_displacement"])
    rows.append(dict(sub=s, ses=ses, run=run, group=r.group, day=r.sinceFirstScan, source=src, n_vols=len(c),
                     max_dvars=c.dvars.max(), mean_dvars=c.dvars.mean(), max_std_dvars=c.std_dvars.max(),
                     mean_std_dvars=c.std_dvars.mean(), max_fd=c.framewise_displacement.max(), mean_fd=c.framewise_displacement.mean()))
R = pd.DataFrame(rows); R.to_csv(out_f, index=False)
print("runs:", len(R), " sources:", R.source.value_counts().to_dict())
cols = ["max_dvars", "mean_dvars", "max_std_dvars", "mean_std_dvars", "max_fd", "mean_fd"]
print("\nacross runs (min / median / 90% / max):")
print(R[cols].quantile([0, .5, .9, 1]).T.round(2).to_string())
print("\nby group (median of per-run max; overall max):")
print(R.groupby("group")[cols].agg(["median", "max"]).round(2).T.to_string())
print("\nrun with highest max DVARS:", R.loc[R.max_dvars.idxmax(), ["sub", "ses", "run", "group", "max_dvars", "max_std_dvars", "max_fd"]].to_dict())
print("run with highest max std_DVARS:", R.loc[R.max_std_dvars.idxmax(), ["sub", "ses", "run", "group", "max_dvars", "max_std_dvars", "max_fd"]].to_dict())
print("\ntop 5 runs by max std_DVARS:"); print(R.nlargest(5, "max_std_dvars")[["sub", "ses", "run", "group", "max_dvars", "max_std_dvars", "max_fd", "mean_fd"]].round(2).to_string(index=False))
