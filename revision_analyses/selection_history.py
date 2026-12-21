#!/usr/bin/env python3
"""Reconstruct the scan-selection history by diffing successive 3dLME data-table versions in /data/MBDU/neda (read-only).
No selection code was found; this documents what changed between versions. Prints subject, group, session, day, smfq only.
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).  Usage: python3 -I selection_history.py > selection_history.txt
"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import pandas as pd
N = NEDA_DIR + "/"
v = N + "CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask"
def load(f, xls=False):
    x = pd.read_excel(f) if xls else pd.read_csv(f, sep=r"\s+")
    x["ses"] = x.InputFile.astype(str).str.extract(r"(ses-\w+?)[_/]")[0]
    x["key"] = x.Subj.astype(str) + " " + x.ses + " " + x.InputFile.astype(str).str.extract(r"(run-\d)")[0].fillna("")
    return x
T = {"A all scans (anticipatory xls, failed highlighted)": load(N + "CBT-fmriprep-v21-afni-lme-confoundsfix/compareCBTtoNot-anticipatory-highlighted-the-ones-failed.xls", True),
     "B without failed": load(N + "CBT-fmriprep-v21-afni-lme-confoundsfix/compareCBTtoNot-consummatory-wihtout-the-ones-failed.txt"),
     "B2 forafnirunMFQ (Jun 2022)": load(v + "/forafnirunMFQ_consummatory_compareCBTtoNot.txt"),
     "C corrected (final, 153)": load(v + "-corrected/forafnirunMFQ_consummatory_compareCBTtoNot-corrected.txt"),
     "D without two CBT cases": load(v + "-corrected-without-two-cbt-cases/forafnirunMFQ_consummatory_compareCBTtoNot-corrected.txt")}
for k, x in T.items(): print(k, len(x), "rows", x.Subj.nunique(), "subj", x.groupby("group").size().to_dict())
ks = list(T)
for a, b in zip(ks, ks[1:]):
    A, B = T[a], T[b]; rem = A[~A.key.isin(B.key)]; add = B[~B.key.isin(A.key)]
    print(f"\n== {a} -> {b}: removed {len(rem)}, added {len(add)}")
    for lab, z in [("removed", rem), ("added", add)]:
        if len(z): print(lab + ":\n" + z[["Subj", "group", "ses", "sinceFirstScan", "smfq"]].sort_values(["group", "Subj"]).to_string(index=False))
