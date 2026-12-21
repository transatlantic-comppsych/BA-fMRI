#!/usr/bin/env python3
"""Label-fix-only sample (author decision, Dec 2026). Writes ONLY inside revised_sample_labelfix/; originals untouched.
Single change vs the original 153-scan sample:
  sub-24065 (BA): ses-v1 is BA session 1 (o1) and defines day 0. Its v1 scan failed fMRIPrep QC, so it stays out of
  imaging; no scans are added or removed. All 24065 times shift by +35 d (o4: day 0 -> day 35), as for 23810 whose
  failed BA session 1 (v4o1) already defines day 0. No MFQ-only baseline is added for the point-4 sensitivity models
  (baseline = MFQ at a day-0 analysed scan, as before); the Figure 1 model (CBT_mfq2.R style) handles baselines itself.
Inputs are the de-identified project copies (day offsets only, no dates). See ../AGENTS_biowulf.md
"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import pandas as pd

P = REV_DIR
L = f"{P}/revised_sample_labelfix"
SUB, SHIFT = 24065, 35
log = []
import os
for _d in ("3dlme_rerun", "point4_mfq_baselinerule"): os.makedirs(f"{L}/{_d}", exist_ok=True)


def shift(df, subcol, cols, mask=None):
    i = df[subcol] == SUB
    if mask is not None:
        i &= mask
    for c in cols:
        df.loc[i, c] = df.loc[i, c] + SHIFT
    return int(i.sum())


for c in ["consummatory", "anticipatory"]:
    d = pd.read_csv(f"{P}/3dlme_rerun/datatable_{c}.txt", sep=r"\s+")
    n = shift(d, "Subj", ["sinceFirstScan"])
    d.to_csv(f"{L}/3dlme_rerun/datatable_{c}.txt", sep=" ", index=False)
    if c == "consummatory":
        d.to_csv(f"{L}/clinical_table.txt", sep=" ", index=False)
    log.append(f"datatable_{c}: {len(d)} scans ({d.groupby('group').size().to_dict()}); 24065 rows shifted: {n}; "
               f"day-0 scans: {d[d.sinceFirstScan == 0].groupby('group').size().to_dict()}")

o = pd.read_csv(f"{P}/outpatient_deidentified.csv")
n = shift(o, "SDAN", ["sinceFirstScan"])
o.to_csv(f"{L}/outpatient_deidentified.csv", index=False)
log.append(f"outpatient_deidentified: {len(o)} visits; 24065 rows shifted: {n}")

b = pd.read_csv(f"{P}/point4_mfq/ba_session_mfq_aligned_combined.csv")
n = shift(b, "SDAN", ["days"])
shift(b, "SDAN", ["sinceFirstScan"], b.source == "scan")
b.to_csv(f"{L}/point4_mfq_baselinerule/ba_session_mfq_aligned_combined.csv", index=False)
log.append(f"ba_session_mfq_aligned_combined: {len(b)} rows; 24065 rows shifted: {n}")

s = pd.read_csv(f"{P}/point4_mfq/sessions_mfq_days.csv")
n = shift(s, "Subj", ["mfq_day", "last_analysed_day"])
s.to_csv(f"{L}/point4_mfq_baselinerule/sessions_mfq_days.csv", index=False)
log.append(f"sessions_mfq_days: {len(s)} rows; 24065 rows shifted: {n}")

# ROI and cluster PSC tables are no longer copied from the original sample: they are re-extracted from the
# label-fix datatables with non-zero means by nzmean/extract_nzmean.py (2026-12-18 cleanup).

open(f"{L}/CHANGES.txt", "w").write(__doc__ + "\n" + "\n".join(log) + "\n")
print("\n".join(log))
