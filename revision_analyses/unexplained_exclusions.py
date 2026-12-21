#!/usr/bin/env python3
"""Audit: MID sessions that pass QC (usable & not excluded) but are absent from the final 153-scan table.
Reads (read-only): QC csv, neda table versions, BIDS sessions.tsv. Dates used only to compute day offsets; never printed.
Prints subject, group, session, day offset, MFQ, inpatient flag, and table-history status only.
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).
Usage: python3 -I unexplained_exclusions.py > unexplained_exclusions.txt
"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import os
import pandas as pd
N = NEDA_DIR + "/"
v = N + "CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask"
BIDS = MID_SHARE_DIR + "/data/bids_defaced_eshift"
QC = MID_SHARE_DIR + "/notebooks/merged_qc_fmriprep_v21.0.0.csv"


def load(f, xls=False):
    x = pd.read_excel(f) if xls else pd.read_csv(f, sep=r"\s+")
    x["ses"] = x.InputFile.astype(str).str.extract(r"(ses-\w+?)[_/]")[0]
    return x


T = {"A": load(N + "CBT-fmriprep-v21-afni-lme-confoundsfix/compareCBTtoNot-anticipatory-highlighted-the-ones-failed.xls", True),
     "B": load(N + "CBT-fmriprep-v21-afni-lme-confoundsfix/compareCBTtoNot-consummatory-wihtout-the-ones-failed.txt"),
     "B2": load(v + "/forafnirunMFQ_consummatory_compareCBTtoNot.txt"),
     "C": load(v + "-corrected/forafnirunMFQ_consummatory_compareCBTtoNot-corrected.txt")}
grp = pd.concat(T.values()).drop_duplicates("Subj").set_index("Subj").group
final = set(zip(T["C"].Subj, T["C"].ses))

q = pd.read_csv(QC, dtype=str)
q = q[q.task == "mid"].copy()
q["Subj"] = q.subject.str.replace("sub-", "").astype(int)
q["ses"] = "ses-" + q.session.str.replace("^ses-", "", regex=True)
q["ok"] = (q.usable == "True") & (q.exclude == "False")
s = q.groupby(["Subj", "ses"]).agg(ok=("ok", "any"), max_fd=("max_fd", lambda x: pd.to_numeric(x).min())).reset_index()

print("QC MID subjects:", s.Subj.nunique(), "| in any neda table:", s.Subj.isin(grp.index).sum() and s[s.Subj.isin(grp.index)].Subj.nunique())
out = s[s.Subj.isin(grp.index)].copy()
out["group"] = out.Subj.map(grp)
out["in_final"] = [(a, b) in final for a, b in zip(out.Subj, out.ses)]
for k, x in T.items():
    out["in_" + k] = [(a, b) in set(zip(x.Subj, x.ses)) for a, b in zip(out.Subj, out.ses)]

# MFQ and day offsets from sessions.tsv (relative to subject's earliest MID QC session)
rows = []
for sub in out.Subj.unique():
    f = f"{BIDS}/sub-{sub}/sub-{sub}_sessions.tsv"
    if not os.path.exists(f):
        continue
    S = pd.read_csv(f, sep="\t", dtype=str, usecols=lambda c: c in ["session_id", "acq_date", "s_mfq_tot", "inpatient"], na_values=["n/a", ""])
    S["Subj"] = sub
    S["ses"] = "ses-" + S.session_id.str.replace("^ses-", "", regex=True)
    rows.append(S)
S = pd.concat(rows)
S["acq_date"] = pd.to_datetime(S.acq_date, errors="coerce")
out = out.merge(S[["Subj", "ses", "acq_date", "s_mfq_tot", "inpatient"]], on=["Subj", "ses"], how="left")
d0 = out[out.ok].groupby("Subj").acq_date.min()
out["day_from_first_usable"] = (out.acq_date - out.Subj.map(d0)).dt.days
out = out.drop(columns="acq_date")

miss = out[out.ok & ~out.in_final].sort_values(["group", "Subj", "day_from_first_usable"])
fin_subj = set(T["C"].Subj)
miss["subj_in_final"] = miss.Subj.isin(fin_subj)
print(f"\nUsable MID sessions (study subjects): {out.ok.sum()} | in final: {(out.ok & out.in_final).sum()} | usable but not in final: {len(miss)}")
print("final rows failing QC here:", (out.in_final & ~out.ok).sum())
cols = ["Subj", "group", "ses", "day_from_first_usable", "s_mfq_tot", "inpatient", "subj_in_final", "in_A", "in_B", "in_B2"]
print(miss[cols].to_string(index=False))
fmiss = T["C"][[(a, b) not in set(zip(out.Subj, out.ses)) for a, b in zip(T["C"].Subj, T["C"].ses)]]
print("\nfinal rows with no MID QC row:", len(fmiss))
others = sorted(set(s.Subj) - set(grp.index))
print("\nQC MID subjects never in any neda table:", len(others))
