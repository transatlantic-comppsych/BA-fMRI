#!/usr/bin/env python3
"""Inventory MFQ-SF available in BIDS sessions.tsv beyond the analysed scan visits (Point 4 extension).
Dates are read only to compute day offsets from each subject's first analysed scan; no dates are printed or written.
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).
Usage: python3 -I later_visits_inventory.py <datatable.txt> <bids_dir> <out.csv>
"""
import sys
import pandas as pd
dt_f, B, out_f = sys.argv[1:4]
dt = pd.read_csv(dt_f, sep=r"\s+")
dt[["sub", "ses"]] = dt.InputFile.str.extract(r"(sub-\d+)_(ses-\w+?)_task")
cols = ["session_id", "acq_date", "s_mfq_date", "s_mfq_tot", "p_mfq_tot", "s_shaps_tot", "inpatient"]
rows = []
for s in dt["sub"].unique():
    S = pd.read_csv(f"{B}/{s}/{s}_sessions.tsv", sep="\t", usecols=cols, dtype=str, na_values=["n/a", ""])
    S["sub"] = s
    S["ses"] = "ses-" + S.session_id.str.replace("^ses-", "", regex=True)
    rows.append(S)
S = pd.concat(rows, ignore_index=True)
for c in ["acq_date", "s_mfq_date"]:
    S[c] = pd.to_datetime(S[c], errors="coerce")
first = dt[dt.sinceFirstScan == 0][["sub", "ses", "Subj", "group"]]
S = S.merge(first[["sub", "Subj", "group"]], on="sub")
f0 = S.merge(first[["sub", "ses"]], on=["sub", "ses"]).groupby("sub").acq_date.first()
S["scan_day0"] = S["sub"].map(f0)
S["mfq_day"] = (S.s_mfq_date.fillna(S.acq_date) - S.scan_day0).dt.days
S["analysed_scan"] = S.set_index(["sub", "ses"]).index.isin(dt.set_index(["sub", "ses"]).index)
lastscan = dt.groupby("sub").sinceFirstScan.max()
S["last_analysed_day"] = S["sub"].map(lastscan)
S["s_mfq_tot"] = pd.to_numeric(S.s_mfq_tot, errors="coerce")
S["inpatient"] = pd.to_numeric(S.inpatient, errors="coerce")
m = S[S.s_mfq_tot.notna() & S.mfq_day.notna()].copy()
m = m.drop_duplicates(["sub", "mfq_day", "s_mfq_tot"])
print("subjects with day-0 scan date found:", f0.notna().sum(), "of", first["sub"].nunique())
print("sessions rows:", len(S), " with self MFQ:", len(m))
m["when"] = pd.cut(m.mfq_day - m.last_analysed_day, [-1e5, -1, 0.5, 1e5], labels=["before/within", "at last scan", "after last analysed scan"])
m.loc[m.mfq_day < 0, "when"] = "before/within"
print("\nMFQ rows by group, timing relative to analysed scans, inpatient:")
print(pd.crosstab([m.group, m.when], m.inpatient.fillna(-1)).to_string())
later = m[(m.mfq_day > m.last_analysed_day) & (m.mfq_day > 0)]
print("\nlater (after last analysed scan) MFQ: subjects per group:", later.groupby("group")["sub"].nunique().to_dict())
print("later MFQ days since first scan, by group:")
print(later.groupby("group").mfq_day.describe().round(0).to_string())
print("\nlater MFQ count per subject by group:")
print(later.groupby(["group", "sub"]).size().groupby("group").describe().round(1).to_string())
# MFQ rows between day 0 and last analysed scan that are not analysed scans (extra interim visits)
mid = m[(m.mfq_day > 0) & (m.mfq_day < m.last_analysed_day) & ~m.analysed_scan]
print("\ninterim non-analysed MFQ (between first and last analysed scan):", mid.groupby("group").size().to_dict())
pre = m[m.mfq_day < 0]
print("MFQ before first analysed scan:", pre.groupby("group").size().to_dict())
m[["Subj", "group", "session_id", "mfq_day", "s_mfq_tot", "inpatient", "analysed_scan", "last_analysed_day"]].to_csv(out_f, index=False)
