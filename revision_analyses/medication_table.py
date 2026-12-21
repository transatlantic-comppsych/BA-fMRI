#!/usr/bin/env python3
"""Medication use by group (Reviewer 2 point 7) from BIDS sessions.tsv medication flags.
Reads only session_id and medication columns (no dates). Counts at each subject's first analysed scan
(as Table 1) and at any analysed scan. Fisher's exact test per class.
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).
Usage: python3 -I medication_table.py <datatable.txt> <bids_dir> <out.csv>
"""
import sys

import pandas as pd
from scipy.stats import fisher_exact

dt_f, B, out_f = sys.argv[1:4]
dt = pd.read_csv(dt_f, sep=r"\s+")
dt[["sub", "ses"]] = dt.InputFile.str.extract(r"(sub-\d+)_(ses-\w+?)_task")
meds = ["antidepressants", "antipsychotics", "antianxiety", "ADHD_medication", "anticonvulsants", "other", "no_meds"]
S = pd.concat([pd.read_csv(f"{B}/{s}/{s}_sessions.tsv", sep="\t", usecols=["session_id", "med_source"] + meds, dtype=str).assign(sub=s)
               for s in dt["sub"].unique()], ignore_index=True)
S["ses"] = "ses-" + S.session_id.str.replace("^ses-", "", regex=True)
dup = S[S.duplicated(["sub", "ses"], keep=False)]
for (sb, se), g in dup.groupby(["sub", "ses"]):
    print(f"duplicate session rows {sb} {se}: differing columns {[c for c in meds if g[c].nunique() > 1]}; collapsed with max (yes if any row says yes)")
S = S.groupby(["sub", "ses"], as_index=False).agg({**{c: lambda x: x.astype(float).max() for c in meds}, "med_source": "first"})
m = dt.merge(S, on=["sub", "ses"], how="left")
print("analysed scans:", len(m), " missing medication rows:", m[meds[0]].isna().sum())
print("med_source at analysed scans:", m.med_source.value_counts().to_dict())
for c in meds:
    m[c] = m[c].astype(float)
first = m.sort_values("sinceFirstScan").drop_duplicates("Subj")
ever = m.groupby(["Subj", "group"])[meds].max().reset_index()
res = []
for lab, d in [("first analysed scan", first), ("any analysed scan", ever)]:
    for c in meds:
        a = d[d.group == "notCBT"][c]; b = d[d.group == "CBT"][c]
        tab = [[int(a.sum()), int((a == 0).sum())], [int(b.sum()), int((b == 0).sum())]]
        res.append(dict(timepoint=lab, medication=c, nonBA_yes=tab[0][0], nonBA_n=len(a), BA_yes=tab[1][0], BA_n=len(b),
                        nonBA_pct=round(100 * a.mean(), 1), BA_pct=round(100 * b.mean(), 1), fisher_p=fisher_exact(tab)[1]))
R = pd.DataFrame(res); R.to_csv(out_f, index=False)
print(R.round(3).to_string(index=False))
