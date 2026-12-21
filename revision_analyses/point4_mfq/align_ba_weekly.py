#!/usr/bin/env python3
"""Build a de-identified long table of BA participants' session MFQ-SF scores, timed as
days since that participant's first scan (same clock as `sinceFirstScan` in the imaging/MFQ models).

Exact dates are read only inside this script and never printed or written.
Anchor per subject = acq_date.x - sinceFirstScan (outpatient file), which recovers the
original first-scan date even for subjects whose first scan was later excluded.
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).

Usage: python3 -I align_ba_weekly.py <ba.csv> <outpatient.csv> <out.csv> <datatable_consummatory.txt>
Writes <out.csv> (BA session scores) and <out>_combined.csv (plus scan-visit scores of both groups; group labels
come from the 3dLME data table). build_labelfix_inputs.py reads point4_mfq/ba_session_mfq_aligned_combined.csv.
"""
import sys

import pandas as pd

if len(sys.argv) != 5:
    sys.exit(__doc__)
ba_f, op_f, out_f, dt_f = sys.argv[1:5]
if not out_f.endswith(".csv"):
    sys.exit("<out.csv> must end in .csv")
op = pd.read_csv(op_f, dtype=str)
op["acq"] = pd.to_datetime(op["acq_date.x"], errors="coerce")
op["anchor"] = op["acq"] - pd.to_timedelta(op["sinceFirstScan"].astype(float), unit="D")
anc = op.groupby("SDAN")["anchor"].agg(["min", "max"])
spread = (anc["max"] - anc["min"]).dt.days
print(f"anchor consistency: max within-subject spread {spread.max()} days over {len(anc)} subjects")
anchor = anc["min"]

ba = pd.read_csv(ba_f, dtype=str)
rows = []
for ver, tot, dcol in [("mfq", "s_mfq_tot", "s_mfq_date"), ("mfq1w", "s_mfq1w_tot", "s_mfq1w_date")]:
    t = ba[["SDAN", "Clinical_Visit_Type", tot, dcol]].dropna(subset=[tot, dcol]).copy()
    t["date"] = pd.to_datetime(t[dcol], errors="coerce")
    t = t.dropna(subset=["date"])
    t["days"] = (t["date"] - t["SDAN"].map(anchor)).dt.days
    t["score"] = t[tot].astype(float)
    n0 = len(t)
    t = t.drop_duplicates(subset=["SDAN", "date"])  # same questionnaire merged onto several visit rows
    print(f"{ver}: {n0} scores, {len(t)} after removing same-subject same-date duplicates, "
          f"missing anchor: {t['days'].isna().sum()}")
    t["version"] = ver
    rows.append(t[["SDAN", "Clinical_Visit_Type", "version", "days", "score"]])
out = pd.concat(rows).sort_values(["SDAN", "version", "days"])
out.to_csv(out_f, index=False)
print(f"wrote {len(out)} rows for {out.SDAN.nunique()} subjects; days range {out.days.min()} to {out.days.max()}")

# overlap with scan-visit MFQ used in the manuscript model (counts only)
op["mfqdate"] = pd.to_datetime(op["s_mfq_date_to_use"], errors="coerce")
opba = op[op.SDAN.isin(out.SDAN)]
std = ba.dropna(subset=["s_mfq_date"]).assign(d=lambda x: pd.to_datetime(x["s_mfq_date"], errors="coerce"))
keys = set(zip(std.SDAN, std.d))
print(f"BA scan-visit MFQs whose date appears among standard session MFQs: "
      f"{sum((s, d) in keys for s, d in zip(opba.SDAN, opba.mfqdate))} of {len(opba)}")

# Combined long table: scan-visit MFQ (both groups, as in the manuscript model) + BA session MFQs,
# all timed by questionnaire date relative to first scan. Written with day offsets only.
grp = pd.read_csv(dt_f, sep=r"\s+")[["Subj", "sinceFirstScan", "group"]]
gmap = dict(zip(grp.Subj.astype(str), grp.group))
sv = pd.DataFrame({"SDAN": op.SDAN, "source": "scan",
                   "sinceFirstScan": op.sinceFirstScan.astype(float),
                   "days": (op["mfqdate"] - op.SDAN.map(anchor)).dt.days,
                   "score": op["s_mfq_tot_to_use"].astype(float), "version": "mfq"})
se = out.assign(source="session", sinceFirstScan=float("nan"))[["SDAN", "source", "sinceFirstScan", "days", "score", "version"]]
comb = pd.concat([sv, se])
comb["group"] = comb.SDAN.astype(str).map(gmap)
# BA session score on the same day as a scan-visit score = same questionnaire: keep the scan row
comb = comb.sort_values("source").drop_duplicates(subset=["SDAN", "version", "days"], keep="first")
comb.sort_values(["SDAN", "version", "days"]).to_csv(out_f.replace(".csv", "_combined.csv"), index=False)
print(comb.groupby(["group", "version", "source"]).size().to_string())
