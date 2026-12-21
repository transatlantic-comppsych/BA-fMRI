#!/usr/bin/env python3
"""Build the BA-fMRI supplemental tables for the public CAT-D data repository (CATD-study).

Only participants who already have data in the CAT-D repository (SDAN present in any of its clinical, behavioural
or DAWBA CSVs) are included; other participants did not agree to public sharing. No dates are written: all timing
is in day offsets, and days_in_study uses the CAT-D repository's own day scale.

The tables hold the analysis inputs that are not in CAT-D or in the BA-fMRI code: the scan list and per-scan values
used by the models (group, time variables, MFQ at scan, medication, QC), per-scan ROI/cluster PSC, MFQ series
aligned to scans, MID trial events, and the clinical records used for the clinician-rated outcomes.

Usage: python3 -I build_catd_supplement.py <catd_dir> [<out_dir>]   (default out_dir: <catd_dir>/BA-fMRI_supplement)
Prints only counts and checks, never individual values. Biowulf agent guidance: ../AGENTS_biowulf.md
"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR  # noqa: E402
import os, re, sys
import numpy as np, pandas as pd

if len(sys.argv) < 2:
    sys.exit(__doc__)
CATD = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(CATD, "BA-fMRI_supplement")
os.makedirs(OUT, exist_ok=True)
L = f"{REV_DIR}/revised_sample_labelfix"
BIDS = f"{MID_SHARE_DIR}/data/bids_defaced_eshift"
sid = lambda s: s.astype(str).str.replace(r"\.0$", "", regex=True).str.replace(r"\D", "", regex=True)

# ---------- participants with public CAT-D data
catd_files = {f: pd.read_csv(f"{CATD}/{f}", low_memory=False)
              for f in ("clinical_database.csv", "behavioural_database.csv", "DAWBA_database.csv")}
for d in catd_files.values():
    d["S"] = sid(d.SDAN)
SHARE = set().union(*[set(d.S) for d in catd_files.values()])

# ---------- scan list (label-fix analysis sample) with BIDS session/run
def datatable(con):
    d = pd.read_csv(f"{L}/3dlme_rerun/datatable_{con}.txt", sep=r"\s+")
    m = d.InputFile.str.extract(r"sub-(\d+)/ses-([^/]+)/run-(\d+)/")
    d["S"], d["ses"], d["run"] = m[0], m[1], m[2].astype(int)
    assert (d.S == d.Subj.astype(str)).all()
    return d
dt = {c: datatable(c) for c in ("consummatory", "anticipatory")}
assert (dt["consummatory"][["S", "ses", "run"]].values == dt["anticipatory"][["S", "ses", "run"]].values).all()
D = dt["consummatory"]
n_all_subj, n_all_scan = D.S.nunique(), len(D)

op_lf = pd.read_csv(f"{L}/outpatient_deidentified.csv"); op_or = pd.read_csv(f"{REV_DIR}/outpatient_deidentified.csv")
for o in (op_lf, op_or):
    o["S"], o["ses"], o["run"] = o.SDAN.astype(str), o.session.astype(str), o.runname.astype(int)
key = ["S", "ses", "run"]
op = op_lf.merge(op_or[key + ["sinceFirstScan"]].rename(columns={"sinceFirstScan": "sfs_orig"}), on=key, validate="1:1")
S = D[key + ["group", "smfq", "sinceFirstScan", "InputFile"]].merge(op, on=key, how="left", validate="1:1",
                                                                     suffixes=("", "_op"))
assert S.SDAN.notna().all() and (S.sinceFirstScan == S.sinceFirstScan_op).all()
assert ((S.group == "CBT") == (S.hasOutpatientScan.astype(str).str.upper().isin(["TRUE", "1"]))).all()
scan_day = S["acq_date.x_days_from_first"].astype(int)   # days since the participant's first analysed scan (exact)

# ---------- scan day on the CAT-D days_in_study scale.
# The scan table and CAT-D share self-report scores with exact day offsets: for each participant, the offset is the
# one that places the most (day, score) pairs of the MFQ and SCARED used at each scan on identical CAT-D records
# (CAT-D measure day = days_in_study - <measure>_TDiff). Left blank unless that offset is unique and supported by >= 2 pairs.
C = catd_files["clinical_database.csv"]
ev = {}
for val, td, tag in (("s_mfq_tot", "s_mfq_TDiff", "m"), ("s_scared_tot", "s_scared_TDiff", "s")):
    c = C[C[val].notna() & C[td].notna()]
    for s, d, v in zip(c.S, (c.days_in_study - c[td]).astype(int), c[val].astype(float).round(2)):
        ev.setdefault((s, tag, v), set()).add(d)
offset, support = {}, {}
for s, g in S.groupby("S"):
    pairs = [(int(d) + 0, round(float(v), 2), "m") for d, v in zip(g.s_mfq_date_to_use_days_from_first, g.s_mfq_tot_to_use)
             if pd.notna(d) and pd.notna(v)]
    pairs += [(int(d), round(float(v), 2), "s") for d, v in zip(g.s_scared_date_days_from_first, g.s_scared_tot)
              if pd.notna(d) and pd.notna(v)]
    cand = {}
    for d, v, t in set(pairs):
        for e in ev.get((s, t, v), ()):
            cand[e - d] = cand.get(e - d, 0) + 1
    if cand:
        best = max(cand.values()); tops = [o for o, n in cand.items() if n == best]
        if len(tops) == 1 and best >= 2:
            offset[s], support[s] = tops[0], (best, len(set(pairs)))
S["days_in_study"] = [int(d + offset[s]) if s in offset else pd.NA for s, d in zip(S.S, scan_day)]

# ---------- medication flags at each scan (BIDS sessions.tsv; duplicates collapsed with max, as medication_table.py)
meds = ["antidepressants", "antipsychotics", "antianxiety", "ADHD_medication", "anticonvulsants", "other", "no_meds"]
M = pd.concat([pd.read_csv(f"{BIDS}/sub-{s}/sub-{s}_sessions.tsv", sep="\t", usecols=["session_id", "med_source"] + meds,
                           dtype=str).assign(S=s) for s in sorted(S.S.unique())])
M["ses"] = M.session_id.str.replace("^ses-", "", regex=True)
M = M.groupby(["S", "ses"], as_index=False).agg({**{c: lambda x: x.astype(float).max() for c in meds}, "med_source": "first"})
S = S.drop(columns=["antidepressants", "antipsychotics"]).merge(M, on=["S", "ses"], how="left", validate="m:1")

# ---------- scan QC
Q = pd.read_csv(f"{REV_DIR}/scan_dvars.csv")
Q["S"], Q["ses"], Q["run"] = Q["sub"].str[4:], Q.ses.str[4:], Q.run.str[4:].astype(int)
qc = ["n_vols", "mean_fd", "max_fd", "mean_dvars", "max_dvars", "mean_std_dvars", "max_std_dvars"]
S = S.merge(Q[key + qc], on=key, how="left", validate="1:1")

# ---------- assemble the scan table (CAT-D participants only)
deriv = f"{MID_SHARE_DIR}/data/derivatives/"
assert S.InputFile.str.startswith(deriv).all()
scans = pd.DataFrame({
    "SDAN": S.S.astype(int), "group": np.where(S.group == "CBT", "BA", "non-BA"),
    "bids_session": S.ses, "bids_run": S.run, "scanner": S.scanner,
    "Task_Visit_Type": S.Task_Visit_Type, "Clinical_Visit_Type": S.Clinical_Visit_Type,
    "age_years": np.floor(S.Age_at_visit.astype(float)).astype("Int64"),
    "days_in_study": S.days_in_study, "scan_day": scan_day,
    "sinceFirstScan": S.sinceFirstScan, "sinceFirstScan_original": S.sfs_orig,
    "mfq_at_scan": S.smfq, "mfq_day_minus_scan_day": S.s_mfq_date_to_use_days_from_first - scan_day,
    "scared_at_scan": S.s_scared_tot, "scared_day_minus_scan_day": S.s_scared_date_days_from_first - scan_day,
    **{c: S[c].astype("Int64") for c in meds}, "med_source": S.med_source,
    **{c: S[c] for c in qc},
    # path in the OpenNeuro ds004627 derivatives (fitlins_mid/ layout)
    "fitlins_map": ("fitlins_mid/sub-" + S.S.astype(str) + "/ses-" + S.ses.astype(str) + "/func/sub-" + S.S.astype(str)
                    + "_ses-" + S.ses.astype(str) + "_task-mid_run-" + S.run.astype(str)
                    + "_space-MNI152NLin2009cAsym_contrast-{contrast}_stat-effect_statmap.nii.gz"),
})
keep = S.S.isin(SHARE).values
scans = scans[keep].reset_index(drop=True)

# ---------- per-scan ROI and cluster PSC (non-zero-voxel means; rows follow the datatables)
roi = []
for con in ("consummatory", "anticipatory"):
    r = pd.read_csv(f"{L}/nzmean/roi7_psc_{con}.tsv", sep="\t")
    assert (r.Subj.astype(str).values == dt[con].S.values).all() and (r.sinceFirstScan.values == dt[con].sinceFirstScan.values).all()
    if con == "consummatory":
        cl = pd.read_csv(f"{L}/nzmean/point5_baseline_adjusted/roi_clust_psc_consummatory.tsv", sep="\t")
        assert (cl.Subj.values == r.Subj.values).all() and np.allclose(cl[r.columns[4:]].values, r[r.columns[4:]].values, equal_nan=True)
        r = cl
    r.insert(0, "contrast", con)
    r.insert(1, "bids_run", dt[con].run.values); r.insert(1, "bids_session", dt[con].ses.values)
    roi.append(r[r.Subj.astype(str).isin(SHARE)])
roi = pd.concat(roi, ignore_index=True).rename(columns={"Subj": "SDAN"})
roi["group"] = roi.group.map({"CBT": "BA", "notCBT": "non-BA"})
roi = roi[["SDAN", "group", "bids_session", "bids_run", "contrast", "sinceFirstScan", "smfq"] +
          [c for c in roi.columns if c not in ("SDAN", "group", "bids_session", "bids_run", "contrast", "sinceFirstScan", "smfq")]]
roi = roi.rename(columns={"smfq": "mfq_at_scan"})

# ---------- MFQ series used by the MFQ sensitivity analyses
ba = pd.read_csv(f"{L}/point4_mfq_baselinerule/ba_session_mfq_aligned_combined.csv")
ba = ba[ba.SDAN.astype(str).isin(SHARE)].copy(); ba["group"] = ba.group.map({"CBT": "BA", "notCBT": "non-BA"}).fillna(ba.group)
fu = pd.read_csv(f"{L}/point4_mfq_baselinerule/sessions_mfq_days.csv")
fu = fu[fu.Subj.astype(str).isin(SHARE)].rename(columns={"Subj": "SDAN"}).copy()
fu["group"] = fu.group.map({"CBT": "BA", "notCBT": "non-BA"}).fillna(fu.group)

# ---------- MID trial events for every run of the analysed sessions (reaction-time model joins on SDAN + session)
E = pd.read_csv(f"{NEDA_DIR}/CBT-for-paper/combinedEvents.csv", low_memory=False)
sess = set(zip(scans.SDAN.astype(str), scans.bids_session))
E = E[[(str(a), str(b)) in sess for a, b in zip(E.SDAN, E.session)]].reset_index(drop=True)

# ---------- clinical records used for clinician-rated, functional and process outcomes
CL = pd.read_csv(f"{CLINICAL_DIR}/MASTER_DATABASE_CLINICAL_deidentified.csv", low_memory=False)
CL["S"] = sid(CL.SDAN)
ccols = (["Clinical_Visit_day", "Clinical_Visit_Type",
          "c_ksadsdx_day", "c_ksadsdx_visit_type", "c_ksadsdx_treatment_week_no", "c_ksadsdx_dx_detailed",
          "c_cgi_day", "c_cgi_severity", "c_cgi_global", "c_cdrs_day"]
         + [c for c in CL.columns if re.match(r"^c_cdrs_([1-9]|1[0-7])_", c)]
         + ["c_cgas_day", "c_cgas_score", "s_srsors_day", "s_srsors_relationship", "s_srsors_goals_topics",
            "s_srsors_approach", "s_srsors_overall", "s_baexpout_day"])
analysed = set(D.S) & SHARE
clin = CL.loc[CL.S.isin(analysed), ["S"] + ccols].rename(columns={"S": "SDAN"})
clin.insert(1, "group", clin.SDAN.map(D.groupby("S").group.first()).map({"CBT": "BA", "notCBT": "non-BA"}))
clin["SDAN"] = clin.SDAN.astype(int)
clin = clin.sort_values(["SDAN", "Clinical_Visit_day"], kind="stable").reset_index(drop=True)
# check: the visit-day scale is CAT-D's days_in_study (each visit row should exist in CAT-D with the same day and type)
ck = clin.assign(S=clin.SDAN.astype(str))[["S", "Clinical_Visit_day", "Clinical_Visit_Type"]].dropna().drop_duplicates()
cv = C[["S", "days_in_study", "Clinical_Visit_Type"]].dropna().drop_duplicates()
same_scale = ck.merge(cv, left_on=["S", "Clinical_Visit_day", "Clinical_Visit_Type"],
                      right_on=["S", "days_in_study", "Clinical_Visit_Type"], how="left").days_in_study.notna().mean()

# ---------- write
tables = {"ba_fmri_scans.csv": scans, "ba_fmri_roi_psc.csv": roi, "ba_fmri_ba_session_mfq.csv": ba,
          "ba_fmri_followup_mfq.csv": fu, "ba_fmri_mid_events.csv": E, "ba_fmri_clinical_records.csv": clin}
for f, t in tables.items():
    assert not [c for c in t.columns if re.search(r"(^|_)date", c.lower())], f"date column in {f}"
    assert set(t.SDAN.astype(str)) <= SHARE, f"non-shared participant in {f}"
    t.to_csv(os.path.join(OUT, f), index=False)
    print(f"{f}: {len(t)} rows, {t.shape[1]} columns, {t.SDAN.nunique()} participants")
g = scans.drop_duplicates("SDAN").group.value_counts().to_dict()
print(f"analysis sample {n_all_subj} participants / {n_all_scan} scans; in CAT-D: {scans.SDAN.nunique()} ({g}) / {len(scans)} scans")
n_off = sum(s in offset for s in analysed)
print(f"days_in_study assigned for {n_off}/{len(analysed)} participants; support pairs min {min(v[0] for k, v in support.items() if k in analysed)}; "
      f"participants with all pairs matched {sum(v[0] == v[1] for k, v in support.items() if k in analysed)}")
print(f"clinical visit rows found in CAT-D with identical days_in_study and visit type: {same_scale:.1%}")
