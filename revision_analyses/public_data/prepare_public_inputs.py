#!/usr/bin/env python3
"""Lay out the publicly released data so the revision analyses can be run outside NIH.

Public sources:
  CAT-D repository   https://github.com/transatlantic-comppsych/CATD-study  (folder BA-fMRI_supplement/)
  OpenNeuro ds004627 https://doi.org/10.18112/openneuro.ds004627.v1.2.0     (folder derivatives/)

The analysis scripts read their inputs from three roots (REV_DIR, NEDA_DIR, CLINICAL_DIR; see config/). This script
fills new folders <out>/rev, <out>/neda and <out>/clinical with the public data in the file names and formats those
scripts expect, so they can be run unchanged. The sample is every scan in ba_fmri_scans.csv (participants who agreed
to public sharing: 45 of 64 participants, 105 of 153 scans), so results will differ from the published ones.

Usage: python3 -I prepare_public_inputs.py <CATD-study dir> <ds004627 derivatives dir> <out dir>
Then:  export REV_DIR=<out>/rev NEDA_DIR=<out>/neda CLINICAL_DIR=<out>/clinical   (printed at the end)
Needs pandas and AFNI (3dcopy). Biowulf agent guidance: ../AGENTS_biowulf.md
"""
import os, shutil, subprocess, sys
import pandas as pd

if len(sys.argv) != 4:
    sys.exit(__doc__)
CATD, DERIV, OUT = (os.path.abspath(p) for p in sys.argv[1:])
for p in (DERIV, OUT):
    if any(ch.isspace() for ch in p):
        sys.exit(f"Path contains a space: {p}\nAFNI data tables are space-separated; use folders without spaces.")
SUP = f"{CATD}/BA-fMRI_supplement"
REV, NEDA, CLIN = f"{OUT}/rev", f"{OUT}/neda", f"{OUT}/clinical"
LF = f"{REV}/revised_sample_labelfix"
NEDA_TAB = f"{NEDA}/CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask-corrected"
for d in (f"{REV}/3dlme_rerun", f"{LF}/3dlme_rerun", f"{LF}/point4_mfq_baselinerule", f"{NEDA}/CBT-for-paper", NEDA_TAB, CLIN):
    os.makedirs(d, exist_ok=True)
GROUP = {"BA": "CBT", "non-BA": "notCBT"}     # group labels used by the analysis code

scans = pd.read_csv(f"{SUP}/ba_fmri_scans.csv")
scans["grp"] = scans.group.map(GROUP)
missing = [f for f in scans.fitlins_map for c in ("anticipatory", "consummatory")
           if not os.path.exists(f"{DERIV}/{f.format(contrast=c)}")]
assert not missing, f"{len(missing)} first-level maps not found under {DERIV}, e.g. {missing[0]}"

# ---------- 3dLME data tables (label-fix timing for the analyses; original timing for the legacy NEDA_DIR copy)
for c in ("anticipatory", "consummatory"):
    for timecol, path in (("sinceFirstScan", f"{LF}/3dlme_rerun/datatable_{c}.txt"),
                          ("sinceFirstScan_original", f"{NEDA_TAB}/forafnirunMFQ_{c}_compareCBTtoNot-corrected.txt")):
        t = pd.DataFrame({"Subj": scans.SDAN, "smfq": scans.mfq_at_scan, "sinceFirstScan": scans[timecol],
                          "group": scans.grp,
                          "InputFile": [f"{DERIV}/{f.format(contrast=c)}" for f in scans.fitlins_map]})
        t.to_csv(path, sep=" ", index=False)
        if c == "consummatory" and timecol == "sinceFirstScan":
            t.to_csv(f"{LF}/clinical_table.txt", sep=" ", index=False)

# ---------- scan/visit tables read by the MFQ and reaction-time models
for timecol, path in (("sinceFirstScan", f"{LF}/outpatient_deidentified.csv"),
                      ("sinceFirstScan_original", f"{REV}/outpatient_deidentified.csv")):
    pd.DataFrame({"SDAN": scans.SDAN, "session": scans.bids_session, "sinceFirstScan": scans[timecol],
                  "hasOutpatientScan": scans.group == "BA", "s_mfq_tot_to_use": scans.mfq_at_scan,
                  "s_scared_tot": scans.scared_at_scan, "antidepressants": scans.antidepressants,
                  "antipsychotics": scans.antipsychotics, "scanner": scans.scanner,
                  "Age_at_visit": scans.age_years, "Task_Visit_Type": scans.Task_Visit_Type,
                  "Clinical_Visit_Type": scans.Clinical_Visit_Type}).to_csv(path, index=False)

b = pd.read_csv(f"{SUP}/ba_fmri_ba_session_mfq.csv")
b["group"] = b.group.map(GROUP)
b.to_csv(f"{LF}/point4_mfq_baselinerule/ba_session_mfq_aligned_combined.csv", index=False)
s = pd.read_csv(f"{SUP}/ba_fmri_followup_mfq.csv").rename(columns={"SDAN": "Subj"})
s["group"] = s.group.map(GROUP)
s.to_csv(f"{LF}/point4_mfq_baselinerule/sessions_mfq_days.csv", index=False)

# ---------- MID events (reaction-time model) and clinical records (clinical outcome scripts)
shutil.copyfile(f"{SUP}/ba_fmri_mid_events.csv", f"{NEDA}/CBT-for-paper/combinedEvents.csv")
shutil.copyfile(f"{SUP}/ba_fmri_clinical_records.csv", f"{CLIN}/MASTER_DATABASE_CLINICAL_deidentified.csv")

# ---------- masks
B = f"{DERIV}/ba_fmri"
shutil.copyfile(f"{B}/mask_striatum_gp_gm.nii.gz", f"{REV}/3dlme_rerun/mask_striatum_gp_gm.nii.gz")
shutil.copyfile(f"{B}/mask_MNI152_gm.nii.gz", f"{NEDA}/CBT-for-paper/MNI152-gm-mask.nii.gz")
for e in ("HEAD", "BRIK", "BRIK.gz"):
    p = f"{NEDA}/CBT-for-paper/caudate_putamen_nac_gp_resampled_MNI+tlrc.{e}"
    if os.path.exists(p):
        os.remove(p)
subprocess.run(["3dcopy", f"{B}/mask_caudate_putamen_nac_gp.nii.gz",
                f"{NEDA}/CBT-for-paper/caudate_putamen_nac_gp_resampled_MNI+tlrc"], check=True, capture_output=True)

print(f"public sample: {scans.SDAN.nunique()} participants ({scans.groupby('group').SDAN.nunique().to_dict()}), "
      f"{len(scans)} scans")
print(f"\nexport REV_DIR={REV} NEDA_DIR={NEDA} CLINICAL_DIR={CLIN} MID_SHARE_DIR={OUT}/not_public")
