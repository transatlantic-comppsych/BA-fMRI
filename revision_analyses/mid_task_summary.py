#!/usr/bin/env python3
"""Summarise MID task structure (trials, cue types, phase durations, rewards) from the BIDS events files
of the scans in the 3dLME data table. Reads only task event files (no clinical data).
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).
Usage: python3 -I mid_task_summary.py <datatable.txt> <bids_dir> <out_prefix>
"""
import re
import sys

import pandas as pd

dt, bids, out = sys.argv[1:4]
paths = pd.read_csv(dt, sep=r"\s+")["InputFile"]
ev = []
for p in paths:
    s, ses, run = re.search(r"(sub-\d+)_(ses-\w+?)_task-mid_(run-\d+)", p).groups()
    e = pd.read_csv(f"{bids}/{s}/{ses}/func/{s}_{ses}_task-mid_{run}_events.tsv", sep="\t", na_values="n/a")
    e["scan"] = f"{s}_{ses}_{run}"
    ev.append(e)
e = pd.concat(ev, ignore_index=True)
print("scans:", e.scan.nunique())
tr = e.drop_duplicates(["scan", "trial_number"])
per = tr.groupby("scan").size()
print("trials per run: min", per.min(), "median", per.median(), "max", per.max())
print("\ntrials per run by cue_type (median, min-max):")
c = tr.groupby(["scan", "cue_type"]).size().unstack(fill_value=0)
print(c.agg(["median", "min", "max"]).T.to_string())
print("\nphase durations (s):")
print(e.groupby("trial_phase")["duration"].describe()[["count", "mean", "min", "50%", "max"]].round(3).to_string())
print("\ntrial_type x cue_type counts (all scans):")
print(pd.crosstab(e[e.trial_phase == "Cue"].trial_type, e[e.trial_phase == "Cue"].cue_type).to_string())
fb = e[e.trial_phase.str.contains("Feedback", case=False, na=False)]
print("\nreward values on feedback events by cue_type:")
print(pd.crosstab(fb.cue_type, fb.reward).to_string())
first = e.groupby("scan").onset.min(); last = e.assign(end=e.onset + e.duration).groupby("scan").end.max()
print("\nrun length (s, last event end): median", round(last.median(), 1), "min", round(last.min(), 1), "max", round(last.max(), 1))
print("first onset (s): median", round(first.median(), 2))
hit = tr.groupby(["scan", "cue_type"]).is_hit.apply(lambda x: (x == "Yes").mean()).unstack()
print("\nhit rate by cue (mean across scans):"); print(hit.mean().round(3).to_string())
print("\nISI (isi_adjusted, s):"); print(tr.isi_adjusted.describe().round(3).to_string())
c.to_csv(out + "_trials_per_run.csv")
