#!/usr/bin/env python3
"""Verify MID timings (Reviewer 2 point d) against the original E-Prime exports (MID1-*_P.xlsx / _R.xlsx).
Reads ONLY task/timing columns (never Subject, SessionDate, SessionTime, SessionStartDateTimeUtc, DataFile.Basename);
the subject number is taken from the file name solely to flag subjects in the analysis table, and is not printed.
Reports programmed durations (E-Prime attributes / .Duration) and actual durations from successive OnsetTimes (ms).
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).
Usage: python3 -I mid_eprime_timing.py <eprime_dir> <datatable.txt> <out.txt>
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

D, dt_f, out_f = sys.argv[1:4]
an = set(pd.read_csv(dt_f, sep=r"\s+").Subj.astype(str))
keep = ["Cue", "Cue.Duration", "Cue.OnsetTime", "Fixation.Duration", "Fixation.OnsetTime", "FixationTime",
        "Target.Duration", "Target.OnsetTime", "TargetDuration", "NewTargetDuration", "Blank.Duration", "Blank.OnsetTime",
        "BlankDuration", "Feedback.Duration", "Feedback.OnsetTime", "FeedbackMessage", "ISI", "ISIAdjusted",
        "ISIslide.Duration", "ISIslide.OnsetTime", "ISIslide.OffsetTime", "IsHit", "Reward", "TotalReward",
        "CurrentMeanAccuracy", "TrialCategory", "GetReady.Duration", "ScanWait.OffsetTime", "ExperimentName"]
runs, bad = [], []
for i, f in enumerate(sorted(glob.glob(os.path.join(D, "MID1-*.xlsx")))):
    sdan = re.match(r"MID1-(\d+)-", os.path.basename(f)).group(1)
    try:
        x = pd.read_excel(f, header=1, usecols=lambda c: c in keep)
    except Exception as e:
        bad.append(type(e).__name__); continue
    x["run"] = i; x["analysed_subj"] = sdan in an
    runs.append(x)
x = pd.concat(runs, ignore_index=True)
so = x.groupby("run")[["GetReady.Duration", "ScanWait.OffsetTime"]].transform(lambda s: s.ffill().bfill())
x[["GetReady.Duration", "ScanWait.OffsetTime"]] = so
t = x[x.Cue.notna() & x["Cue.OnsetTime"].notna()].copy()
L = []
def p(*a): L.append(" ".join(str(v) for v in a))
p("E-Prime files read:", x.run.nunique(), " unreadable:", len(bad), " experiment names:", t.ExperimentName.value_counts().to_dict())
for lab, d in [("ALL runs", t), ("runs of subjects in the analysis table", t[t.analysed_subj])]:
    p(f"\n######## {lab}: runs {d.run.nunique()}, trials {len(d)}")
    n = d.groupby("run").size(); p("trials per run:", n.value_counts().to_dict())
    p("cue labels:", d.Cue.value_counts().to_dict())
    p("trials per run by cue (median):", d.groupby(["run", "Cue"]).size().unstack().median().to_dict())
    p("\n-- programmed durations (ms): min / median / max / distinct values (first 12)")
    for c in ["Cue.Duration", "FixationTime", "Fixation.Duration", "TargetDuration", "Target.Duration", "BlankDuration",
              "Blank.Duration", "Feedback.Duration", "ISI", "ISIAdjusted", "ISIslide.Duration", "GetReady.Duration"]:
        if c in d:
            v = pd.to_numeric(d[c], errors="coerce").dropna()
            p(f"{c:20s} {v.min():8.0f} {v.median():8.0f} {v.max():8.0f}  n_distinct={v.nunique()}  {sorted(v.unique())[:12]}")
    p("\n-- actual durations from onset differences (ms): min / median / max")
    nxt = d.groupby("run")["Cue.OnsetTime"].shift(-1)
    act = {"cue (Fixation-Cue onset)": d["Fixation.OnsetTime"] - d["Cue.OnsetTime"],
           "fixation (Target-Fixation)": d["Target.OnsetTime"] - d["Fixation.OnsetTime"],
           "target (Blank-Target)": d["Blank.OnsetTime"] - d["Target.OnsetTime"],
           "blank (Feedback-Blank)": d["Feedback.OnsetTime"] - d["Blank.OnsetTime"],
           "feedback (ISI-Feedback)": d["ISIslide.OnsetTime"] - d["Feedback.OnsetTime"],
           "ISI (next Cue-ISI)": nxt - d["ISIslide.OnsetTime"],
           "whole trial (next Cue-Cue)": nxt - d["Cue.OnsetTime"]}
    for k, v in act.items():
        v = v.dropna(); p(f"{k:28s} {v.min():8.0f} {v.median():8.0f} {v.max():8.0f}")
    p("target + blank (programmed):", (d.TargetDuration + d.BlankDuration).describe()[["min", "50%", "max"]].round(0).to_dict())
    p("ISIAdjusted - ISI (ms):", (d.ISIAdjusted - d.ISI).describe()[["min", "50%", "max"]].round(0).to_dict())
    fix_isi = (d.FixationTime + d.ISIAdjusted)
    p("FixationTime + ISIAdjusted (ms):", fix_isi.describe()[["min", "50%", "max"]].round(0).to_dict())
    tr = d.assign(trial_len=d.TargetDuration + d.BlankDuration).trial_len
    p("\n-- staircase: first TargetDuration per run:", d.groupby("run").TargetDuration.first().value_counts().head().to_dict())
    p("NewTargetDuration - TargetDuration (ms):", (d.NewTargetDuration - d.TargetDuration).value_counts().head().to_dict())
    p("\n-- run length: first Cue onset after scanner trigger (ms), median:",
      (d.groupby("run")["Cue.OnsetTime"].min() - d.groupby("run")["ScanWait.OffsetTime"].first()).median())
    end = d.groupby("run")["ISIslide.OffsetTime"].max() - d.groupby("run")["ScanWait.OffsetTime"].first()
    p("last ISI offset after trigger (s): median", round(end.median() / 1000, 1), "min", round(end.min() / 1000, 1), "max", round(end.max() / 1000, 1))
    p("\n-- feedback messages:", d.FeedbackMessage.value_counts().to_dict())
    p("Reward values:", d.Reward.value_counts().to_dict())
    p("final TotalReward per run: min / median / max", d.groupby("run").TotalReward.last().describe()[["min", "50%", "max"]].to_dict())
    p("hit rate by cue:", d.groupby("Cue").IsHit.apply(lambda s: round(pd.to_numeric(s, errors="coerce").mean(), 3)).to_dict(),
      " IsHit values:", d.IsHit.value_counts().head().to_dict())
open(out_f, "w").write("\n".join(L) + "\n"); print("\n".join(L))
