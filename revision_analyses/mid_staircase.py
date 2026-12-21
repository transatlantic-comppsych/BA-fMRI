#!/usr/bin/env python3
"""Infer the MID adaptive target-duration rule from BIDS events (Reviewer 2 point d).
For each run and cue type, looks at how target duration changes after a hit vs a miss.
For a weighted up/down staircase, equilibrium accuracy = step_after_miss / (step_after_miss + step_after_hit).
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).
Usage: python3 -I mid_staircase.py <datatable.txt> <bids_dir>
"""
import re
import sys

import pandas as pd

dt, B = sys.argv[1:3]
ev = []
for p in pd.read_csv(dt, sep=r"\s+")["InputFile"]:
    s, ses, run = re.search(r"(sub-\d+)_(ses-\w+?)_task-mid_(run-\d+)", p).groups()
    e = pd.read_csv(f"{B}/{s}/{ses}/func/{s}_{ses}_task-mid_{run}_events.tsv", sep="\t", na_values="n/a")
    ev.append(e.assign(scan=f"{s}_{ses}_{run}"))
e = pd.concat(ev, ignore_index=True)
t = e[e.trial_phase == "Target"][["scan", "trial_number", "cue_type", "duration", "is_hit"]].sort_values(["scan", "trial_number"])
# next target duration: within same cue type, and regardless of cue type
for key, lab in [(["scan", "cue_type"], "next trial of same cue"), (["scan"], "next trial (any cue)")]:
    t["next_dur"] = t.groupby(key).duration.shift(-1)
    t["delta_ms"] = ((t.next_dur - t.duration) * 1000).round(0)
    print(f"\n== change in target duration to {lab} (ms), by outcome")
    print(t.dropna(subset=["delta_ms"]).groupby("is_hit").delta_ms.describe()[["count", "mean", "50%", "min", "max"]].round(1).to_string())
    print(pd.crosstab(t.is_hit, t.delta_ms).loc[:, lambda x: x.sum() > 50].to_string())
print("\nfirst target duration per run:", t.groupby("scan").duration.first().round(3).value_counts().head().to_dict())
print("overall hit rate:", round((t.is_hit == "Yes").mean(), 3))
print("hit rate by run quartile of trials:")
t["q"] = pd.cut(t.trial_number, 4, labels=False)
print(t.groupby("q").is_hit.apply(lambda x: round((x == "Yes").mean(), 3)).to_string())

# Rule check: does the next target step depend on running accuracy (current_mean_accuracy) vs a set point?
a = e[e.trial_phase == "Target"][["scan", "trial_number", "duration", "current_mean_accuracy", "is_hit"]].sort_values(["scan", "trial_number"])
a["step"] = ((a.groupby("scan").duration.shift(-1) - a.duration) * 1000).round(0)
a = a.dropna(subset=["step"])
a["accbin"] = (a.current_mean_accuracy * 100 // 2 * 2).astype(int)
print("\n== share of next-step = -10 / 0 / +10 ms by running accuracy (2% bins, bins with >=100 trials)")
tab = pd.crosstab(a.accbin, a.step, normalize="index").round(2)
print(tab[pd.crosstab(a.accbin, a.step).sum(axis=1) >= 100].to_string())
print("\nfinal running accuracy per run: median", round(e.groupby("scan").current_mean_accuracy.last().median(), 3),
      "IQR", e.groupby("scan").current_mean_accuracy.last().quantile([.25, .75]).round(3).tolist())
