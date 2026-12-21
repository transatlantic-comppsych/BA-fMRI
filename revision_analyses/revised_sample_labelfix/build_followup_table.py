#!/usr/bin/env python3
"""Point-5 follow-up table: each follow-up consummatory map with the same subject's day-0 map as voxelwise covariate.
Usage: python3 -I build_followup_table.py <datatable_consummatory.txt> <out.txt>. See ../AGENTS_biowulf.md"""
import sys
import pandas as pd
d = pd.read_csv(sys.argv[1], sep=r"\s+")
b = d[d.sinceFirstScan == 0].set_index("Subj").InputFile
f = d[(d.sinceFirstScan > 0) & d.Subj.isin(b.index)].copy()
f["baseline"] = f.Subj.map(b)
f[["Subj", "group", "sinceFirstScan", "baseline", "InputFile"]].to_csv(sys.argv[2], sep=" ", index=False)
print(len(f), "follow-up rows,", f.Subj.nunique(), "subjects")
