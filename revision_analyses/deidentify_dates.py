#!/usr/bin/env python3
"""Make a copy of a CSV with exact dates coarsened to month (YYYY-MM).

For every column whose name contains "date" (case-insensitive):
  * <col>_days_from_first : days from that subject's earliest Clinical_Visit_Date
    (or earliest date in any date column if that column is missing). Computed from the
    exact dates BEFORE coarsening, so within-subject timing stays exact.
  * <col> itself is replaced with YYYY-MM (truncated to month, not rounded).

Never prints date values: only column names and counts.
Follows Biowulf agent guidance (https://hpc.nih.gov/AGENTS.md).

Usage: python3 -I deidentify_dates.py <input.csv> <output.csv> [--id-col SDAN] [--no-offsets]
"""
import argparse
import sys

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--id-col", default="SDAN")
    ap.add_argument("--anchor-col", default="Clinical_Visit_Date")
    ap.add_argument("--no-offsets", action="store_true", help="only coarsen dates; no day-offset columns")
    a = ap.parse_args()
    if a.input == a.output:
        sys.exit("Refusing to overwrite the input file.")

    df = pd.read_csv(a.input, dtype=str, keep_default_na=False, na_values=[""])
    date_cols = [c for c in df.columns if "date" in c.lower()]
    if not date_cols:
        sys.exit("No columns with 'date' in the name; nothing done.")

    parsed = {}
    for c in date_cols:
        p = pd.to_datetime(df[c], errors="coerce")
        n_in, n_ok = df[c].notna().sum(), p.notna().sum()
        print(f"{c}: {n_in} non-empty, {n_ok} parsed as dates")
        if n_ok < n_in:
            print(f"  WARNING: {n_in - n_ok} non-empty values in {c} did not parse; they will be blanked.")
        parsed[c] = p

    if not a.no_offsets:
        if a.id_col not in df.columns:
            sys.exit(f"ID column {a.id_col!r} not found; use --id-col or --no-offsets.")
        if a.anchor_col in parsed:
            anchor = parsed[a.anchor_col].groupby(df[a.id_col]).transform("min")
        else:
            allmin = pd.concat(parsed.values(), axis=1).min(axis=1)
            anchor = allmin.groupby(df[a.id_col]).transform("min")
        for c in date_cols:
            df[c + "_days_from_first"] = (parsed[c] - anchor).dt.days.astype("Int64")

    for c in date_cols:
        df[c] = parsed[c].dt.strftime("%Y-%m")

    # drop an unnamed pandas/R index column if present
    df = df.loc[:, [c for c in df.columns if c not in ("", "Unnamed: 0")]]
    df.to_csv(a.output, index=False)
    print(f"Wrote {len(df)} rows, {df.shape[1]} columns to {a.output}")


if __name__ == "__main__":
    main()
