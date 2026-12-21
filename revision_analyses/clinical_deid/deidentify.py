"""De-identify MASTER_DATABASE_CLINICAL/BEHAVIOURAL.xlsx (HIPAA Safe-Harbor style).
Follows Biowulf agent instructions (https://hpc.nih.gov/AGENTS.md): run via Slurm.
Never prints data values; log contains only column names and counts.
Rules:
 - keep SDAN (study code) as the participant key; drop rows with no SDAN
 - drop direct identifiers / staff names / specimen ids by column-name pattern
 - all dates -> integer days since participant reference date
   (earliest Clinical_Visit_Date for that SDAN across BOTH files; fallback earliest date of any kind)
 - time-of-day-only values -> HH:MM string
 - string columns kept only if categorical: <=25 unique, max len <=40, no date-like text,
   and every value occurs >=3 times (otherwise dropped as possible free text)
 - mixed numeric/string columns (>=80% numeric) -> numeric, strings set to NA
 - Age >89 capped at 90
 - KEEP_STR category-code columns kept as strings; c_blood_* dropped
 - year 3021 typo -> 2021; dates with truncated years (year<100, true year unrecoverable) -> NA
"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import re, sys, datetime as dt
import numpy as np, pandas as pd

SRC = CLINICAL_DIR
FILES = {"CLINICAL": f"{SRC}/MASTER_DATABASE_CLINICAL.xlsx",
         "BEHAVIOURAL": f"{SRC}/MASTER_DATABASE_BEHAVIOURAL.xlsx"}
ID = "SDAN"
DROP_PAT = re.compile(
    r"(^|_)(first_name|last_name|initials?|dob|birth|dawba_id|plusid|irta|tracker|"
    r"clinician|clinicians|clin_name|rater|interviewer|examiner|staff|address|phone|email|mrn|ssn|zip|"
    r"insurance|box_id|label|tube_location|name|names|notes?|othernotes|comments?|descrip|describe)(_|$|\d)",
    re.I)
DROP_EXACT = {"FIRST_NAME", "LAST_NAME", "Initials", "DAWBA_ID", "PLUSID", "IRTA_tracker",
              "Primary_clinician", "DOB", "QC_tracker_tab_no"}
KEEP_STR = {"Participant_Type", "Participant_Type2", "Clinical_Visit_Type", "Clinical_Visit_Code",
            "Clinical_Visit_Number", "Task_Visit_Type", "Protocol", "c_cgi_week",
            "c_ksadsdx_dx_detailed", "c_ksadsdx_primary_dx"}  # verified category codes (dx fields: all values match DataDictionary labels)
DROP_PREFIX = ("c_blood_",)  # specimen tracking; not needed, contains tube labels/colours
DATE_NAME = re.compile(r"date|dob", re.I)
DATE_TXT = re.compile(r"\b\d{1,2}[/.-]\d{1,2}[/.-]\d{2,4}\b|\b(?:19|20)\d{2}[/.-]\d{1,2}[/.-]\d{1,2}\b|"
                      r"\b(?:jan|feb|mar|apr|may|jun|jul|aug|sep|sept|oct|nov|dec)[a-z]*\.?\s+\d{1,2}\b", re.I)
log = []
def L(*a): log.append(" ".join(str(x) for x in a))

def to_dt(s):
    """Coerce a Series to datetime64 (NaT where impossible). Handles datetime objs, strings, excel serials."""
    out = pd.Series(pd.NaT, index=s.index, dtype="datetime64[ns]")
    nn = s.dropna()
    if nn.empty: return out
    isdt = nn.map(lambda v: isinstance(v, (dt.datetime, dt.date, pd.Timestamp)) and not isinstance(v, dt.time))
    fixed = nn[isdt].map(lambda v: v.replace(year=2021) if getattr(v, "year", 0) == 3021 else v)
    out.loc[nn.index[isdt]] = pd.to_datetime(fixed, errors="coerce")
    rest = nn[~isdt]
    num = pd.to_numeric(rest, errors="coerce")
    ser = num[(num > 10000) & (num < 80000)]
    out.loc[ser.index] = pd.to_datetime("1899-12-30") + pd.to_timedelta(ser, unit="D")
    txt = rest[num.isna()].astype(str)
    if len(txt):
        out.loc[txt.index] = pd.to_datetime(txt, errors="coerce")
    return out

raw = {}
for k, f in FILES.items():
    df = pd.read_excel(f, sheet_name=0, engine="openpyxl", dtype=object)
    L(f"[{k}] read rows={len(df)} cols={df.shape[1]}")
    nid = df[ID].isna().sum()
    df = df[df[ID].notna()].copy()
    L(f"[{k}] dropped rows without {ID}: {nid}")
    raw[k] = df

# participant reference dates (in memory only)
refs = []
for k, df in raw.items():
    d = to_dt(df["Clinical_Visit_Date"]) if "Clinical_Visit_Date" in df else None
    refs.append(pd.DataFrame({ID: df[ID].astype(str), "d": d}))
ref = pd.concat(refs).dropna().groupby(ID)["d"].min()

for k, df in raw.items():
    out = {}
    sd = df[ID].astype(str)
    reasons = {"specimen": [], "identifier": [], "free_text": [], "date_text_in_strings": [], "all_empty": []}
    dated, timed, mixed = [], [], []
    # fallback reference: earliest date of any column, per SDAN
    fallback = {}
    for c in df.columns:
        col = df[c]
        if c == ID:
            out[c] = col; continue
        if c in KEEP_STR:
            out[c] = col.where(col.isna(), col.astype(str).str.strip()); continue
        if str(c).startswith(DROP_PREFIX):
            reasons.setdefault("specimen", []).append(c); continue
        if c in DROP_EXACT or DROP_PAT.search(str(c)):
            reasons["identifier"].append(c); continue
        nn = col.dropna()
        if nn.empty:
            reasons["all_empty"].append(c); continue
        # datetime / time detection
        has_time = nn.map(lambda v: isinstance(v, dt.time)).any()
        has_dt = nn.map(lambda v: isinstance(v, (dt.datetime, dt.date, pd.Timestamp)) and not isinstance(v, dt.time)).any()
        if DATE_NAME.search(str(c)) or has_dt:
            d = to_dt(col)
            # pure time-of-day stored as 1899/1900 datetimes
            if d.notna().any() and (d.dropna().dt.year <= 1900).all() and not DATE_NAME.search(str(c)):
                out[c] = d.dt.strftime("%H:%M"); timed.append(c); continue
            out[c] = d; dated.append(c)
            nconv = d.notna().sum(); nlost = nn.shape[0] - nconv
            if nlost: L(f"[{k}] date col {c}: {nlost} non-null values unparseable -> NA")
            continue
        if has_time:
            out[c] = col.map(lambda v: v.strftime("%H:%M") if isinstance(v, dt.time) else np.nan)
            timed.append(c); continue
        num = pd.to_numeric(nn, errors="coerce")
        frac = num.notna().mean()
        if frac == 1:
            out[c] = pd.to_numeric(col, errors="coerce"); continue
        if frac >= 0.8:
            out[c] = pd.to_numeric(col, errors="coerce"); mixed.append((c, int(num.isna().sum()))); continue
        s = nn.astype(str).str.strip()
        vc = s.value_counts()
        if s.str.contains(DATE_TXT).any():
            reasons["date_text_in_strings"].append(c); continue
        if len(vc) > 25 or s.str.len().max() > 40 or (vc < 3).any():
            reasons["free_text"].append(c); continue
        out[c] = col.where(col.isna(), col.astype(str).str.strip())
    res = pd.DataFrame(out)
    # convert dates to day offsets
    anyd = pd.concat([res[c] for c in dated], axis=1).min(axis=1) if dated else pd.Series(pd.NaT, index=res.index)
    fb = pd.DataFrame({ID: sd, "d": anyd}).dropna().groupby(ID)["d"].min()
    r = sd.map(ref).fillna(sd.map(fb))
    nref_fb = sd[~sd.isin(ref.index)].nunique()
    for c in dated:
        res[c] = (res[c] - pd.to_datetime(r)).dt.days.astype("Int64")
    ren = {c: re.sub(r"(?i)date", "day", c) + ("" if re.search("(?i)date", c) else "_day") for c in dated}
    res = res.rename(columns=ren)
    if "Age_at_visit" in res:
        a = pd.to_numeric(res["Age_at_visit"], errors="coerce"); ncap = (a > 89).sum()
        res["Age_at_visit"] = a.clip(upper=90); L(f"[{k}] ages capped >89: {ncap}")
    outf = f"{SRC}/MASTER_DATABASE_{k}_deidentified.csv"
    res.to_csv(outf, index=False)
    L(f"[{k}] wrote {outf} rows={len(res)} cols={res.shape[1]} participants={sd.nunique()}")
    L(f"[{k}] participants using fallback reference (no Clinical_Visit_Date): {nref_fb}")
    L(f"[{k}] date columns -> days since participant reference ({len(dated)}), renamed date->day:")
    L("   " + ", ".join(ren[c] for c in dated))
    L(f"[{k}] time-of-day columns kept as HH:MM ({len(timed)}): " + ", ".join(timed))
    L(f"[{k}] mixed numeric cols, non-numeric entries set NA ({len(mixed)}): " + ", ".join(f"{c}({n})" for c, n in mixed))
    for kk, v in reasons.items():
        L(f"[{k}] DROPPED {kk} ({len(v)}): " + ", ".join(map(str, v)))
open(f"{SRC}/deidentification_log.txt", "w").write("\n".join(log) + "\n")
print("done")
