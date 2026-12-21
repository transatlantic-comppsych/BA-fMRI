# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
# Prints only value *shapes* (digits->9, letters->a) and counts; never raw values.
import re, pandas as pd, datetime as dt
SRC=CLINICAL_DIR
def shape(v): return re.sub(r"[A-Za-z]","a",re.sub(r"\d","9",str(v)))
for k in ["CLINICAL","BEHAVIOURAL"]:
    df=pd.read_excel(f"{SRC}/MASTER_DATABASE_{k}.xlsx",dtype=object,engine="openpyxl")
    df=df[df.SDAN.notna()]
    print("=====",k)
    for c in ["c_ksadsdx_date","c_ksadsdx_epset_baseline_visit_date","c_ksads_date","c_medsclin1yr_baseline_date"]:
        if c in df:
            nn=df[c].dropna(); bad=nn[~nn.map(lambda v:isinstance(v,(dt.datetime,pd.Timestamp)))]
            bad=bad[pd.to_datetime(bad.astype(str),errors="coerce").isna()]
            print(c,"unparseable shapes:",shape_counts:=bad.map(shape).value_counts().head(8).to_dict())
    for c in ["Participant_Type","Participant_Type2","Clinical_Visit_Type","Clinical_Visit_Code","Task_Visit_Type","Protocol","c_cgi_week","Clinical_Visit_Number"]:
        if c in df:
            s=df[c].dropna().astype(str); vc=s.value_counts()
            print(c,"n_unique",len(vc),"maxlen",s.str.len().max(),"n_rare(<3)",(vc<3).sum(),"shapes:",s.map(shape).value_counts().head(10).to_dict())
    # leak scan
    out=pd.read_csv(f"{SRC}/MASTER_DATABASE_{k}_deidentified.csv",dtype=str)
    vals=set(out.drop(columns=["SDAN"]).stack().str.strip().str.lower())
    names=set()
    for c in [x for x in df.columns if re.search(r"(FIRST|LAST)_NAME",x)]:
        names|=set(df[c].dropna().astype(str).str.strip().str.lower())
    names={n for n in names if len(n)>=3}
    hit=names&vals
    print("name values present as whole cells in output:",len(hit))
    # substring scan within string cells
    strs=[v for v in vals if re.search(r"[a-z]{3,}",v)]
    sub=sum(1 for v in strs for n in names if len(n)>=4 and re.search(r"\b"+re.escape(n)+r"\b",v))
    print("string cells:",len(strs),"cells containing a name as a word:",sub)
    dob=set(pd.to_datetime(df.DOB,errors="coerce").dropna().dt.strftime("%Y-%m-%d"))
    print("DOB strings in output:",len(dob&vals))
    dl=[v for v in vals if re.search(r"\b\d{1,2}[/.-]\d{1,2}[/.-]\d{2,4}\b|\b(19|20)\d{2}-\d{2}-\d{2}",v)]
    print("date-like cells in output:",len(dl),"shapes:",pd.Series([shape(v) for v in dl]).value_counts().head(5).to_dict() if dl else {})
