#!/usr/bin/env python3
"""Format Supplemental Tables S4-S8 cell text from result CSVs (original or label-fix), and compare with the doc.
3-decimal p-value variant, NZMEAN inputs (revised_sample_labelfix/nzmean). Usage: python3 -I build_supp_tables_p3.py <original|labelfix> <supp fulltext dump>   https://hpc.nih.gov/AGENTS.md"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import sys, re, json, pandas as pd, numpy as np
P=REV_DIR + "/"; L=P+"revised_sample_labelfix/"
lab,dump=sys.argv[1:3]; out_tag=lab+"_nzmean"
if lab=="original":
    s45=pd.read_csv("s4s5_original.csv"); es=pd.read_csv(P+"imaging_effect_sizes.csv"); p5=pd.read_csv(P+"point5_baseline_adjusted/roi_baseline_adjusted_results.csv")
else:
    N=L+"nzmean/"   # NZMEAN variant: all inputs from 3dROIstats -nzmean re-extraction
    s45=pd.read_csv(N+"s4s5_nzmean.csv"); es=pd.read_csv(N+"imaging_effect_sizes.csv")
    p5=pd.read_csv(N+"point5_baseline_adjusted/roi_baseline_adjusted_results.csv")
M="\u2212"
def n(x,dp): s=f"{x:.{dp}f}"; s=s.replace("-",M); return s if s not in (M+"0."+"0"*dp,) else "0."+"0"*dp
def ci(e,lo,hi,dp): return f"{n(e,dp)} [{n(lo,dp)}, {n(hi,dp)}]"
def pf(p):
    if p<0.001: return "< .001"
    s=f"{p:.3f}" if p<0.065 else f"{p:.2f}"
    return s.lstrip("0") if s!="1.00" else "1.00"
def pb(p):
    if p<0.001: return "< .001"
    return (f"{p:.3f}" if p<0.01 else f"{p:.2f}").lstrip("0")
def p3(p): return "1" if p>=0.9995 else f"{p:.3f}".lstrip("0")
def h2(p): return f"{p:.2f}".lstrip("0") if p<0.995 else "1.00"
def _p3(p):
    if p<0.001: return "< .001"
    return "1.000" if p>=0.9995 else f"{p:.3f}".lstrip("0")
pf=pb=p3=h2=_p3   # 3-decimal p-values everywhere (2026-12-18)
names={"NAc L":"NAc_L","NAc R":"NAc_R","Caudate L":"Caudate_L","Caudate R":"Caudate_R","Putamen L":"Putamen_L","Putamen R":"Putamen_R","GP L":"GP_L","GP R":"GP_R",
       "Reported cluster, R NAc (mean)":"Clust_NAc_R","Reported cluster, L putamen (mean)":"Clust_Put_L"}
out={}
for tab,con in [("S4","consummatory"),("S5","anticipatory")]:
    for nm,r in names.items():
        x=s45[(s45.contrast==con)&(s45.roi==r)]
        if not len(x): continue
        x=x.iloc[0]
        out[(tab,nm)]=[ci(x.int,x.int_lo,x.int_hi,3),p3(x.int_p),p3(x.int_p_holm),ci(x.ba,x.ba_lo,x.ba_hi,3),p3(x.ba_p),p3(x.ba_p_holm),ci(x.non,x.non_lo,x.non_hi,3),p3(x.non_p),p3(x.non_p_holm)]
for nm,r in names.items():
    x=p5[p5.roi==r].iloc[0]; clu=r.startswith("Clust")
    out[("S6",nm)]=[f"{n(x.base_diff,2)} ({pf(x.base_p)})",ci(x.adj_diff,x.adj_lo,x.adj_hi,2),pf(x.adj_p),"—" if clu else h2(x.adj_p_holm8)]
for tab,con in [("S7","consummatory"),("S8","anticipatory")]:
    for nm,r in names.items():
        e=es[(es.contrast==con)&(es.roi==r)]
        if not len(e): continue
        g=lambda k: e[e.effect.str.startswith(k)].iloc[0]
        A=g("A group x time over 91"); A30=g("A group x time over 30"); B=g("B"); C=g("C"); clu=r.startswith("Clust")
        ph=lambda z,f: f(z.p) if clu else f"{f(z.p)} ({h2(z.p_holm8)})"
        out[(tab,nm)]=[ci(A.d,A.d_lo,A.d_hi,2),n(A30.d,2),ph(A,pf),ci(B.d,B.d_lo,B.d_hi,2),ph(B,pb),ci(C.d,C.d_lo,C.d_hi,2),ph(C,pb)]
# doc cells
cells={}; tabid={}
for l in open(dump,encoding="utf-8"):
    m=re.match(r"\[(\d+)-(\d+)\] \(T(\d+) r(\d+)c(\d+)\) (.*)",l.rstrip("\n"))
    if m: cells.setdefault(m.group(3),{}).setdefault(int(m.group(4)),{})[int(m.group(5))]=(int(m.group(1)),int(m.group(2)),m.group(6))
    t=re.match(r"\[\d+-\d+\] (?:Supplemental )?Table (S\d)\.",l)
    if t: last=t.group(1); tabid[last]=None; pending=last
    if m and 'pending' in dir() and pending and tabid.get(pending) is None: tabid[pending]=m.group(3)
diffs=[]; same=0
for (tab,nm),vals in out.items():
    T=tabid.get(tab); rows=cells.get(T,{})
    row=[r for r in rows.values() if r.get(0,(0,0,""))[2]==nm]
    if not row: print("row not found",tab,nm); continue
    row=row[0]
    for j,v in enumerate(vals,1):
        if j not in row: continue
        s,e,cur=row[j]
        if cur.strip()==v: same+=1
        else: diffs.append(dict(table=tab,row=nm,col=j,start=s,end=e,doc=cur,new=v))
print(lab,"cells equal",same,"different",len(diffs))
for d in diffs: print(f"{d['table']} {d['row']:<36} c{d['col']}: {d['doc']!r:>28} -> {d['new']!r}")
json.dump(diffs,open(f"diffs_{out_tag}.json","w"),ensure_ascii=False,indent=0)
