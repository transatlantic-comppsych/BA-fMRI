#!/usr/bin/env python3
"""Re-extract per-scan ROI and cluster mean PSC using only non-zero voxels (3dROIstats -nzmean).
Reason (code review 2026-12-18): first-level maps have zero-valued (no-coverage) voxels, mostly in NAc and more often
in BA scans; plain means averaged these zeros in. Same masks and scans as the label-fix datatables (row order follows datatable_<contrast>.txt).
(The one-off comparison with the superseded plain-mean tables is recorded in extract_nzmean_vs_plainmean.log.)
Writes only inside revised_sample_labelfix/nzmean/. Biowulf agent guidance: ../../AGENTS_biowulf.md"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, MID_SHARE_DIR, NEDA_DIR, CLINICAL_DIR, BA_FMRI_DIR  # noqa: E402,F401
import os, sys, subprocess, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
P=REV_DIR; L=f"{P}/revised_sample_labelfix"; N=f"{L}/nzmean"
MASKS={"rois":f"{P}/roi_masks/rois_2mm_gm.nii.gz","gp":f"{P}/roi_masks/gp_2mm_gm.nii.gz",
       "clust":os.environ.get("CLUSTER_MAP") or f"{L}/3dlme_rerun/clust_map_consummatory_labelfix.nii.gz"}  # CLUSTER_MAP: use another map (labels must be 1 = right NAc, 2 = left putamen)
if not os.path.exists(MASKS["clust"]): sys.exit(f"cluster map not found: {MASKS['clust']} (no surviving clusters? set CLUSTER_MAP to the published map)")
def stats(f,mask,flag):
    o=subprocess.run(["3dROIstats","-quiet","-nomeanout",flag,"-mask",mask,f],capture_output=True,text=True,check=True).stdout
    return [float(x) for x in o.split()]
def one(f, masks):
    r={}
    for k in masks:
        r[k+"_nzmean"]=stats(f,MASKS[k],"-nzmean"); r[k+"_nzvox"]=stats(f,MASKS[k],"-nzvoxels")
    return r
cnt=subprocess.run(["3dROIstats","-quiet","-nomeanout","-nzvoxels","-mask",MASKS["rois"],MASKS["rois"]],capture_output=True,text=True).stdout.split()
tot={"rois":[float(x) for x in cnt]}
tot["gp"]=[float(x) for x in subprocess.run(["3dROIstats","-quiet","-nomeanout","-nzvoxels","-mask",MASKS["gp"],MASKS["gp"]],capture_output=True,text=True).stdout.split()]
tot["clust"]=[float(x) for x in subprocess.run(["3dROIstats","-quiet","-nomeanout","-nzvoxels","-mask",MASKS["clust"],MASKS["clust"]],capture_output=True,text=True).stdout.split()]
import os; os.makedirs(f"{N}/point5_baseline_adjusted", exist_ok=True)
cols8=["NAc_L","NAc_R","Caudate_L","Caudate_R","Putamen_L","Putamen_R","GP_L","GP_R"]
log=[f"mask voxel counts: rois {tot['rois']} gp {tot['gp']} clust {tot['clust']}"]
for con in ["consummatory","anticipatory"]:
    dt=pd.read_csv(f"{L}/3dlme_rerun/datatable_{con}.txt",sep=r"\s+")
    masks=["rois","gp"]+(["clust"] if con=="consummatory" else [])
    with ThreadPoolExecutor(8) as ex: res=list(ex.map(lambda f: one(f,masks), dt.InputFile))
    out=dt[["Subj","smfq","sinceFirstScan","group"]].copy()
    v=np.array([r["rois_nzmean"]+r["gp_nzmean"] for r in res]); out[cols8]=v
    nz=np.array([r["rois_nzvox"]+r["gp_nzvox"] for r in res]); full=np.array(tot["rois"]+tot["gp"])
    frac0=1-nz/full
    for i,c in enumerate(cols8):
        log.append(f"{con} {c}: scans with zero voxels {int((frac0[:,i]>0).sum())}/153; mean zero fraction BA {frac0[dt.group=='CBT',i].mean():.3f} nonBA {frac0[dt.group=='notCBT',i].mean():.3f}; max {frac0[:,i].max():.3f}")
    out.to_csv(f"{N}/roi7_psc_{con}.tsv",sep="\t",index=False)
    if con=="consummatory":
        cl=np.array([r["clust_nzmean"] for r in res]); cz=1-np.array([r["clust_nzvox"] for r in res])/np.array(tot["clust"])
        o2=out.copy(); o2["Clust_NAc_R"]=cl[:,0]; o2["Clust_Put_L"]=cl[:,1]
        for j,c in enumerate(["Clust_NAc_R","Clust_Put_L"]):
            log.append(f"cluster {c}: scans with zero voxels {int((cz[:,j]>0).sum())} (BA {int((cz[dt.group=='CBT',j]>0).sum())})")
        o2.to_csv(f"{N}/point5_baseline_adjusted/roi_clust_psc_consummatory.tsv",sep="\t",index=False)
open(f"{N}/extract_nzmean.log","w").write("\n".join(log)+"\n"); print("\n".join(log))
