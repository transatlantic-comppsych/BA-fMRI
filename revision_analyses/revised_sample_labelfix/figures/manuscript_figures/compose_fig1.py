#!/usr/bin/env python3
"""Compose manuscript Figure 1 (plot + model table), matching the layout of the current manuscript figure.
Usage: python3 -I compose_fig1.py <label>   (reads fig1_plot_<label>.png, fig1_table_tdf_<label>.csv, fig1_meta_<label>.txt)
Table values: lmer M1, t-based CIs/p on residual df (reproduces the original figure's table exactly). https://hpc.nih.gov/AGENTS.md"""
import sys, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
lab=sys.argv[1]
rows=list(csv.DictReader(open(f"fig1_table_tdf_{lab}.csv",encoding="utf-8")))
n,obs,r2=[l.strip() for l in open(f"fig1_meta_{lab}.txt")]
W,H=2048,715; dpi=100
fig=plt.figure(figsize=(W/dpi,H/dpi),dpi=dpi); fig.patch.set_facecolor("white")
ax=fig.add_axes([0,0,750/W,1]); ax.imshow(Image.open(f"fig1_plot_{lab}.png")); ax.axis("off")
t=fig.add_axes([800/W,0,1-800/W,1]); t.set_xlim(0,1); t.set_ylim(0,1); t.axis("off")
fs=21; col={"term":0.01,"est":0.52,"ci":0.71,"p":0.91}
def y(px): return 1-px/H
t.text(0.97,y(28),"Depressive Symptoms (MFQ)",ha="right",va="center",fontsize=fs,fontweight="bold")
for yy,lw in [(55,1.2),(113,1.2),(362,1.2),(593,1.2)]: t.plot([0,1],[y(yy)]*2,color="black",lw=lw)
t.text(col["term"],y(85),"Predictors",fontsize=fs,style="italic",va="center")
for k,h in [("est","Estimates"),("ci","CI"),("p","p")]: t.text(col[k],y(85),h,fontsize=fs,style="italic",va="center",ha="center")
for i,r in enumerate(rows):
    yy=y(145+i*62); t.text(col["term"],yy,r["term"],fontsize=fs,va="center")
    t.text(col["est"],yy,r["est"].replace("-","-"),fontsize=fs,va="center",ha="center")
    t.text(col["ci"],yy,r["ci"],fontsize=fs,va="center",ha="center")
    pv=r["p"]; sig=(pv.startswith("<") or float(pv)<0.05)
    t.text(col["p"],yy,pv,fontsize=fs,va="center",ha="center",fontweight="bold" if sig else "normal")
for i,(a,b) in enumerate([("N (Participants)",n),("Observations (Number of Scans)",obs),("Marginal R$^2$ / Conditional R$^2$",r2)]):
    yy=y(450+i*58); t.text(col["term"],yy,a,fontsize=fs,va="center"); t.text(0.48,yy,b,fontsize=fs,va="center")
fig.savefig(f"Figure1_{lab}.png",dpi=dpi,facecolor="white"); print("wrote",f"Figure1_{lab}.png")
