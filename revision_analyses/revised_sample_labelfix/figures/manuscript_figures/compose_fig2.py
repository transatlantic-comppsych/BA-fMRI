#!/usr/bin/env python3
"""Compose manuscript Figure 2 (label-fix sample, colour range +/-0.016) on top of the original manuscript figure.

The original Figure 2 is a hand-made composite (slice panels, labels, colour bar). Rather than rebuilding its layout,
this script edits the original image in place:
  1. placement: each slice panel's scale and pixel offset in the manuscript image, found by template-matching Neda's
     original chauffeur panels (or read from compose_inputs/placement.json, the values used for the manuscript);
  2. wherever the label-fix render differs from the original-model render (both at -func_range 0.008, from
     run_labelfix_imaging.sh), the label-fix pixel replaces the manuscript pixel  -> Figure2_labelfix.png;
  3. wherever the 0.016-range render (range0016/render_0016.sh) differs from the 0.008 label-fix render, the 0.016 pixel
     replaces it, and the colour-bar labels are redrawn (beta +/-0.016, |Z| 0-2.58) -> Figure2_labelfix_range0016.png.

Usage: python3 -I compose_fig2.py [--find-placement] [--out DIR]
Inputs (under $REV_DIR/revised_sample_labelfix/figures): fig2_labelfix_img_16-17.*.png, fig2_neda_original_img_16-17.*.png,
  manuscript_figures/range0016/fig2_labelfix_r0016_img_16-17.*.png; compose_inputs/{fig2.jpg,placement.json} next to this script;
  with --find-placement also $NEDA_DIR/CBT-for-paper/consummatory_images_chauffeur/img_16-17.*.png.
Output: DIR (default $REV_DIR/revised_sample_labelfix/figures/manuscript_figures).
Requires Python 3 with numpy, opencv (cv2) and Pillow, and Arial (regular and italic; found automatically on Linux msttcorefonts, macOS and Windows, or set ARIAL_DIR).
Biowulf agent rules: https://hpc.nih.gov/AGENTS.md"""
# --- configurable paths: config/paths.py (override roots with environment variables) ---
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(next((p for p in _pl.Path(__file__).resolve().parents if (p / "config" / "paths.py").exists()),
                             _pl.Path("/data/MBDU/ainielsond/BA-fMRI/revision_analyses")) / "config"))
from paths import REV_DIR, NEDA_DIR  # noqa: E402
import argparse, json, os, sys
import numpy as np, cv2
from PIL import Image, ImageDraw, ImageFont


def find_arial():
    """Arial regular and italic: $ARIAL_DIR, then the usual Linux (msttcorefonts), macOS and Windows locations."""
    dirs = [os.environ.get("ARIAL_DIR", ""), "/usr/local/share/fonts/msttcorefonts", "/usr/share/fonts/truetype/msttcorefonts",
            "/usr/share/fonts/msttcore", "/System/Library/Fonts/Supplemental", "/Library/Fonts", "C:/Windows/Fonts"]
    names = {"reg": ["arial.ttf", "Arial.ttf"], "ital": ["ariali.ttf", "Arial Italic.ttf", "Ariali.ttf"]}
    out = {}
    for k, ns in names.items():
        out[k] = next((os.path.join(d, n) for d in dirs if d for n in ns if os.path.exists(os.path.join(d, n))), None)
        if out[k] is None:
            sys.exit(f"Arial ({k}) not found; set ARIAL_DIR to the folder with arial.ttf / ariali.ttf")
    return out["reg"], out["ital"]

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--find-placement", action="store_true", help="recompute panel placement by template matching")
ap.add_argument("--out", default=None, help="output folder")
a = ap.parse_args()
FIG = os.path.join(REV_DIR, "revised_sample_labelfix", "figures")
MF = os.path.join(FIG, "manuscript_figures")
CI = os.path.join(os.path.dirname(os.path.abspath(__file__)), "compose_inputs")   # in this repository
OUT = a.out or MF
os.makedirs(OUT, exist_ok=True)
VIEWS = ("axi", "sag", "cor")
def rd(p):
    im = cv2.imread(p)
    if im is None: sys.exit(f"missing input: {p}")
    return im

base = rd(os.path.join(CI, "fig2.jpg"))          # original manuscript Figure 2 (2048 x 818)
H, W = base.shape[:2]

# ---- 1. panel placement: [match correlation, scale, x origin, y origin] per view
if a.find_placement:
    G = cv2.cvtColor(base, cv2.COLOR_BGR2GRAY).astype(np.float32)
    crops = {"axi": (50, 46, 338, 406), "sag": (46, 70, 394, 300), "cor": (68, 82, 322, 328)}   # brain area of each panel
    pl = {}
    for v in VIEWS:
        P = cv2.cvtColor(rd(f"{NEDA_DIR}/CBT-for-paper/consummatory_images_chauffeur/img_16-17.{v}.png"),
                         cv2.COLOR_BGR2GRAY).astype(np.float32)
        x0, y0, x1, y1 = crops[v]; T = P[y0:y1, x0:x1]; best = None
        for s in np.arange(1.78, 1.96, 0.005):
            t = cv2.resize(T, None, fx=s, fy=s, interpolation=cv2.INTER_LINEAR)
            _, mx, _, loc = cv2.minMaxLoc(cv2.matchTemplate(G, t, cv2.TM_CCOEFF_NORMED))
            if best is None or mx > best[0]: best = [float(mx), float(s), int(loc[0] - x0 * s), int(loc[1] - y0 * s)]
        pl[v] = best
    json.dump(pl, open(os.path.join(OUT, "placement_recomputed.json"), "w"))
else:
    pl = json.load(open(os.path.join(CI, "placement.json")))
for v in VIEWS: print(v, "corr %.4f scale %.3f origin x %d y %d" % tuple(pl[v]))

def transfer(img, before, after):
    """Copy the pixels where panel render `after` differs from `before` (|diff| > 8) into img, at each panel's placement."""
    out = img.astype(np.int32).copy()
    for v in VIEWS:
        _, s, ox, oy = pl[v]
        A, B = rd(before.format(v=v)), rd(after.format(v=v))
        sz = (int(round(A.shape[1] * s)), int(round(A.shape[0] * s)))
        As, Bs = [cv2.resize(x, sz).astype(np.int32) for x in (A, B)]
        x0, y0 = max(ox, 0), max(oy, 0); x1, y1 = min(ox + sz[0], W), min(oy + sz[1], H)
        b = As[y0 - oy:y1 - oy, x0 - ox:x1 - ox]; c = Bs[y0 - oy:y1 - oy, x0 - ox:x1 - ox]
        chg = np.abs(c - b).max(2) > 8
        o = out[y0:y1, x0:x1]; o[chg] = c[chg]
        print(f"  {v}: {int(chg.sum())} pixels replaced")
    return out.astype(np.uint8)

# ---- 2. label-fix results into the manuscript figure (0.008 range, as published)
print("label-fix vs original model (0.008):")
f1 = transfer(base, os.path.join(FIG, "fig2_neda_original_img_16-17.{v}.png"), os.path.join(FIG, "fig2_labelfix_img_16-17.{v}.png"))
cv2.imwrite(os.path.join(OUT, "Figure2_labelfix.png"), f1)

# ---- 3. colour range 0.016, then redraw the colour-bar labels
print("0.016 vs 0.008 range:")
f2 = transfer(f1, os.path.join(FIG, "fig2_labelfix_img_16-17.{v}.png"),
              os.path.join(MF, "range0016", "fig2_labelfix_r0016_img_16-17.{v}.png"))

def relabel_cbar(bgr, bmax, atop, alab):
    """Redraw the hand-made colour-bar labels (boxes measured on the 2048 x 818 manuscript figure)."""
    im = Image.fromarray(cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)); d = ImageDraw.Draw(im)
    A, AI = find_arial()
    def font_for_digit_height(path, h):
        for s in range(20, 80):
            f = ImageFont.truetype(path, s); bb = f.getbbox("0")
            if bb[3] - bb[1] >= h: return f
    f = font_for_digit_height(A, 29); fi = font_for_digit_height(AI, 29)
    def put(text, x, ybottom, font, anchor="ls"): d.text((x, ybottom), text, fill=(255, 255, 255), font=font, anchor=anchor)
    arr = np.array(im)
    for (x0, y0, x1, y1) in [(796, 665, 925, 702), (1176, 656, 1290, 693), (1283, 552, 1335, 588), (1326, 583, 1370, 633)]:
        ring = np.concatenate([arr[y0 - 2, x0:x1], arr[y1 + 2, x0:x1], arr[y0:y1, x0 - 2], arr[y0:y1, x1 + 2]])
        ring = ring[ring.max(1) < 60]                      # background only (ignore text/gradient)
        col = tuple(int(v) for v in np.median(ring, 0)) if len(ring) else (0, 0, 0)
        d.rectangle((x0, y0, x1, y1), fill=col)
    put(f"-{bmax}", 799, 698, f)              # left end of beta axis
    put(bmax, 1285, 689, f, anchor="rs")      # right end of beta axis (right-aligned to bar end)
    put(atop, 1285, 585, f)                   # top of transparency axis
    put("|", 1329, 629, f); put(alab, 1336, 633, fi); w = fi.getlength(alab); put("|", 1336 + w + 4, 629, f)
    return im

out = os.path.join(OUT, "Figure2_labelfix_range0016.png")
relabel_cbar(f2, "0.016", "2.58", "Z").save(out)
print("wrote", os.path.join(OUT, "Figure2_labelfix.png"), "and", out)
