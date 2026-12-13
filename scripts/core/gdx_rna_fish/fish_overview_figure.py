#!/usr/bin/env python3
"""Overview of all 17 segmented csb177 sections: pericentral / periportal maps
in the fcgl zone x sex palette, one row per group, all at the same scale.

usage: python -I fish_overview_figure.py <parts_dir> <samples.csv> <segment_per_slide.csv> <out.jpg>
reads  <parts_dir>/*.map.npz from fish_zone_segment.py (label 0 background,
       1 excluded tissue, 2 PC, 3 PP; 5.2 um/px)
writes one JPEG with all 17 sections

Checks each map's % PP against the archived segment_per_slide.csv (must agree
to 0.01 points), so the picture shows exactly the segmentation that was tested.
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

maps_dir, meta_xlsx, seg_csv, out = sys.argv[1:5]
PAL = {"female": {"PC": "#bf2e2e", "PP": "#ff6969"},
       "male": {"PC": "#205cbc", "PP": "#7ba7ff"}}
EXCL = "#d9d9d9"
ROWS = [("f_s_v", "Female sham"), ("m_s_v", "Male sham"), ("m_g_v", "Male GDX")]
PANEL_PX = 1100         # longest side of each panel after downsampling
SCALE_MM = 2


def rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float) / 255


meta = pd.read_csv(meta_xlsx)
seg = pd.read_csv(seg_csv)
items = []
for fn in sorted(os.listdir(maps_dir)):
    if not fn.endswith(".map.npz"):
        continue
    z = np.load(os.path.join(maps_dir, fn))
    file = fn[:-len(".map.npz")]
    sid = "csb177_" + re.search(r"CSB177_(\d+)", file).group(1)
    md = meta.loc[meta.sequencing_name == sid].iloc[0]
    ref = seg.loc[seg.file == file, "pct_pp"]
    assert len(ref) == 1 and abs(ref.iloc[0] - float(z["pct_pp"])) < 0.01, (file, ref.tolist(), float(z["pct_pp"]))
    lab = z["lab"]
    ys, xs = np.nonzero(lab)
    lab = lab[ys.min():ys.max() + 1, xs.min():xs.max() + 1]
    items.append(dict(file=file, sid=sid, num=int(sid.split("_")[1]), group=md.group,
                      pump=md.pump_status, lab=lab, um=float(z["um"]), pct_pp=float(z["pct_pp"])))
assert len(items) == 17, len(items)
um = items[0]["um"]
assert all(abs(i["um"] / um - 1) < 1e-3 for i in items)  # scanner metadata differs only in the 6th decimal

# common physical frame: the largest section extent, so all panels share one scale
H = max(i["lab"].shape[0] for i in items)
W = max(i["lab"].shape[1] for i in items)
k = int(np.ceil(max(H, W) / PANEL_PX))


def render(it):
    sex = "female" if it["group"].startswith("f") else "male"
    lut = np.stack([np.ones(3), rgb(EXCL), rgb(PAL[sex]["PC"]), rgb(PAL[sex]["PP"])])
    canvas = np.zeros((H, W), np.uint8)
    h, w = it["lab"].shape
    oy, ox = (H - h) // 2, (W - w) // 2
    canvas[oy:oy + h, ox:ox + w] = it["lab"]
    im = lut[canvas]                       # RGB at 5.2 um/px
    hh, ww = (H // k) * k, (W // k) * k    # block-mean to the panel size
    return im[:hh, :ww].reshape(hh // k, k, ww // k, k, 3).mean(axis=(1, 3))


plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42})
ncol = 6
fig, axes = plt.subplots(3, ncol, figsize=(7.2, 3.9), gridspec_kw=dict(wspace=0.04, hspace=0.22))
for r, (g, title) in enumerate(ROWS):
    row = sorted([i for i in items if i["group"] == g], key=lambda i: i["num"])
    for c in range(ncol):
        ax = axes[r, c]
        ax.axis("off")
        if c >= len(row):
            continue
        it = row[c]
        ax.imshow(render(it), interpolation="none")
        mark = " †" if it["pump"] == "no" else ""
        ax.set_title(f"{it['num']}{mark}   PP {it['pct_pp']:.1f}%", fontsize=6.5, pad=2)
    axes[r, 0].text(-0.08, 0.5, f"{title}\n(n = {len(row)})", transform=axes[r, 0].transAxes,
                    ha="right", va="center", fontsize=7.5)

# scale bar on the first panel
px = SCALE_MM * 1000 / (um * k)
ax = axes[0, 0]
hh = H // k
ax.plot([4, 4 + px], [hh - 8, hh - 8], color="k", lw=1.5, solid_capstyle="butt")
ax.text(4 + px / 2, hh - 14, f"{SCALE_MM} mm", ha="center", va="bottom", fontsize=6)

handles = [Patch(color=PAL["female"]["PC"], label="Pericentral (female)"),
           Patch(color=PAL["female"]["PP"], label="Periportal (female)"),
           Patch(color=PAL["male"]["PC"], label="Pericentral (male)"),
           Patch(color=PAL["male"]["PP"], label="Periportal (male)"),
           Patch(color=EXCL, label="Excluded (edge band, folds, debris)")]
fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=6,
           handlelength=1.2, columnspacing=1.2, bbox_to_anchor=(0.5, -0.01))
fig.suptitle("Cyp2e1 / Cyp2f2 RNA-FISH segmentation, csb177 (local-z rule; % PP of analysed tissue; "
             "† no pump)", fontsize=7.5, y=0.995)
fig.subplots_adjust(left=0.1, right=0.995, top=0.92, bottom=0.07)
fig.savefig(out, dpi=900, pil_kwargs={"quality": 92})   # ~6500 px wide, ~1000 px per section
print("panels at", round(um * k, 1), "um/px;", "frame", round(W * um / 1000, 1), "x", round(H * um / 1000, 1), "mm")
