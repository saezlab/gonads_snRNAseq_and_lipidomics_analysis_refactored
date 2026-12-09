#!/usr/bin/env python3
"""Group summary, Welch t-tests and figure for the GDX FISH zone areas.

usage: python -I fish_zone_area_summary.py <out_dir>
reads  <out_dir>/fish_zone_area_per_slide.csv (from fish_zone_area.py)
writes <out_dir>/fish_zone_area_per_animal.csv, fish_zone_area_tests.csv,
       fish_zone_area.pdf

One slide per animal: CSB177_41 was scanned twice and the 2026-12-04 rescan
(_new) is used; the 2026-11-24 scan has low contrast, tile shading and an
out-of-section bead (kept in the per-slide table, flagged superseded).
"""
import math
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # vendored stats_util.py
from stats_util import _t_sf  # noqa: E402

out = sys.argv[1]
d = pd.read_csv(os.path.join(out, "fish_zone_area_per_slide.csv"))
d = d[~((d["sample"] == "csb177_41") & (~d["rescan"]))].copy()
assert d["sample"].is_unique
d["cyp2e1_share"] = 100 * d.pct_cyp2e1 / (d.pct_cyp2e1 + d.pct_cyp2f2)
d.to_csv(os.path.join(out, "fish_zone_area_per_animal.csv"), index=False)

LAB = {"f_s_v": "Female sham", "m_s_v": "Male sham", "m_g_v": "Male GDX"}
ORDER = ["f_s_v", "m_s_v", "m_g_v"]
METRICS = [("pct_cyp2e1", "Cyp2e1+ area (% tissue)"),
           ("pct_cyp2f2", "Cyp2f2+ area (% tissue)"),
           ("cyp2e1_share", "Cyp2e1 / (Cyp2e1 + Cyp2f2) area (%)"),
           ("pct_neither", "Neither (% tissue)")]
CONTRASTS = [("m_g_v", "m_s_v"), ("f_s_v", "m_s_v")]


def welch(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    t = (x.mean() - y.mean()) / math.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    return t, df, 2 * _t_sf(abs(t), df)


rows = []
for subset, dd in [("all", d), ("pump_yes", d[d.pump_status == "yes"])]:
    for m, _ in METRICS:
        for a, b in CONTRASTS:
            x, y = dd.loc[dd.group == a, m], dd.loc[dd.group == b, m]
            t, df, p = welch(x, y)
            rows.append(dict(subset=subset, metric=m, contrast=f"{a} vs {b}",
                             n_a=len(x), mean_a=x.mean(), sd_a=x.std(ddof=1),
                             n_b=len(y), mean_b=y.mean(), sd_b=y.std(ddof=1),
                             diff=x.mean() - y.mean(), t=t, df=df, p_welch=p))
tests = pd.DataFrame(rows)
tests.to_csv(os.path.join(out, "fish_zone_area_tests.csv"), index=False)

pd.set_option("display.width", 200)
print(d.groupby("group")[[m for m, _ in METRICS] + ["pct_artefact"]]
      .agg(["mean", "std", "count"]).round(1).T)
print(tests[tests.subset == "all"].round(4).to_string(index=False))

# figure
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})
fig, axes = plt.subplots(1, 4, figsize=(9, 2.6))
rng = np.random.default_rng(1)
col = {"f_s_v": "#c0392b", "m_s_v": "#2c7fb8", "m_g_v": "#7fcdbb"}
for ax, (m, lab) in zip(axes, METRICS):
    for i, g in enumerate(ORDER):
        v = d.loc[d.group == g, m].to_numpy()
        ax.bar(i, v.mean(), color=col[g], width=0.65, alpha=0.6)
        ax.errorbar(i, v.mean(), yerr=v.std(ddof=1), color="k", capsize=3, lw=0.8)
        nop = d.loc[d.group == g, "pump_status"].to_numpy() == "no"
        xs = i + rng.uniform(-0.15, 0.15, len(v))
        ax.scatter(xs[~nop], v[~nop], s=10, color="k", zorder=3)
        ax.scatter(xs[nop], v[nop], s=10, facecolor="white", edgecolor="k", zorder=3)
    ax.set_xticks(range(3), [LAB[g] for g in ORDER], rotation=30, ha="right")
    ax.set_ylabel(lab)
    ax.spines[["top", "right"]].set_visible(False)
    top = d[m].max()
    for k, (a, b) in enumerate(CONTRASTS):
        p = tests.query("subset=='all' and metric==@m and contrast==@a+' vs '+@b").p_welch.iloc[0]
        i, j = ORDER.index(a), ORDER.index(b)
        y = top * (1.08 + 0.1 * k)
        ax.plot([i, i, j, j], [y - top * 0.02, y, y, y - top * 0.02], color="k", lw=0.6)
        ax.text((i + j) / 2, y, f"p={p:.2g}", ha="center", va="bottom", fontsize=7)
    ax.set_ylim(0, top * 1.35)
fig.suptitle("Cyp2e1 / Cyp2f2 RNA-FISH area, csb177 (mean ± SD; open = no pump; Welch t)", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(out, "fish_zone_area.pdf"))
fig.savefig(os.path.join(out, "fish_zone_area.png"), dpi=200)
