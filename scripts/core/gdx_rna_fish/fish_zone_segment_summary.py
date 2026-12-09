#!/usr/bin/env python3
"""Group comparison of % periportal / pericentral from fish_zone_segment.py.

usage: python -I fish_zone_segment_summary.py <out_dir>
reads  <out_dir>/segment_per_slide.csv, segment_tiles.csv
writes <out_dir>/segment_tests.csv, segment_tile_summary.csv,
       fish_zone_segment.pdf/.png

Tests (Welch t, two-sided): male GDX vs male sham and female sham vs male sham,
for % PP under the main two-probe rule, the single-probe rules, and the
synthetic distortions; all animals and pump_status == yes only.
Tile robustness: for each GDX-vs-sham comparison, the fraction of GDX tiles
whose % PP is below the pooled male-sham tile median, and the same test
repeated on slide-level tile medians.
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
d = pd.read_csv(os.path.join(out, "segment_per_slide.csv"))
t = pd.read_csv(os.path.join(out, "segment_tiles.csv"))
assert d["sample"].is_unique and len(d) == 17
LAB = {"f_s_v": "Female sham", "m_s_v": "Male sham", "m_g_v": "Male GDX"}
ORDER = ["f_s_v", "m_s_v", "m_g_v"]
# fcgl zone x sex palette: bars show % periportal, so the light (PP) shade of
# each sex (female #ff6969, male #7ba7ff); male GDX is hatched to set it apart
COL = {"f_s_v": "#ff6969", "m_s_v": "#7ba7ff", "m_g_v": "#7ba7ff"}
HATCH = {"f_s_v": None, "m_s_v": None, "m_g_v": "////"}
CONTRASTS = [("m_g_v", "m_s_v"), ("f_s_v", "m_s_v")]
METRICS = [("pct_pp", "% periportal (two-probe rule)"),
           ("pct_pp_rule_e1only", "% periportal (Cyp2e1-only rule)"),
           ("pct_pp_rule_f2only", "% periportal (Cyp2f2-only rule)"),
           ("tile_pct_pp_median", "% periportal, median of 1 mm tiles"),
           ("pct_pp_affine", "% PP after gain/offset distortion"),
           ("pct_pp_cy3_contrast_half", "% PP after Cyp2f2 contrast halved"),
           ("pct_pp_cy3_noise", "% PP after Cyp2f2 noise added")]


def welch(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    tt = (x.mean() - y.mean()) / math.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    return tt, df, 2 * _t_sf(abs(tt), df)


rows = []
for subset, dd in [("all", d), ("pump_yes", d[d.pump_status == "yes"])]:
    for m, _ in METRICS:
        for a, b in CONTRASTS:
            x, y = dd.loc[dd.group == a, m], dd.loc[dd.group == b, m]
            tt, df, p = welch(x, y)
            rows.append(dict(subset=subset, metric=m, contrast=f"{a} vs {b}",
                             n_a=len(x), mean_a=x.mean(), sd_a=x.std(ddof=1),
                             n_b=len(y), mean_b=y.mean(), sd_b=y.std(ddof=1),
                             diff=x.mean() - y.mean(), t=tt, df=df, p_welch=p))
tests = pd.DataFrame(rows)
tests.to_csv(os.path.join(out, "segment_tests.csv"), index=False)

sham_med = t.loc[t.group == "m_s_v", "pct_pp"].median()
ts = (t.groupby(["group", "sample"]).pct_pp
      .agg(n_tiles="size", median="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75),
           frac_below_male_sham_median=lambda v: (v < sham_med).mean())
      .reset_index())
ts.to_csv(os.path.join(out, "segment_tile_summary.csv"), index=False)

pd.set_option("display.width", 220)
print(d.groupby("group")[[m for m, _ in METRICS] + ["agree_e1only", "agree_f2only",
                                                   "pixels_changed_affine", "pixels_changed_contrast"]]
      .agg(["mean", "std"]).round(2).T.to_string())
print(tests[tests.subset == "all"][["metric", "contrast", "diff", "p_welch"]].round(4).to_string(index=False))
print(tests[(tests.subset == "pump_yes") & (tests.contrast == "m_g_v vs m_s_v")]
      [["metric", "n_a", "n_b", "diff", "p_welch"]].round(4).to_string(index=False))
print(f"male-sham pooled tile median % PP = {sham_med:.1f}")
print(ts.round(2).to_string(index=False))

# figure: A-C % PP per rule; D tile distributions per animal
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})
fig = plt.figure(figsize=(11, 2.9))
gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 0.15, 2.6])
rng = np.random.default_rng(1)
for k, m in enumerate(["pct_pp", "pct_pp_rule_e1only", "pct_pp_rule_f2only"]):
    ax = fig.add_subplot(gs[0, k])
    for i, g in enumerate(ORDER):
        v = d.loc[d.group == g, m].to_numpy()
        nop = d.loc[d.group == g, "pump_status"].to_numpy() == "no"
        ax.bar(i, v.mean(), color=COL[g], width=0.65, hatch=HATCH[g], edgecolor="white", lw=0)
        ax.errorbar(i, v.mean(), yerr=v.std(ddof=1), color="k", capsize=3, lw=0.8)
        xs = i + rng.uniform(-0.15, 0.15, len(v))
        ax.scatter(xs[~nop], v[~nop], s=10, color="k", zorder=3)
        ax.scatter(xs[nop], v[nop], s=10, facecolor="white", edgecolor="k", zorder=3)
    ax.set_xticks(range(3), [LAB[g] for g in ORDER], rotation=30, ha="right")
    ax.set_ylabel(dict(METRICS)[m])
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(0, 100)
    for kk, (a, b) in enumerate(CONTRASTS):
        p = tests.query("subset=='all' and metric==@m and contrast==@a+' vs '+@b").p_welch.iloc[0]
        i, j = ORDER.index(a), ORDER.index(b)
        y = 80 + 8 * kk
        ax.plot([i, i, j, j], [y - 1.5, y, y, y - 1.5], color="k", lw=0.6)
        ax.text((i + j) / 2, y, f"p={p:.2g}", ha="center", va="bottom", fontsize=7)
ax = fig.add_subplot(gs[0, 4])
samples = (d.assign(o=d.group.map({g: i for i, g in enumerate(ORDER)}))
           .sort_values(["o", "pct_pp"])["sample"].tolist())
for i, s in enumerate(samples):
    v = t.loc[t["sample"] == s, "pct_pp"].to_numpy()
    g = d.loc[d["sample"] == s, "group"].iloc[0]
    bp = ax.boxplot(v, positions=[i], widths=0.6, patch_artist=True, showfliers=False,
                    medianprops=dict(color="k", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    bp["boxes"][0].set(facecolor=COL[g], hatch=HATCH[g], edgecolor="k", lw=0.6)
ax.axhline(sham_med, color="grey", lw=0.6, ls=":")
ax.set_xticks(range(len(samples)), [s.replace("csb177_", "") for s in samples], fontsize=6)
ax.set_xlabel("animal (csb177_), sorted by group and % PP")
ax.set_ylabel("% periportal per 1 mm tile")
ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Pericentral / periportal segmentation, csb177 RNA-FISH (local z, intensity-scale free; "
             "mean ± SD; open = no pump; Welch t)", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(out, "fish_zone_segment.pdf"))
fig.savefig(os.path.join(out, "fish_zone_segment.png"), dpi=200)
