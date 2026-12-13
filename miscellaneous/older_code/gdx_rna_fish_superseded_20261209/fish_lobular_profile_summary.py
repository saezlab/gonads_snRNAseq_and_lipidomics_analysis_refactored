#!/usr/bin/env python3
"""Group summary, Welch t-tests, batch-dependence check and figure for the
lobular-profile readouts (fish_lobular_profile.py).

usage: python -I fish_lobular_profile_summary.py <out_dir>
reads  <out_dir>/lobular_per_slide.csv, lobular_profiles.csv,
       fish_zone_area_per_slide.csv (for the staining-contrast QC per slide)
writes <out_dir>/lobular_per_animal.csv, lobular_tests.csv,
       lobular_vs_contrast.csv, fish_lobular_profile.pdf/.png

One slide per animal (CSB177_41 = 2026-12-04 rescan), as in fish_zone_area_summary.py.
Batch check: Spearman rho of each readout with the per-slide staining contrast
of the threshold analysis, within male slides (same scan days). A batch-robust
readout should not track contrast the way % Cyp2f2+ area does (r = 0.86).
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
from stats_util import _t_sf, spearman  # noqa: E402

out = sys.argv[1]
PRIMARY_Q = 0.05
LAB = {"f_s_v": "Female sham", "m_s_v": "Male sham", "m_g_v": "Male GDX"}
ORDER = ["f_s_v", "m_s_v", "m_g_v"]
COL = {"f_s_v": "#c0392b", "m_s_v": "#2c7fb8", "m_g_v": "#7fcdbb"}
CONTRASTS = [("m_g_v", "m_s_v"), ("f_s_v", "m_s_v")]
METRICS = [("r50_cyp2e1", "Cyp2e1 boundary r50"),
           ("r50_cyp2f2", "Cyp2f2 boundary r50"),
           ("pct_cyp2e1_domain", "Cyp2e1 domain (% tissue)"),
           ("pct_cyp2f2_domain", "Cyp2f2 domain (% tissue)"),
           ("width_cyp2e1", "Cyp2e1 transition width (r)"),
           ("width_cyp2f2", "Cyp2f2 transition width (r)"),
           ("lobule_um", "CV-PV distance (µm)")]
FIG_METRICS = ["r50_cyp2e1", "r50_cyp2f2", "width_cyp2f2", "lobule_um"]


def one_per_animal(d):
    d = d[~((d["sample"] == "csb177_41") & (~d["rescan"]))].copy()
    return d


def welch(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    t = (x.mean() - y.mean()) / math.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    return t, df, 2 * _t_sf(abs(t), df)


ps = pd.read_csv(os.path.join(out, "lobular_per_slide.csv"))
prof = pd.read_csv(os.path.join(out, "lobular_profiles.csv"))
area = pd.read_csv(os.path.join(out, "fish_zone_area_per_slide.csv"))
d = one_per_animal(ps)
for (s, q), g in d.groupby(["sample", "core_q"]):
    assert len(g) == 1, (s, q)
d.to_csv(os.path.join(out, "lobular_per_animal.csv"), index=False)

rows = []
for q, dq in d.groupby("core_q"):
    for subset, dd in [("all", dq), ("pump_yes", dq[dq.pump_status == "yes"])]:
        for m, _ in METRICS:
            for a, b in CONTRASTS:
                x, y = dd.loc[dd.group == a, m], dd.loc[dd.group == b, m]
                t, df, p = welch(x, y)
                rows.append(dict(core_q=q, subset=subset, metric=m, contrast=f"{a} vs {b}",
                                 n_a=len(x), mean_a=x.mean(), sd_a=x.std(ddof=1),
                                 n_b=len(y), mean_b=y.mean(), sd_b=y.std(ddof=1),
                                 diff=x.mean() - y.mean(), t=t, df=df, p_welch=p))
tests = pd.DataFrame(rows)
tests.to_csv(os.path.join(out, "lobular_tests.csv"), index=False)

# batch dependence: readouts vs staining contrast (threshold analysis QC)
dp = d[d.core_q == PRIMARY_Q].merge(
    one_per_animal(area)[["file", "contrast_cyp2e1", "contrast_cyp2f2", "pct_cyp2f2"]], on="file")
crow = []
for scope, dd in [("all", dp), ("males", dp[dp.group != "f_s_v"])]:
    for m in [m for m, _ in METRICS] + ["pct_cyp2f2"]:
        for c in ("contrast_cyp2e1", "contrast_cyp2f2"):
            rho, p = spearman(dd[m].to_numpy(), dd[c].to_numpy())
            crow.append(dict(scope=scope, metric=m, contrast_qc=c, n=len(dd), spearman_rho=rho, p=p))
cor = pd.DataFrame(crow)
cor.to_csv(os.path.join(out, "lobular_vs_contrast.csv"), index=False)

pd.set_option("display.width", 220)
print(d[d.core_q == PRIMARY_Q].groupby("group")[[m for m, _ in METRICS]]
      .agg(["mean", "std"]).round(3).T)
print(tests[tests.subset == "all"][["core_q", "metric", "contrast", "diff", "p_welch"]]
      .round(4).to_string(index=False))
print(cor[cor.contrast_qc == "contrast_cyp2f2"].round(3).to_string(index=False))

# figure: A mean normalised profiles per group, B-E per-animal readouts
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})
fig = plt.figure(figsize=(11, 2.8))
gs = fig.add_gridspec(1, 6, width_ratios=[1.6, 1.6, 1, 1, 1, 1])
pp = prof[(prof.core_q == PRIMARY_Q) & prof.file.isin(d.file)]
for j, probe in enumerate(("cyp2e1", "cyp2f2")):
    ax = fig.add_subplot(gs[0, j])
    for g in ORDER:
        w = pp[(pp.group == g) & (pp.probe == probe)].pivot(index="r_mid", columns="file", values="norm")
        mu, sd = w.mean(axis=1), w.std(axis=1, ddof=1)
        ax.plot(w.index, mu, color=COL[g], lw=1.2, label=LAB[g])
        ax.fill_between(w.index, mu - sd, mu + sd, color=COL[g], alpha=0.2, lw=0)
    ax.axhline(0.5, color="grey", lw=0.5, ls=":")
    ax.set_xlabel("lobular position r (0 = CV, 1 = PV)")
    ax.set_ylabel(f"{probe.capitalize()} (normalised)")
    ax.spines[["top", "right"]].set_visible(False)
    if j == 0:
        ax.legend(frameon=False, fontsize=7)
rng = np.random.default_rng(1)
dq = d[d.core_q == PRIMARY_Q]
labs = dict(METRICS)
for k, m in enumerate(FIG_METRICS):
    ax = fig.add_subplot(gs[0, 2 + k])
    for i, g in enumerate(ORDER):
        v = dq.loc[dq.group == g, m].to_numpy()
        nop = dq.loc[dq.group == g, "pump_status"].to_numpy() == "no"
        ax.bar(i, v.mean(), color=COL[g], width=0.65, alpha=0.6)
        ax.errorbar(i, v.mean(), yerr=v.std(ddof=1), color="k", capsize=3, lw=0.8)
        xs = i + rng.uniform(-0.15, 0.15, len(v))
        ax.scatter(xs[~nop], v[~nop], s=10, color="k", zorder=3)
        ax.scatter(xs[nop], v[nop], s=10, facecolor="white", edgecolor="k", zorder=3)
    ax.set_xticks(range(3), [LAB[g] for g in ORDER], rotation=30, ha="right")
    ax.set_ylabel(labs[m])
    ax.spines[["top", "right"]].set_visible(False)
    top = dq[m].max()
    for kk, (a, b) in enumerate(CONTRASTS):
        p = tests.query("core_q==@PRIMARY_Q and subset=='all' and metric==@m "
                        "and contrast==@a+' vs '+@b").p_welch.iloc[0]
        i, j = ORDER.index(a), ORDER.index(b)
        y = top * (1.08 + 0.1 * kk)
        ax.plot([i, i, j, j], [y - top * 0.02, y, y, y - top * 0.02], color="k", lw=0.6)
        ax.text((i + j) / 2, y, f"p={p:.2g}", ha="center", va="bottom", fontsize=7)
    ax.set_ylim(0, top * 1.35)
fig.suptitle("Cyp2e1 / Cyp2f2 RNA-FISH lobular profiles, csb177 "
             "(intensity-scale independent; mean ± SD; open = no pump; Welch t)", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(out, "fish_lobular_profile.pdf"))
fig.savefig(os.path.join(out, "fish_lobular_profile.png"), dpi=200)
