#!/usr/bin/env python3
"""Cyp2c38 hetKO arm (csb327): male WT versus male hetKO, same segmentation as csb177.

usage: python -I hetko_zone_summary.py <run_dir> <samples.csv>
reads  <run_dir>/tables/segment_per_slide.csv, segment_tiles.csv, <run_dir>/segment_maps/*.map.npz
writes tables/segment_tests.csv, segment_tile_summary.csv
       figures/hetko_fish_zone_segment.pdf (three rules, tiles per mouse), hetko_fish_segmentation_overview.jpg
       panels/FigureS14E.pdf (3 mm field of every section above the % PC and % PP per mouse)
       source_data/FigureS14E_{points,summary,fields}.csv

Tests: two-sided Welch t, one section per mouse. The 3 mm field is chosen by the rule of
gdx_zone_shares.py: most analysed tissue, ties (within 1%) to the tissue centroid.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from scipy.signal import fftconvolve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # sex_symbol.py stands beside the frozen copy
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sex_symbol import draw_sex_symbol, width_pt  # noqa: E402

run, samples_csv = sys.argv[1:3]
P = lambda *a: os.path.join(run, *a)
GROUPS = ["m_wt", "m_hetko"]
LAB = {"m_wt": "♂ WT", "m_hetko": "♂ hetKO"}
PC, PP = "#205cbc", "#7ba7ff"                 # fcgl male zone palette
FIELD_MM = 3.0
METRICS = [("pct_pp", "% periportal (two-probe rule)"),
           ("pct_pp_rule_e1only", "% periportal (Cyp2e1-only rule)"),
           ("pct_pp_rule_f2only", "% periportal (Cyp2f2-only rule)"),
           ("tile_pct_pp_median", "% periportal, median of 1 mm tiles"),
           ("pct_pp_affine", "% PP after gain/offset distortion"),
           ("pct_pp_cy3_contrast_half", "% PP after Cyp2f2 contrast halved"),
           ("pct_pp_cy3_noise", "% PP after Cyp2f2 noise added"),
           ("analysed_mm2", "analysed tissue (mm2)")]

d = pd.read_csv(P("tables", "segment_per_slide.csv"))
t = pd.read_csv(P("tables", "segment_tiles.csv"))
meta = pd.read_csv(samples_csv).set_index("sequencing_name")
assert d["sample"].is_unique and d.group.value_counts().to_dict() == {g: 6 for g in GROUPS}
assert (d.set_index("sample").group == meta.group.reindex(d["sample"])).all()
d["num"] = d["sample"].str.split("_").str[1].astype(int)

rows = []
for m, _ in METRICS:
    a, b = d.loc[d.group == "m_hetko", m], d.loc[d.group == "m_wt", m]
    r = stats.ttest_ind(a, b, equal_var=False)
    lo, hi = r.confidence_interval(0.95)
    rows.append(dict(metric=m, contrast="m_hetko vs m_wt", n_hetko=len(a), mean_hetko=a.mean(), sd_hetko=a.std(),
                     n_wt=len(b), mean_wt=b.mean(), sd_wt=b.std(), diff=a.mean() - b.mean(),
                     ci95_low=lo, ci95_high=hi, t=r.statistic, df=r.df, p_welch=r.pvalue))
tests = pd.DataFrame(rows)
tests.to_csv(P("tables", "segment_tests.csv"), index=False)
ts = t.groupby(["group", "sample"]).pct_pp.agg(
    n_tiles="size", median="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75)).reset_index()
ts.to_csv(P("tables", "segment_tile_summary.csv"), index=False)
pd.set_option("display.width", 220)
print(tests.round(4).to_string(index=False))
print(d.sort_values(["group", "num"])[["sample", "group", "analysed_mm2", "n_tiles"] + [m for m, _ in METRICS[:4]]
      + ["agree_e1only", "agree_f2only", "pixels_changed_affine"]].round(2).to_string(index=False))
pval = tests.set_index("metric").p_welch

plt.rcParams.update({"font.family": "Arial", "font.size": 7.5, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})

# ---------------------------------------------------------------- rules and tiles
fig, ax = plt.subplots(1, 4, figsize=(8.5, 2.6), gridspec_kw=dict(width_ratios=[1, 1, 1, 2.4]))
rng = np.random.default_rng(1)
for k, (m, lab) in enumerate(METRICS[:3]):
    for i, g in enumerate(GROUPS):
        v = d.loc[d.group == g, m].to_numpy()
        ax[k].bar(i, v.mean(), width=0.65, color=PP, hatch="////" if i else None, edgecolor="white", lw=0)
        ax[k].errorbar(i, v.mean(), yerr=v.std(ddof=1), color="k", capsize=3, lw=0.8)
        ax[k].scatter(i + rng.uniform(-.15, .15, len(v)), v, s=8, color="k", zorder=3)
    ax[k].plot([0, 0, 1, 1], [80, 82, 82, 80], color="k", lw=0.6)
    ax[k].text(0.5, 83, f"p = {pval[m]:.2g}", ha="center", va="bottom")
    ax[k].set_xticks([0, 1], [LAB[g] for g in GROUPS]); ax[k].set_ylim(0, 100); ax[k].set_ylabel(lab)
o = d.sort_values(["group", "pct_pp"], key=lambda s: s.map({g: i for i, g in enumerate(GROUPS)}) if s.name == "group" else s)
for i, (s, g) in enumerate(zip(o["sample"], o.group)):
    bp = ax[3].boxplot(t.loc[t["sample"] == s, "pct_pp"], positions=[i], widths=0.6, patch_artist=True,
                       showfliers=False, medianprops=dict(color="k", lw=0.8))
    bp["boxes"][0].set(facecolor=PP, hatch="////" if g == "m_hetko" else None, lw=0.6)
ax[3].set_xticks(range(len(o)), o.num); ax[3].set_xlabel("mouse (csb327_), WT then hetKO (hatched)")
ax[3].set_ylabel("% periportal per 1 mm tile")
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(P("figures", "hetko_fish_zone_segment.pdf")); plt.close(fig)

# ---------------------------------------------------------------- maps
maps = {}
for _, r in d.iterrows():
    z = np.load(P("segment_maps", r.file + ".map.npz"))
    assert abs(float(z["pct_pp"]) - r.pct_pp) < 0.01, r.file
    ys, xs = np.nonzero(z["lab"])
    maps[r["sample"]] = z["lab"][ys.min():ys.max() + 1, xs.min():xs.max() + 1]
    um = float(z["um"])
rgb = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float) / 255
H, W = max(m.shape[0] for m in maps.values()), max(m.shape[1] for m in maps.values())
fig, axes = plt.subplots(2, 6, figsize=(7.2, 7.2 / 6 * 2 * H / W + 0.7), gridspec_kw=dict(wspace=.04, hspace=.15))
for i, g in enumerate(GROUPS):
    for a, (_, r) in zip(axes[i], d[d.group == g].sort_values("num").iterrows()):
        c = np.zeros((H, W), np.uint8); m = maps[r["sample"]]
        y, x = (H - m.shape[0]) // 2, (W - m.shape[1]) // 2
        c[y:y + m.shape[0], x:x + m.shape[1]] = m
        a.imshow(np.stack([np.ones(3), rgb("#d9d9d9"), rgb(PC), rgb(PP)])[c], interpolation="antialiased")
        a.set_title(f"{r.num}   PP {r.pct_pp:.1f}%", fontsize=6.5, pad=2); a.axis("off")
    axes[i, 0].text(-.05, .5, LAB[g], transform=axes[i, 0].transAxes, ha="right", va="center")
axes[1, 0].plot([10, 10 + 2000 / um], [H * 1.06] * 2, color="k", lw=1.5, clip_on=False)
axes[1, 0].set_ylim(H, 0)
axes[1, 0].text(30 + 2000 / um, H * 1.06, "2 mm", ha="left", va="center", fontsize=6)
fig.suptitle("Cyp2e1 / Cyp2f2 RNA FISH, csb327: pericentral dark, periportal light, grey excluded", fontsize=7.5)
fig.savefig(P("figures", "hetko_fish_segmentation_overview.jpg"), dpi=600, bbox_inches="tight"); plt.close(fig)


def pick_field(lab):
    f = 10
    an = (lab >= 2).astype(float)
    hh, ww = (an.shape[0] // f) * f, (an.shape[1] // f) * f
    small = an[:hh, :ww].reshape(hh // f, f, ww // f, f).mean(axis=(1, 3))
    rs = FIELD_MM * 1000 / 2 / (um * f)
    yy, xx = np.mgrid[-int(rs):int(rs) + 1, -int(rs):int(rs) + 1]
    disk = (yy ** 2 + xx ** 2 <= rs ** 2).astype(float)
    cov = fftconvolve(small, disk, mode="same") / disk.sum()
    r0 = int(np.ceil(rs)); cov[:r0], cov[-r0:], cov[:, :r0], cov[:, -r0:] = 0, 0, 0, 0
    ys, xs = np.nonzero(small > 0)
    cand = np.argwhere(cov >= 0.99 * cov.max())
    b = cand[np.argmin((cand[:, 0] - ys.mean()) ** 2 + (cand[:, 1] - xs.mean()) ** 2)]
    return int(b[0] * f + f // 2), int(b[1] * f + f // 2), float(cov.max())


# ---------------------------------------------------------------- S14E panel (Figure S13H layout)
R = int(round(FIELD_MM * 500 / um)); D = 2 * R + 1; gap = D // 12
yy, xx = np.mgrid[-R:R + 1, -R:R + 1]; inside = yy ** 2 + xx ** 2 <= R ** 2
comp = np.zeros((2 * D + 3 * gap, 6 * D + 7 * gap, 3)); fields = []
lut = np.stack([np.zeros(3), np.zeros(3), rgb(PC), rgb(PP)])
for i, g in enumerate(GROUPS):
    for c, (_, r) in enumerate(d[d.group == g].sort_values("num").iterrows()):
        lab = np.pad(maps[r["sample"]], R); cy, cx, cov = pick_field(lab)
        crop = np.where(inside, lab[cy - R:cy + R + 1, cx - R:cx + R + 1], 0)
        y0, x0 = gap + i * (D + gap), gap + c * (D + gap); comp[y0:y0 + D, x0:x0 + D] = lut[crop]
        fields.append(dict(sample=r["sample"], group=g, field_centre_y_um=round((cy - R) * um),
                           field_centre_x_um=round((cx - R) * um), field_analysed_frac=round(cov, 3),
                           field_pct_pp=100 * (crop == 3).sum() / (crop >= 2).sum(), section_pct_pp=r.pct_pp))
pts = d.melt(["sample", "group", "num"], ["pct_pc", "pct_pp"], "zone", "pct_area").replace(
    {"zone": {"pct_pc": "PC", "pct_pp": "PP"}})
order = [(g, z) for g in GROUPS for z in ("PC", "PP")]
S = P("source_data", "FigureS14E_")
pts.drop(columns="num").to_csv(S + "points.csv", index=False)
pts.groupby(["group", "zone"]).pct_area.agg(n="size", mean_pct="mean", sd_pct="std").reset_index().to_csv(S + "summary.csv", index=False)
pd.DataFrame(fields).to_csv(S + "fields.csv", index=False)

def group_label(a, x, y, g):
    """The group's name, ending at x, after the drawn male symbol."""
    t = a.text(x, y, LAB[g].split()[1], transform=a.transAxes, ha="right", va="center")
    f = a.figure; box = t.get_window_extent(f.canvas.get_renderer()); k = 72 / f.dpi
    draw_sex_symbol(f, "male", box.x0 * k - 2 - width_pt("male") / 2, (box.y0 + box.y1) / 2 * k, "black")


fw = 66 / 25.4; L, Rt = 0.32, 0.97; ih = (Rt - L) * fw * comp.shape[0] / comp.shape[1]; ph = 34 / 25.4; fh = ih + ph + .24
fig = plt.figure(figsize=(fw, fh))
a = fig.add_axes([L, 1 - (ih + .04) / fh, Rt - L, ih / fh]); a.imshow(comp, interpolation="none"); a.axis("off")
for i, g in enumerate(GROUPS):
    group_label(a, -.03, 1 - (gap + i * (D + gap) + D / 2) / comp.shape[0], g)
x1, yb = comp.shape[1] - gap, comp.shape[0] + 2.4 * gap   # 1 mm bar below the fields
a.set_autoscale_on(False)
a.plot([x1 - 1000 / um, x1], [yb, yb], color="k", lw=1.2, solid_capstyle="butt", clip_on=False)
a.text(x1 - 1000 / um - gap, yb, "1 mm", ha="right", va="center", fontsize=7.5)
a = fig.add_axes([L, .36 / fh, Rt - L, (ph - .45) / fh]); rng = np.random.default_rng(1)
for i, (g, z) in enumerate(order):
    v = pts[(pts.group == g) & (pts.zone == z)].pct_area; col = PC if z == "PC" else PP
    a.scatter(v, i + rng.uniform(-.1, .1, len(v)), s=12, lw=.9, zorder=3, facecolors="white" if g == "m_hetko" else col, edgecolors=col)
    a.plot([v.mean()] * 2, [i - .32, i + .32], color=col, lw=1.2)
a.set_yticks(range(4), [z for _, z in order]); a.tick_params(axis="y", length=0, pad=2)
for i, g in enumerate(GROUPS):
    group_label(a, -.17, 1 - (2 * i + 1) / 4, g)
a.set_ylim(3.6, -.6); a.axvline(50, color=".75", lw=.5, ls=(0, (2, 2)), zorder=0)
x = pts.pct_area.max() + .6
a.plot([x, x + .4, x + .4, x], [1, 1, 3, 3], color="k", lw=.5)
a.text(x + .7, 2, f"p = {pval['pct_pp']:.2g}", va="center", fontsize=7.5)
a.set_xlim(min(41, pts.pct_area.min() - 1), max(66, x + 5)); a.set_xlabel("% analysed tissue area")
a.spines[["top", "right"]].set_visible(False)
fig.savefig(P("panels", "FigureS14E.pdf"), dpi=600)
