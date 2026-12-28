#!/usr/bin/env python3
"""Figure 5B (GDX version): pericentral / periportal share of each csb177 section.

usage: python -I figure_4b_gdx.py <parts_dir> <samples.csv> <segment_per_slide.csv> <segment_tests.csv> <out_prefix>
                                  [artwork_dir]
reads  <parts_dir>/*.map.npz from fish_zone_segment.py (label 0 background,
       1 excluded tissue, 2 PC, 3 PP; 5.2 um/px)
       <artwork_dir>/rna_fish_slide.png and slide_scanner.png for the heading row
       (default: an artwork/ folder beside <samples.csv>)
writes <out_prefix>.pdf       full panel: heading row, black rectangle with a
                                        3 mm field of every section + dot plot below
       <out_prefix>_plot.pdf  dot plot only
       <out_prefix>_points.csv, <out_prefix>_summary.csv, <out_prefix>_fields.csv

Same layout as the original 4B (segmented tissue on black above, one dot per
section below), now with female sham, male sham and male GDX. Every section is
shown (ordered by animal number) as a 3 mm circular field, so the PC/PP pattern
is visible; whole sections are in gdx_fish_segmentation_overview.jpg. The field
is chosen by rule, not by eye: the position (on a 52 um grid) with the most
analysed tissue, and among positions within 1% of that, the one closest to the
tissue centroid. Each field's own % PP is written to <out_prefix>_fields.csv
next to the section's. Excluded tissue (edge band, folds, debris) is black,
like the background.
Dot-plot rows: PC block (female sham, male sham, male GDX), then PP block in the
same order, so the GDX vs male sham PP comparison sits on adjacent rows.
Bars are group means, which is what the Welch test compares (the original used
medians). Open circles = GDX. PC = 100 - PP of the analysed tissue (two-probe
local-z rule). Two p values are drawn, each as a bracket spanning exactly the
two rows it tests, so that neither can be read as the other comparison: female
sham versus male sham on the PC rows and male sham versus male GDX on the PP
rows. Both are the Welch tests in segment_tests.csv (subset all, metric pct_pp);
the script recomputes both and stops if either disagrees, and checks every map's
% PP against segment_per_slide.csv. Because the two-probe rule makes PC the
complement of PP, each test gives the same p on either block, so a bracket can
sit in whichever block has room beside it.
The heading row is drawn whole: RNA-FISH, the slide with its two coloured
squares, an arrow, the slide scanner, an arrow and "zones". The slide and the
scanner are the pictures that used to be added in Illustrator, now read from
<artwork_dir> and placed at the page points they occupied there, so the panel
can be linked instead of assembled by hand. The page stays transparent.
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from scipy.signal import fftconvolve

parts_dir, samples_csv, seg_csv, tests_csv, out = sys.argv[1:6]
art_dir = sys.argv[6] if len(sys.argv) > 6 else os.path.join(os.path.dirname(samples_csv), "artwork")
PAL = {"f_s_v": ("#bf2e2e", "#ff6969"), "m_s_v": ("#205cbc", "#7ba7ff"), "m_g_v": ("#205cbc", "#7ba7ff")}
GLAB = {"f_s_v": "♀ sham", "m_s_v": "♂ sham", "m_g_v": "♂ GDX"}
GROUPS = ["f_s_v", "m_s_v", "m_g_v"]
NCOL = 6
FIELD_MM = 3.0          # diameter of the circular field shown per section
SCALE_MM = 1

# ---------------------------------------------------------------- data + checks
seg = pd.read_csv(seg_csv)
assert len(seg) == 17 and seg["sample"].is_unique and set(seg.group) == set(GROUPS)
assert np.allclose(seg.pct_pc + seg.pct_pp, 100)
tests = pd.read_csv(tests_csv)


def welch(a, b, contrast):
    """Welch p, effect and 95% interval for group a against group b, checked against segment_tests.csv.

    EFFECT AND INTERVAL SINCE 28 DECEMBER 2026. James, of Figure 5A-B: "it feels like alot of negative
    data and subtle phenotypes. is there a better way to show the good stuff?" (answer 19, Option 3).
    Both brackets stay and all three groups stay; each bracket now prints the difference in percentage
    points of analysed tissue area with its 95% Welch interval, and a p ONLY where it is significant.
    Neither of this panel's two contrasts is, so neither p is printed here and both are in the legend.
    The interval is the one that belongs to the p already computed - the same Welch denominator and the
    same Welch-Satterthwaite degrees of freedom - so the bracket is one analysis and not two.
    """
    ref = tests.query(f"subset == 'all' and metric == 'pct_pp' and contrast == '{contrast}'")
    assert len(ref) == 1, contrast
    x, y = seg.loc[seg.group == a, "pct_pp"], seg.loc[seg.group == b, "pct_pp"]
    t = stats.ttest_ind(x, y, equal_var=False)
    assert abs(t.pvalue - ref.p_welch.iloc[0]) < 1e-6, (contrast, t.pvalue, ref.p_welch.iloc[0])
    assert abs(t.df - ref.df.iloc[0]) < 1e-6, (contrast, t.df, ref.df.iloc[0])
    diff = x.mean() - y.mean()
    assert abs(diff - ref["diff"].iloc[0]) < 1e-9, (contrast, diff, ref["diff"].iloc[0])
    half = stats.t.ppf(0.975, t.df) * abs(diff / t.statistic)
    return {"p": t.pvalue, "diff": diff, "lo": diff - half, "hi": diff + half}


p_gdx = welch("m_g_v", "m_s_v", "m_g_v vs m_s_v")
p_sex_t = welch("f_s_v", "m_s_v", "f_s_v vs m_s_v")
p, p_sex = p_gdx["p"], p_sex_t["p"]
MINUS = "\u2212"


def effect_lines(test, alpha=0.05):
    """The bracket's lines: the shift, its interval, and a p only where it is significant.

    EVERY BRACKET READS THE SAME WAY: the LOWER group of the pair minus the UPPER one, in the block's
    own quantity. That needs no sign change in either bracket, and it is worth saying why, because
    PC = 100 - PP exactly. The sex bracket is computed as female minus male on % PP; on the PC block
    it is read as male minus female, and PC_male - PC_female = PP_female - PP_male, so the two sign
    changes cancel and the stored difference is already the number to print. The GDX bracket is
    computed as GDX minus sham on % PP and printed on the PP block, so it is that number outright.
    Every minus is U+2212, never a hyphen.
    """
    plain = lambda v: f"{v:.1f}".replace("-", MINUS)
    # THREE SHORT LINES, NOT ONE. The panel is 152 pt wide and the bracket stands at the right of the
    # data, so a label has about 31 pt of page left to it. "(-6.2, 0.0)" is 31 of them on one line and
    # reaches the page edge; the effect, the words "95% CI" and the two bounds are 20, 19 and 26 pt,
    # and the assertion at the foot of this file measures the drawn text against the page.
    lines = [f"{test['diff']:+.1f} pp".replace("-", MINUS), "95% CI",
             f"{plain(test['lo'])}, {plain(test['hi'])}"]
    if test["p"] < alpha:
        lines.append(f"p = {test['p']:.3f}")
    return lines

meta = pd.read_csv(samples_csv)
maps = []
for fn in sorted(os.listdir(parts_dir)):
    if not fn.endswith(".map.npz"):
        continue
    z = np.load(os.path.join(parts_dir, fn))
    file = fn[:-len(".map.npz")]
    sid = "csb177_" + re.search(r"CSB177_(\d+)", file).group(1)
    r = seg.loc[seg.file == file]
    assert len(r) == 1 and abs(r.pct_pp.iloc[0] - float(z["pct_pp"])) < 0.01, file
    assert meta.loc[meta.sequencing_name == sid, "group"].iloc[0] == r.group.iloc[0]
    lab = z["lab"]
    ys, xs = np.nonzero(lab)
    maps.append(dict(sid=sid, num=int(sid.split("_")[1]), group=r.group.iloc[0], um=float(z["um"]),
                     lab=lab[ys.min():ys.max() + 1, xs.min():xs.max() + 1]))
assert len(maps) == 17
um = maps[0]["um"]
assert all(abs(m["um"] / um - 1) < 1e-3 for m in maps)

rows = [(grp, z) for z in ("PC", "PP") for grp in GROUPS]      # PC block, then PP block
YPOS = [0, 1, 2, 3.6, 4.6, 5.6]                                  # gap between the two blocks
pts = []
for i, (grp, z) in enumerate(rows):
    for _, r in seg.loc[seg.group == grp].iterrows():
        pts.append(dict(row=i, group=grp, zone=z, sample=r["sample"], pump_status=r.pump_status,
                        pct_area=r.pct_pc if z == "PC" else r.pct_pp))
pts = pd.DataFrame(pts)
summ = pts.groupby(["row", "group", "zone"], as_index=False).agg(
    n=("pct_area", "size"), mean_pct=("pct_area", "mean"), median_pct=("pct_area", "median"),
    sd_pct=("pct_area", "std"))


# ---------------------------------------------------------------- composite image
def rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float) / 255


def pick_field(lab, um):
    """Centre of the FIELD_MM disk with the most analysed tissue (ties -> nearest centroid)."""
    f = 10                                            # search on a 52 um grid
    an = (lab >= 2).astype(float)
    hh, ww = (an.shape[0] // f) * f, (an.shape[1] // f) * f
    small = an[:hh, :ww].reshape(hh // f, f, ww // f, f).mean(axis=(1, 3))
    rs = FIELD_MM * 1000 / 2 / (um * f)
    yy, xx = np.mgrid[-int(rs):int(rs) + 1, -int(rs):int(rs) + 1]
    disk = (yy ** 2 + xx ** 2 <= rs ** 2).astype(float)
    cov = fftconvolve(small, disk, mode="same") / disk.sum()
    r0 = int(np.ceil(rs))
    cov[:r0], cov[-r0:], cov[:, :r0], cov[:, -r0:] = 0, 0, 0, 0
    ys, xs = np.nonzero(small > 0)
    cy, cx = ys.mean(), xs.mean()
    cand = np.argwhere(cov >= 0.99 * cov.max())
    best = cand[np.argmin((cand[:, 0] - cy) ** 2 + (cand[:, 1] - cx) ** 2)]
    return int(best[0] * f + f // 2), int(best[1] * f + f // 2), float(cov.max())


R = int(round(FIELD_MM * 1000 / 2 / um))
D = 2 * R + 1
yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
inside = yy ** 2 + xx ** 2 <= R ** 2
gap = D // 12
comp = np.zeros((3 * D + 4 * gap, NCOL * D + (NCOL + 1) * gap, 3))
fields = []
for r_i, grp in enumerate(GROUPS):
    lut = np.stack([np.zeros(3), np.zeros(3), rgb(PAL[grp][0]), rgb(PAL[grp][1])])
    for c_i, m in enumerate(sorted([m for m in maps if m["group"] == grp], key=lambda m: m["num"])):
        lab = np.pad(m["lab"], R)
        cy, cx, cov = pick_field(lab, um)
        crop = lab[cy - R:cy + R + 1, cx - R:cx + R + 1].copy()
        crop[~inside] = 0
        y0, x0 = gap + r_i * (D + gap), gap + c_i * (D + gap)
        comp[y0:y0 + D, x0:x0 + D] = lut[crop]
        n_pc, n_pp = int((crop == 2).sum()), int((crop == 3).sum())
        fields.append(dict(sample=m["sid"], group=grp, field_centre_y_um=round((cy - R) * um),
                           field_centre_x_um=round((cx - R) * um), field_analysed_frac=round(cov, 3),
                           field_pct_pp=100 * n_pp / (n_pc + n_pp),
                           section_pct_pp=seg.loc[seg["sample"] == m["sid"], "pct_pp"].iloc[0]))
fields = pd.DataFrame(fields)
h = w = D
CH, CW = comp.shape[:2]


# ---------------------------------------------------------------- drawing
EFFECT_TEXT = []


def draw_plot(ax, fs, k=1):
    """Dot plot with type of fs points; k scales the points and the lines that carry data."""
    rng = np.random.default_rng(1)
    for i, (grp, z) in enumerate(rows):
        col = PAL[grp][0 if z == "PC" else 1]
        d = pts.loc[pts.row == i]
        y = YPOS[i] + rng.uniform(-0.15, 0.15, len(d))
        ax.scatter(d.pct_area, y, s=14 * k ** 2, linewidths=1.0 * k,  # 20% smaller diameter than s=22 (21 Dec)
                   zorder=3,
                   facecolors="white" if grp == "m_g_v" else col, edgecolors=col)
        m = summ.loc[summ.row == i, "mean_pct"].iloc[0]
        ax.plot([m, m], [YPOS[i] - 0.38, YPOS[i] + 0.38], color=col, lw=1.6 * k, zorder=2)
    ax.set_yticks(YPOS)
    ax.set_yticklabels([GLAB[g] for g, _ in rows])
    for t, (grp, z) in zip(ax.get_yticklabels(), rows):
        t.set_color(PAL[grp][0 if z == "PC" else 1])
    ax.tick_params(axis="y", length=0, pad=2 * k)
    for z, ys in (("PC", YPOS[:3]), ("PP", YPOS[3:])):
        ax.text(-0.40, 1 - (np.mean(ys) + 0.6) / (YPOS[-1] + 1.2), z, transform=ax.transAxes,
                ha="center", va="center", rotation=90, fontsize=fs, fontweight="bold")
    ax.set_ylim(YPOS[-1] + 0.6, -0.6)
    ax.axvline(50, color="0.75", lw=0.5 * k, ls=(0, (2, 2)), zorder=4)  # dashed reference line above the points
    ax.set_xlabel("% analysed tissue area")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    # One bracket per comparison, each spanning only its own pair of rows, at the same x so
    # that the panel keeps its page: the sex contrast goes on the PC block, which has nothing
    # to its right, rather than nesting a second bracket further out and widening the page.
    x = pts.pct_area.max() + 0.6
    # The bracket's text is the effect and its interval on two lines, set on the bracket's middle. Two
    # lines rather than one because the panel's right margin is 42 pt and "(-6.2, 0.0)" is 40 of them;
    # a single line would run off the page. The effect is the LOWER group minus the UPPER one of the
    # pair the bracket spans, which the legend states, and it is the block's own quantity: the PC
    # bracket prints the pericentral difference, not the periportal one it was computed from.
    for group_a, group_b, zone, test in (("f_s_v", "m_s_v", "PC", p_sex_t),
                                         ("m_s_v", "m_g_v", "PP", p_gdx)):
        ya, yb = YPOS[rows.index((group_a, zone))], YPOS[rows.index((group_b, zone))]
        ax.plot([x, x + 0.4, x + 0.4, x], [ya, ya, yb, yb], color="k", lw=0.5 * k, clip_on=False)
        lines = effect_lines(test)
        step = 0.42
        for j, line in enumerate(lines):
            EFFECT_TEXT.append(ax.text(x + 0.7, (ya + yb) / 2 + (j - (len(lines) - 1) / 2) * step,
                                       line, va="center", ha="left", fontsize=fs, clip_on=False))
    ax.set_xlim(41, 59)
    ax.set_xticks([45, 50, 55])


FS = 7.5
# Axis lines and ticks at 0.2 pt, after 1B, 1C and 1D. matplotlib line widths
# are already points, so these are the printed widths; the dashed 50% reference line, the p-value bracket
# and the scale bar are data furniture and keep their own weights.
plt.rcParams.update({"font.family": "Arial", "font.size": FS, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "axes.linewidth": 0.2, "xtick.major.width": 0.2, "ytick.major.width": 0.2})

# Full panel: a page of 152 x 223 pt laid out in points from its top left corner. Below the heading row it is the
# former 62 mm page at the 82.8% at which that had been placed in Figure 4 (panels are linked at
# 100%), but with type at 7 pt, the least the paper allows, instead of the 6.2 pt it came to.
PAGE_W, PAGE_H = 152, 223
K, FS_PANEL = 0.8285, 7
fig = plt.figure(figsize=(PAGE_W / 72, PAGE_H / 72))


def axes_at(x, y, width, height):
    return fig.add_axes([x / PAGE_W, 1 - (y + height) / PAGE_H, width / PAGE_W, height / PAGE_H])


# The slide and the scanner, the heading row's two pictures, at the page points they occupied in
# FCGL_Fig4.ai (x and y of the top left corner, width, height), so that the link needs no repositioning.
# They go on their own axes first, so the squares and the type below are drawn over them.
# interpolation="none" keeps them at their own 1130 and 1159 dpi instead of resampling to the figure's.
for png, (px, py, pw, ph) in (("rna_fish_slide.png", (19.832, 18.036, 29.960, 10.964)),
                              ("slide_scanner.png", (68.774, 13.109, 20.000, 21.367))):
    pic = plt.imread(os.path.join(art_dir, png))
    assert abs(pic.shape[1] / pic.shape[0] / (pw / ph) - 1) < 1e-3, (png, pic.shape)   # never stretched
    ax_pic = axes_at(px, py, pw, ph)
    ax_pic.imshow(pic, interpolation="none", aspect="equal")
    ax_pic.set_axis_off()

page = axes_at(0, 0, PAGE_W, PAGE_H)
page.set(xlim=(0, PAGE_W), ylim=(PAGE_H, 0))
page.set_axis_off()
page.text(60.9, 8, "RNA-FISH", fontsize=8)
for x in (54.4, 90.5):                  # slide -> scanner, scanner -> zones
    page.plot([x, x + 9], [23.8, 23.8], color="k", lw=0.4, solid_capstyle="butt")
    page.fill([x + 12.17, x + 8.71, x + 8.71], [23.8, 21.8, 25.8], color="k", lw=0)
page.text(104.4, 26.1, "zones", fontsize=8)
# The two squares on the slide: the pericentral and periportal probes, in the Cyp2e1 and Cyp2f2 colours.
for sx, colour in ((32.070, "#e54141"), (38.156, "#4173d8")):
    page.fill([sx, sx + 5.203, sx + 5.203, sx], [20.916, 20.916, 26.119, 26.119], color=colour, lw=0)

axi = axes_at(29.12, 48.39, 101.92, 101.92 * CH / CW)      # centred over the dot-plot axes
axi.imshow(comp, interpolation="none", aspect="equal")
axi.set_axis_off()
for r_i, grp in enumerate(GROUPS):
    yc = (gap + r_i * (h + gap) + h / 2) / CH
    axi.text(-0.03, 1 - yc, GLAB[grp], transform=axi.transAxes, ha="right", va="center", fontsize=FS_PANEL)
# scale bar in the empty last cell of the GDX row, a little left of its middle so that the label clears the edge
bar = SCALE_MM * 1000 / um
x1 = CW - 1.6 * gap - w / 2 + bar / 2
yb_ = CH - gap - h / 2
axi.plot([x1 - bar, x1], [yb_, yb_], color="white", lw=1.2 * K, solid_capstyle="butt")
axi.text(x1 - bar / 2, yb_ - h * 0.08, f"{SCALE_MM} mm", color="white", ha="center", va="bottom", fontsize=FS_PANEL)
axp = axes_at(39.31, 110.13, 81.54, 90.58)
draw_plot(axp, FS_PANEL, K)
axp.tick_params(axis="x", length=3.5 * K, pad=3.5 * K)
axp.tick_params(labelsize=FS_PANEL)
axp.xaxis.labelpad = 2.4
axp.xaxis.label.set_size(FS_PANEL)
# The effect-and-interval text runs outside its axes on purpose (clip_on=False), so it is the one
# thing in the panel that can leave the page without matplotlib saying so. Measured on the real
# renderer, at the real type, and the page is 152 pt wide.
fig.canvas.draw()
right_pt = max(t.get_window_extent().x1 for t in EFFECT_TEXT) / fig.dpi * 72
assert right_pt < PAGE_W - 0.5, f"a Figure 5B effect label reaches {right_pt:.2f} pt of a {PAGE_W} pt page"
print(f"Figure 5B effect labels reach {right_pt:.2f} pt of the {PAGE_W} pt page")
fig.savefig(f"{out}.pdf", dpi=600, transparent=True)
plt.close(fig)

# plot only
fig, ax = plt.subplots(figsize=(62 / 25.4, 56 / 25.4))
fig.subplots_adjust(left=0.27, right=0.83, top=0.97, bottom=0.18)      # room for the p value right of the axis
draw_plot(ax, FS)
fig.savefig(f"{out}_plot.pdf")
plt.close(fig)

pts.to_csv(f"{out}_points.csv", index=False)
fields.to_csv(f"{out}_fields.csv", index=False)
print(fields.to_string(index=False))
summ.to_csv(f"{out}_summary.csv", index=False)
print(summ.to_string(index=False))
print("GDX vs male sham, % PP, Welch p = {:.4f}, diff {:+.3f} pp (95% CI {:+.3f} to {:+.3f})".format(
    p_gdx["p"], p_gdx["diff"], p_gdx["lo"], p_gdx["hi"]))
print("Female sham vs male sham, % PP, Welch p = {:.4f}, diff {:+.3f} pp (95% CI {:+.3f} to {:+.3f})".format(
    p_sex_t["p"], p_sex_t["diff"], p_sex_t["lo"], p_sex_t["hi"]))
pd.DataFrame([dict(block="PC", contrast="male sham minus female sham", **p_sex_t),
              dict(block="PP", contrast="male GDX minus male sham", **p_gdx)]).to_csv(
    f"{out}_effects.csv", index=False)
