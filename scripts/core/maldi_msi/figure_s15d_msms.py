#!/usr/bin/env python3
"""Figure S15D: on-tissue iPRM-PASEF MS/MS of the four lipids named in Figure 5H (MALDI experiment 4).

usage: python3 -I figure_s15d_msms.py <repo>/data/maldi_msi/expt4 <out.pdf>

No raw export of this acquisition exists, so the plots are the validation report's own images
(msms_report/, see its README). They are embedded as pixels, never digitised or redrawn. What the
script does to them:
  * crop each image to its plot area; the ion images are cropped to the two tissue-microarray cores,
    which leaves out the tissue-free background square;
  * mobilograms and spectra: map every pixel to grey by its distance from white, and drop the software's
    own peak labels, header and calibration markers (only pixels of the trace colour that rise unbroken
    from the baseline are kept), because that type is unreadable at this size;
  * heat maps and ion images: pixels unchanged.
Lipids, ion forms and fragment m/z are type set from msms_identifications.csv; axis values are the report's
own ticks at their measured pixel positions. Precursor m/z are the two-decimal values the manuscript uses.
Every element is placed in absolute page millimetres. The build stops if a labelled fragment has no
peak under it, or if two labels, or a label and a trace, touch.
"""
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("agg")     # text is measured on the raster canvas; savefig writes the PDF
matplotlib.rcParams.update({"pdf.fonttype": 42, "font.family": "Arial"})
from matplotlib import image as mpimg
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

PAGE = (174.0, 84.0)      # mm: the figure may be 297 mm high, which leaves 84.9 mm for this row
PT = 7
MM = 1 / 25.4

# file stem, precursor m/z as printed in the manuscript
LIPIDS = {"PI 40:6": ("PI_40_6", "909.55"), "PI 36:2": ("PI_36_2", "861.55"),
          "SM 40:1;O2": ("SM_40_1_O2", "771.64"), "CerP 40:1;O2": ("CerP_40_1_O2", "700.56")}

# ---- positions measured on the report's images (pixels) ----
MOB_BOX = (68, 1557, 3, 330)                      # x0, x1, y0, y1 of the plot area
MOB_X = {"1.25": 115, "1.30": 348, "1.35": 580, "1.40": 812, "1.45": 1043, "1.50": 1275, "1.55": 1508}
MOB_Y = {"0": 328, "20": 185, "40": 42}           # report: 0, 2 and 4 x 10^7
MOB_APEX = {"CerP 40:1;O2": (515, 270), "SM 40:1;O2": (838, 214), "PI 36:2": (1038, 16), "PI 40:6": (1234, 158)}
SPEC_BOX = (68, 1557, 3, 372)
SPEC_X = {mz: 150.4 + (mz - 100) * 1.6525 for mz in (200, 400, 600, 800)}
TRACE = {"PI 40:6": (60, 48, 143), "PI 36:2": (112, 170, 209), "SM 40:1;O2": (0, 0, 0), "CerP 40:1;O2": (77, 109, 243)}
SPEC_Y = {"PI 40:6": {"0": 372, "1": 175}, "PI 36:2": {"0": 372, "1": 236, "2": 100},
          "SM 40:1;O2": {"0": 372, "1": 157}, "CerP 40:1;O2": {"0": 372, "0.1": 214, "0.2": 55}}
ISO = {  # plot area, m/z ticks, 1/K0 ticks
    "PI 40:6": ((74, 1005, 2, 198), {"909.2": 316, "909.6": 595}, {"1.505": 48, "1.485": 153}),
    "PI 36:2": ((77, 1008, 2, 209), {"861.2": 288, "861.6": 597}, {"1.46": 54, "1.44": 144}),
    "SM 40:1;O2": ((79, 1010, 2, 193), {"771.3": 264, "771.7": 566}, {"1.42": 42, "1.40": 140}),
    "CerP 40:1;O2": ((74, 1005, 2, 212), {"700.2": 261, "700.6": 543}, {"1.35": 108, "1.33": 193})}
CORES = (262, 391, 60, 314)                       # both cores, 1 px clear of their outlines
SCALE_5MM = 110                                   # the report's own 5 mm bar, px 22 to 132
RAMP = (625, 753, 339, 345)                       # the report's own colour ramp, between its end marks

# fragment label: side of the peak it stands on, and height of its baseline above the axis (fraction of plot)
FRAGMENTS = {
    "PI 40:6": {"241.01": ("left", .30), "283.27": ("left", .58), "327.23": ("right", .66),
                "581.31": ("left", .52), "625.28": ("right", .15)},
    "PI 36:2": {"241.01": ("left", .58), "279.23": ("over", .76), "283.27": ("right", .48),
                "577.28": ("left", .19), "581.31": ("right", .70)},
    "SM 40:1;O2": {"168.04": ("right", .58), "449.32": ("over", .08)},
    "CerP 40:1;O2": {"78.96": ("leader", .82), "96.97": ("right", .55), "360.23": ("left", .15), "378.24": ("right", .27)}}


class Page:
    def __init__(self):
        self.fig = plt.figure(figsize=(PAGE[0] * MM, PAGE[1] * MM), dpi=1200)  # high, so hinting does not widen measured type
        self.renderer = self.fig.canvas.get_renderer()
        self.boxes, self.resolution = [], []

    def text(self, x, y, s, ha="left", weight="normal", rot=0, group=None):
        t = self.fig.text(x / PAGE[0], 1 - y / PAGE[1], s, fontsize=PT, ha=ha, va="baseline", weight=weight,
                          rotation=rot, rotation_mode="anchor")
        b = t.get_window_extent(self.renderer)
        k = 25.4 / self.fig.dpi
        box = (b.x0 * k, PAGE[1] - b.y1 * k, b.x1 * k, PAGE[1] - b.y0 * k)
        assert box[0] >= -.05 and box[2] <= PAGE[0] + .05 and box[1] >= -.05 and box[3] <= PAGE[1] + .6, ("off the page", s, box)
        self.boxes.append((s, box, group))
        return box

    def run(self, x, y, parts, ha="left", rot=0):
        """One line of (text, weight) parts, centred or starting at x (or centred at y when rotated)."""
        def advance(s, weight):                          # a window extent drops outer spaces, so measure between bars
            ends = []
            for probe in ("|" + s + "|", "||"):
                t = self.fig.text(0, 0, probe, fontsize=PT, weight=weight)
                ends.append(t.get_window_extent(self.renderer).width)
                t.remove()
            return (ends[0] - ends[1]) * 25.4 / self.fig.dpi
        widths = [advance(*part) for part in parts]
        start = -sum(widths) / 2 if ha == "center" else 0
        for (s, weight), w in zip(parts, widths):
            self.text(x if rot else x + start, y - start if rot else y, s, weight=weight, rot=rot, group=parts[0][0])
            start += w

    def rule(self, x0, y0, x1, y1, lw=.2, colour="black", **kw):
        self.fig.add_artist(Line2D([x0 / PAGE[0], x1 / PAGE[0]], [1 - y0 / PAGE[1], 1 - y1 / PAGE[1]], lw=lw,
                                   color=colour, solid_capstyle="butt", **kw))

    def image(self, name, pixels, x, y, w, h):
        ax = self.fig.add_axes([x / PAGE[0], 1 - (y + h) / PAGE[1], w / PAGE[0], h / PAGE[1]])
        ax.imshow(pixels, interpolation="none", aspect="auto")
        ax.axis("off")
        self.resolution.append((name, pixels.shape[1], pixels.shape[0], w, h,
                                pixels.shape[1] / (w * MM), pixels.shape[0] / (h * MM)))

    def axes(self, x, y, w, h):
        self.rule(x, y, x, y + h)
        self.rule(x, y + h, x + w, y + h)

    def check(self):
        for i, (s, a, g) in enumerate(self.boxes):
            for t, b, k in self.boxes[i + 1:]:
                if g is not None and g == k:
                    continue
                assert min(a[2], b[2]) - max(a[0], b[0]) < .05 or min(a[3], b[3]) - max(a[1], b[1]) < .05, ("labels touch", s, t)


def read(folder, name, box=None):
    a = mpimg.imread(os.path.join(folder, "msms_report", name + ".png"))
    a = np.rint(a[..., :3] * 255).astype(np.uint8)
    return a if box is None else a[box[2]:box[3], box[0]:box[1]]


def grey(a):
    """One monotonic map for every trace: white stays white, all four trace colours become black."""
    ink = np.clip((255 - a.min(axis=2).astype(float)) / 143, 0, 1)
    return np.repeat(np.rint(255 * (1 - ink)).astype(np.uint8)[..., None], 3, axis=2)


def trace_only(a, colour):
    """Pixels of the trace colour that rise from the baseline without a white gap; the rest is annotation.

    Annotation printed across a stem hides it in the report, so ink with trace above it in the same column counts as stem.
    The off-scale precursor is drawn with breaks near the baseline; its columns keep all their trace pixels."""
    trace, ink = (a == np.array(colour)).all(axis=2), a.min(axis=2) < 255
    keep = np.zeros(trace.shape, bool)
    for c in range(a.shape[1]):
        white = np.flatnonzero(~ink[::-1, c])
        run = white[0] if len(white) else len(ink)
        rows = np.flatnonzero(trace[len(ink) - run:, c]) + len(ink) - run
        if len(rows):
            keep[rows[0]:, c] = True
        if trace[:, c].sum() > 150:
            keep[trace[:, c], c] = True
    out = np.full(a.shape, 255, np.uint8)
    out[keep] = 0
    return out, keep, int((trace & ~keep).sum())


def main(folder, out):
    rows = list(csv.DictReader(open(os.path.join(folder, "msms_identifications.csv"), encoding="utf-8")))
    by = {k: [r for r in rows if r["lipid"] == k] for k in LIPIDS}
    assert sum(map(len, by.values())) == len(rows) and all(by.values())
    pg = Page()

    # ---------------------------------------------------- precursor mobilograms
    x, y, w, h = 10.5, 5.0, 77.0, 16.2
    x0, x1, y0, y1 = MOB_BOX
    pg.image("precursor mobilograms", grey(read(folder, "mobilograms", MOB_BOX)), x, y, w, h)
    pg.axes(x, y, w, h)
    sx, sy = w / (x1 - x0), h / (y1 - y0)
    for s, px in MOB_X.items():
        pg.rule(x + (px - x0) * sx, y + h, x + (px - x0) * sx, y + h + .7)
        pg.text(x + (px - x0) * sx, y + h + 3.2, s, "center")
    for s, py in MOB_Y.items():
        pg.rule(x - .7, y + (py - y0) * sy, x, y + (py - y0) * sy)
        pg.text(x - 1.1, y + (py - y0) * sy + .88, s, "right")
    for lipid, (px, py) in MOB_APEX.items():
        pg.text(x + (px - x0) * sx, y + (py - y0) * sy - .8, lipid, "center")
    pg.run(x + w / 2, y + h + 6.4, [("Precursor mobility ", "bold"), ("1/K0 (V·s/cm²)", "normal")], "center")
    pg.run(2.3, y + h / 2, [("Intensity", "bold")], "center", 90)
    pg.run(5.0, y + h / 2, [("(millions)", "normal")], "center", 90)

    # ---------------------------------------------------- precursor ion images
    px_mm = 25.4 / 300
    iw, ih = (CORES[1] - CORES[0]) * px_mm, (CORES[3] - CORES[2]) * px_mm
    left, pitch = 98.6, 16.3
    pg.run(left - 1.6, y + ih / 2, [("Precursor", "bold"), (" ion images", "normal")], "center", 90)
    for i, (lipid, (stem, _)) in enumerate(LIPIDS.items()):
        whole = read(folder, "ion_image_" + stem)
        tissue = np.argwhere(whole[:325, :450].max(axis=2) > 40)
        assert tissue[:, 1].min() > CORES[0] and tissue[:, 1].max() < CORES[1] - 1 and tissue[:, 0].min() > CORES[2] \
            and tissue[:, 0].max() < CORES[3] - 1, "the crop cuts a core"
        pg.image("precursor ion images", whole[CORES[2]:CORES[3], CORES[0]:CORES[1]], left + i * pitch, y, iw, ih)
        pg.text(left + i * pitch + iw / 2, y - 1.0, lipid, "center")
    bx = PAGE[0] - 11.0
    pg.image("ion image colour ramp", read(folder, "ion_image_PI_40_6", RAMP), bx, y + 4.0, 10.8, 1.6)
    pg.text(bx, y + 8.4, "0%", "left")
    pg.text(bx + 10.8, y + 8.4, "100%", "right")
    pg.rule(bx + 10.8 - SCALE_5MM * px_mm, y + ih - 3.4, bx + 10.8, y + ih - 3.4, lw=.8)
    pg.text(bx + 10.8 - SCALE_5MM * px_mm / 2, y + ih - .2, "5 mm", "center")

    # ---------------------------------------------------- MS/MS spectra, 2 x 2
    x0, x1, y0, y1 = SPEC_BOX
    h, tops = 12.2, (33.9, 51.3)
    sx, sy = w / (x1 - x0), h / (y1 - y0)
    for i, (lipid, (stem, precursor)) in enumerate(LIPIDS.items()):
        x, y = (10.5, 97.0)[i % 2], tops[i // 2]
        spectrum, keep, lost = trace_only(read(folder, "msms_" + stem, SPEC_BOX), TRACE[lipid])
        print(f"{lipid}: {lost} trace-coloured pixels dropped with the annotation")
        pg.image("MS/MS spectra", spectrum, x, y, w, h)
        pg.axes(x, y, w, h)
        annotation, ion = by[lipid][0]["ms_ms_annotation"], by[lipid][0]["ion_form"].replace("]-", "]−").replace("[M-", "[M−")
        chains = annotation.replace(lipid, "").replace("PI ", "").strip(" ()")
        pg.run(x, y - 1.1, [(lipid, "bold"), (f" ({chains}), {ion}", "normal")])
        for s, py in SPEC_Y[lipid].items():
            pg.rule(x - .7, y + (py - y0) * sy, x, y + (py - y0) * sy)
            pg.text(x - 1.1, y + (py - y0) * sy + (.88 if s != "0" else .6), s, "right")
        for mz, px in SPEC_X.items():
            pg.rule(x + (px - x0) * sx, y + h, x + (px - x0) * sx, y + h + .7)
            if i > 1:
                pg.text(x + (px - x0) * sx, y + h + 3.2, str(mz), "center")
        if i > 1:
            pg.text(x + w, y + h + 3.2, "m/z", "right", weight="bold")
        heights = keep.sum(axis=0)
        printed = {f"{float(r['fragment_mz']):.2f}": float(r["fragment_mz"]) for r in by[lipid]}
        assert set(printed) == set(FRAGMENTS[lipid]), ("fragment table changed", lipid)
        labels = [(s, mz, *FRAGMENTS[lipid][s]) for s, mz in printed.items()]
        labels.append((precursor, float(precursor), "left", .82))
        for s, mz, side, up in labels:
            guess = 150.4 + (mz - 100) * 1.6525 - x0
            near = np.arange(int(guess) - 2, int(guess) + 4)
            column = near[np.argmax(heights[near])]
            top = heights[column]
            around = np.r_[heights[column - 12:column - 5], heights[column + 6:column + 13]]
            assert top > 2 * np.median(around), ("no peak under the label", lipid, s)
            fx, base = x + (column + .5) * sx, y + h * (1 - up)
            if side == "leader":                         # no room beside the stem: name it from above
                pg.rule(fx, base + .5, fx, y + h - top * sy - .4, colour=".55", linestyle=(0, (2, 2)))
                box = pg.text(fx - 1.2, base, s, "left")
            elif side == "over":
                box = pg.text(fx, base, s, "center") if s != "279.23" else pg.text(fx - 1.2, base, s, "left")
            else:
                box = pg.text(fx + (.7 if side == "right" else -.7), base, s, {"left": "right", "right": "left"}[side])
            c0, c1 = (max(int((v - x) / sx), 0) for v in (box[0], box[2]))
            r0, r1 = (max(int((v - y) / sy), 0) for v in (box[1], box[3] - .45))   # .45 mm: empty descender space
            assert not keep[r0:r1, c0:c1 + 1].any(), ("label on the trace", lipid, s)
    pg.run(2.3 + 1.6, (tops[0] + tops[1] + h) / 2, [("MS/MS intensity ", "bold"), ("(millions)", "normal")], "center", 90)

    # ---------------------------------------------------- precursor isolation windows
    y, w, h, first = 72.3, 32.6, 8.2, 14.2
    pitch = (PAGE[0] - first - w) / 3
    for i, lipid in enumerate(LIPIDS):
        box, xt, yt = ISO[lipid]
        x = first + i * pitch
        pg.image("precursor isolation windows", read(folder, "isolation_" + LIPIDS[lipid][0], box), x, y, w, h)
        pg.axes(x, y, w, h)
        pg.text(x, y - 1.0, lipid, weight="bold")
        for s, px in xt.items():
            fx = x + (px - box[0]) / (box[1] - box[0]) * w
            pg.rule(fx, y + h, fx, y + h + .7)
            pg.text(fx, y + h + 3.2, s, "center")
        pg.text(x + w, y + h + 3.2, "m/z", "right", weight="bold")
        for s, py in yt.items():
            fy = y + (py - box[2]) / (box[3] - box[2]) * h
            pg.rule(x - .7, fy, x, fy)
            pg.text(x - 1.1, fy + .88, s, "right")
        lo, hi = by[lipid][0]["inverse_k0_window"].split("-")
        ticks = sorted(map(float, yt))
        assert abs(ticks[0] - float(lo)) < .0011 and abs(ticks[1] - float(hi)) < .0011, ("window ticks", lipid)
    pg.run(2.3, y + h / 2, [("Isolation", "bold")], "center", 90)
    pg.run(5.0, y + h / 2, [("1/K0", "normal")], "center", 90)

    pg.check()
    pg.fig.savefig(out, format="pdf", metadata={"CreationDate": None, "Title": "Figure S15D"})
    seen = set()
    for name, a, b, mw, mh, dx, dy in pg.resolution:
        if (name, a, b) not in seen:
            print(f"{name}: {a} x {b} px at {mw:.1f} x {mh:.1f} mm = {dx:.0f} x {dy:.0f} dpi")
        seen.add((name, a, b))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
