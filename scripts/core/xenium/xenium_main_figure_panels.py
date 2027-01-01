"""Figures 2E, S13E and S13F: Xenium Explorer exports placed as in the artwork.

  python -s scripts/core/xenium/xenium_main_figure_panels.py                 writes the canonical panels
  python -s scripts/core/xenium/xenium_main_figure_panels.py --output=DIR    writes panels and log to DIR
  python -s scripts/core/xenium/xenium_main_figure_panels.py --check=transcripts.parquet
                                                                             tests the placement on S-BIAD3448

Environment: scripts/core/xenium/environment.yml, with Arial installed; --check also needs pyarrow, which that
environment does not hold. Inputs and evidence: data/Xenium/image_panels/README.md.

All coordinates are points on the 612 x 792 artboards of FCGL_Fig2.ai and FCGL_Fig4.ai (y up), read from those files
on 25 December 2026. Only geometry is borrowed: tile boxes, vessel outlines, label positions, symbols and type. The
pixels are the exports', at the exports' own resolution, and the scale bars follow the scale bar that Xenium Explorer
burned into each export. The S13E and S13F male tile is the same export turned by 155.5 degrees; the PDF turns the image,
so no pixel is resampled.
Image changes, each applied to every pixel of all compared tiles:
  2E      none
  S13E, S13F inverted (255 - value), so transcripts are black on white. These exports carry a transparency channel that
          draws the soft edge of every dot. It has to be applied (pixels() below): without it the edges turn solid
          and the dots cover almost half as much area again.
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as Outline
from matplotlib.transforms import Affine2D
from PIL import Image

REPO = Path(__file__).resolve().parents[3]
INPUT = REPO / "data/Xenium/image_panels"
SRC, DATA = INPUT / "source_images", INPUT / "panel_data"
TILES = pd.read_csv(DATA / "main_figure_tiles.csv")
BAR_UM = 50
RED, BLUE, INK = (.898, .255, .255), (.255, .451, .847), (.137, .122, .125)
# left, bottom, right, top on the artboard. The page of each panel is exactly this region.
# A window is NOT the panel's place on the page it is assembled into. Everything this script draws is placed in
# the artwork's own coordinates, so moving a window moves the drawing WITHIN its page by the same amount and
# clips it at the page edge. The window was moved left 6.277 pt on 28 December 2026 with the right-edge
# alignment of the main figures; that pushed the drawing 6.277 pt right inside a page of unchanged width and
# cut 6.14 pt of ink off its right edge, so the window is back at the region the artwork gave it. The 6.277 pt
# move is in results/figure_panels/main_figure_layout.csv, which is where a panel's position belongs, and the
# committed Figure2E.pdf is what this window draws. The panel was Figure 2C, with four genes, until 1 January 2027;
# it now draws two of them on upright windows, and the full fields of all four stay below for check().
#
# THE CYP2C38 IMAGES LEFT FIGURE 5 ON 29 DECEMBER 2026. James: "replace the Cyp2c38 Xenium image with a
# panel on Aox3 sex inversion". They are not deleted, because they are the only in situ illustration of
# Cyp2c38's sex and zonation bias: the same page, in the same artwork coordinates and with the same tiles,
# is now the supplementary panel FigureS13F. Nothing about the drawing changed, only its name and figure.
# The rows of panel_data/main_figure_tiles.csv and main_figure_check.csv carry the names the panels have now
# (renamed on 1 January 2027; the placement and the check values are unchanged).
# Figure 4E is the Gls2 and Aox3 images, drawn by xenium_image_panels.py.
# These are windows on to the ARTWORK's coordinates, not where the panels sit today. On 28 December 2026 the
# Xenium C9 images left Figure 5 for the supplement as Figure S13E and the Cyp2c38 images slid right into the
# space C9 left. They are Figure 4E. A main panel is placed from results/figure_panels/main_figure_layout.csv; a
# supplementary panel is packed into a row by assemble_supplementary_figures.py, which needs no artboard position.
#
# `tiles` names the rows of main_figure_tiles.csv that a panel draws.
PAGES = {"Figure2E": (250.9, 268.0, 347.7, 417.0), "FigureS13F": (224.0, 369.9, 392.2, 536.0),
         "FigureS13E": (423.024, 369.9, 591.224, 536.0)}

# Closed Bezier outlines: start point, then three control points per segment relative to it.
CV_2G_F = [(-5.284, 8.392, -13.14, 12.945, -17.548, 10.17), (-21.956, 7.394, -21.246, -1.658, -15.962, -10.05),
           (-10.678, -18.442, -2.822, -22.995, 1.586, -20.22), (5.994, -17.445, 5.284, -8.392, 0, 0)]
CV_2G_M = [(2.545, 8.328, 1.691, 15.971, -1.908, 17.071), (-5.507, 18.171, -10.488, 12.311, -13.033, 3.983),
           (-15.578, -4.344, -14.724, -11.987, -11.125, -13.087), (-7.526, -14.187, -2.545, -8.328, 0, 0)]
CV_4_F = [(-3.137, 4.983, -7.193, 8.07, -9.059, 6.896), (-10.925, 5.721, -9.894, .729, -6.756, -4.254),
          (-3.619, -9.237, .437, -12.324, 2.303, -11.15), (4.168, -9.975, 3.138, -4.983, 0, 0)]
PT_4_F = [(-.79, 9.788, -3.489, 17.557, -6.027, 17.352), (-8.565, 17.147, -9.982, 9.046, -9.192, -.742),
          (-8.401, -10.53, -5.703, -18.299, -3.165, -18.094), (-.627, -17.889, .79, -9.788, 0, 0)]
PT_4_M = [(-.406, 5.702, -4.556, 10.016, -9.148, 9.645), (-13.74, 9.274, -18.595, 5.12, -17.924, -.557),
          (-17.242, -6.313, -8.513, -10.2, -7.482, -10.988), (-3.821, -13.786, 1.014, -14.235, 0, 0)]
CV_4_M = [(4.806, 6.477, 6.984, 13.004, 4.864, 14.577), (2.744, 16.15, -2.87, 12.174, -7.677, 5.697),
          (-12.483, -.781, -23.241, 2.255, -12.541, -8.88), (-10.712, -10.784, -4.806, -6.477, 0, 0)]
# The artwork's sex symbols, as PDF path operators.
FEMALE = """0 0 m -0.459 0 -0.907 -0.117 -1.345 -0.352 c -1.783 -0.587 -2.124 -0.924 -2.37 -1.364 c -2.615 -1.803 -2.738
-2.26 -2.738 -2.735 c -2.739 -3.493 -2.472 -4.14 -1.937 -4.675 c -1.402 -5.21 -0.758 -5.478 -0.004 -5.479 c 0.755 -5.479
1.401 -5.212 1.937 -4.678 c 2.473 -4.143 2.74 -3.497 2.74 -2.738 c 2.741 -2.263 2.618 -1.807 2.374 -1.367 c 2.129 -0.927
1.788 -0.59 1.35 -0.354 c 0.913 -0.118 0.462 0 0 0 c h 0.165 -5.776 m 0.164 -8.122 l 2.842 -8.123 l 2.842 -8.468 l 0.164
-8.466 l 0.162 -11.027 l -0.182 -11.027 l -0.181 -8.466 l -2.864 -8.464 l -2.864 -8.12 l -0.18 -8.121 l -0.179 -5.776 l
-0.58 -5.776 -1.017 -5.648 -1.494 -5.393 c -1.971 -5.138 -2.35 -4.766 -2.631 -4.278 c -2.912 -3.79 -3.054 -3.273 -3.053
-2.729 c -3.053 -2.2 -2.917 -1.692 -2.647 -1.206 c -2.377 -0.72 -2 -0.343 -1.517 -0.075 c -1.034 0.193 -0.526 0.327 0.006
0.327 c 0.536 0.326 1.042 0.191 1.526 -0.08 c 2.01 -0.351 2.386 -0.728 2.654 -1.212 c 2.922 -1.697 3.056 -2.204 3.055
-2.733 c 3.055 -3.546 2.776 -4.246 2.217 -4.835 c 1.658 -5.424 0.975 -5.738 0.165 -5.776 c h"""
MALE = """0 0 m -0.475 0 -0.938 -0.122 -1.391 -0.365 c -1.843 -0.609 -2.196 -0.957 -2.449 -1.412 c -2.702 -1.867 -2.829
-2.339 -2.829 -2.83 c -2.829 -3.614 -2.553 -4.283 -1.999 -4.836 c -1.446 -5.388 -0.779 -5.665 0.001 -5.665 c 0.785 -5.665
1.453 -5.388 2.007 -4.835 c 2.56 -4.282 2.836 -3.613 2.836 -2.829 c 2.836 -2.338 2.709 -1.866 2.456 -1.411 c 2.202 -0.957
1.849 -0.608 1.397 -0.365 c 0.944 -0.121 0.478 0 0 0 c h 3.51 5.364 m 3.728 5.267 l 4.712 1.249 l 4.368 1.159 l 3.51
4.664 l 1.351 0.03 l 1.947 -0.271 2.397 -0.678 2.703 -1.188 c 3.009 -1.699 3.162 -2.246 3.162 -2.829 c 3.162 -3.376 3.023
-3.9 2.746 -4.401 c 2.468 -4.901 2.079 -5.291 1.578 -5.571 c 1.078 -5.851 0.551 -5.991 0.001 -5.991 c -0.547 -5.991 -1.07
-5.851 -1.571 -5.572 c -2.072 -5.292 -2.461 -4.902 -2.738 -4.401 c -3.016 -3.901 -3.155 -3.377 -3.155 -2.83 c -3.155
-1.957 -2.846 -1.213 -2.229 -0.598 c -1.612 0.018 -0.863 0.326 0.018 0.326 c 0.332 0.326 0.665 0.272 1.02 0.163 c 3.191
4.815 l -0.049 3.216 l -0.194 3.535 l h"""

# Per gene, a female and a male tile: (left, bottom, width, height), right end and bottom of its scale bar, outlines as
# (vessel, start, segments, dash length). Text is (x, baseline, string, size, colour, style).
G2 = {"Cyp2b9": dict(female=((263.1519, 324.9279, 79.778, 79.778), (339.002, 329.929), [("CV", (315.5216, 369.842), CV_2G_F, 2.002)]),
                     male=((263.0154, 240.8432, 79.8455, 79.8455), (338.936, 245.478), [("CV", (309.9543, 278.7743), CV_2G_M, 2.048)]),
                     title=(289.3301, 409.4463, RED), labels=[(301.9844, 361.7061), (298.5801, 278.5557)]),
      "Nipal1": dict(female=((347.7726, 324.9279, 79.778, 79.778), (424.552, 329.927), [("CV", (400.1424, 369.8419), CV_2G_F, 2.002)]),
                     male=((347.7715, 240.9122, 79.7791, 79.8455), (424.487, 245.476), [("CV", (394.6772, 278.8432), CV_2G_M, 2.048)]),
                     title=(376.7109, 409.2852, RED), labels=[(386.605, 361.7061), (383.3652, 278.624)]),
      "C8a": dict(female=((432.5288, 324.9279, 79.778, 79.778), (508.51, 329.929), [("CV", (484.8985, 369.8419), CV_2G_F, 2.002)]),
                  male=((432.3923, 240.8432, 79.8455, 79.8455), (508.445, 245.478), [("CV", (479.3312, 278.7743), CV_2G_M, 2.048)]),
                  title=(466.7158, 408.999, BLUE), labels=[(471.3613, 361.7061), (467.957, 278.5557)]),
      "Slco1a1": dict(female=((517.1827, 324.9279, 79.778, 79.778), (593.564, 329.927), [("CV", (569.5525, 369.8419), CV_2G_F, 2.002)]),
                      male=((517.1152, 240.9121, 79.8455, 79.8455), (593.499, 245.476), [("CV", (564.0542, 278.8432), CV_2G_M, 2.048)]),
                      title=(542.6138, 409.1602, BLUE), labels=[(556.0151, 361.7061), (552.6802, 278.624)])}
# Upright windows on the same fields, all four 713 x 1177 export pixels at one scale (the male tiles stood 2% smaller), centred on the
# central vein; the outline moves and scales with the picture, the scale bar goes to the new corner.
WINDOW, SCALE, GAP = (713, 1177), 66 / 1177, 4
def upright(gene, sex, column):
    r = TILES[(TILES.panel == "2E") & (TILES.gene == gene) & (TILES.sex == sex)].iloc[0]
    assert r.rotation_deg == 0 and r.export_px_per_tile_px == 1
    box, _, ((vessel, start, segments, dash),) = G2[gene][sex]
    k = r.tile_width / box[2]                                      # export pixels per point of the wide tile
    v = flatten(outline(start, segments)); cx = ((v[:, 0].min() + v[:, 0].max()) / 2 - box[0]) * k
    dx = int(round(min(max(cx - WINDOW[0] / 2, 0), r.tile_width - WINDOW[0]))); dy = int((r.tile_height - WINDOW[1]) // 2)
    x, y = 263.1519 + column * (WINDOW[0] * SCALE + GAP), 404.7059 - 66 - (sex == "male") * (WINDOW[1] * SCALE + GAP)
    at = (x + ((start[0] - box[0]) * k - dx) * SCALE, y + ((start[1] - box[1]) * k - (r.tile_height - WINDOW[1] - dy)) * SCALE)
    segments = [tuple(p * k * SCALE for p in s) for s in segments]
    CROP[gene, sex] = (dx, dy); w, h = WINDOW[0] * SCALE, WINDOW[1] * SCALE
    return (x, y, w, h), (x + w - 3, y + 4), [(vessel, at, segments, dash)]
def windowed(r, gene, sex):
    r = r.copy(); dx, dy = CROP[gene, sex]
    r["tile_corner_px_x"] += dx; r["tile_corner_px_y"] += dy; r["tile_width"], r["tile_height"] = WINDOW
    return r
V = 7.3424                                      # pt, vessel labels of S13E and S13F
SPACE = 0.278 * V                               # an Arial space
def stacked(x, y, dx):                          # the two letters of a narrow vessel stand one above the other
    return (x, y), (x + dx, y - V)
G4 = {"FigureS13F": dict(gene="Cyp2c38", tiles="S13F", title=(296.8335, 527.0117), colours=((.749, .18, .18), (.125, .361, .737)),
        female=((239.6514, 448.0987, 151.4841, 73.4649), (387.3628, 453.2116),
                [("CV", (279.7892, 474.9215), CV_4_F, 2.018), ("PT", (358.7009, 490.4718), PT_4_F, 2.014)]),
        male=((239.5450, 370.1123, 151.5082, 73.6002), (387.3628, 374.6069),
              [("PT", (390.9024, 412.8226), PT_4_M, 1.98), ("CV", (256.7766, 402.1327), CV_4_M, 2.051)]),
        frames=((239.654, 448.099), (239.654, 370.195)), symbols=((230.9896, 490.1612), (229.8524, 407.2205)),
        labels=[*zip("CV", stacked(271.6621, 473.8437, 4 * SPACE - .528 * V)), *zip("PT", stacked(351.6562, 491.8145, .028 * V)),
                ("PT", (377.2861, 409.4238)), ("CV", (245.9541, 400.5957))]),
      "FigureS13E": dict(gene="C9", tiles="S13E", title=(508.1567, 527.0117), colours=((1, .412, .412), (.482, .655, 1)),
        female=((438.1757, 448.1058, 151.4841, 73.4649), (586.3928, 453.2188),
                [("CV", (478.6879, 474.9287), CV_4_F, 2.018), ("PT", (557.327, 490.479), PT_4_F, 2.014)]),
        male=((438.1993, 370.1195, 151.5082, 73.6002), (586.3928, 374.6141),
              [("PT", (589.5708, 412.8297), PT_4_M, 1.98), ("CV", (455.3219, 402.1399), CV_4_M, 2.051)]),
        frames=((438.275, 448.106), (438.254, 370.202)), symbols=((429.5892, 490.1684), (428.452, 407.2277)),
        labels=[*zip("CV", stacked(470.5605, 473.8506, 4 * SPACE - .528 * V)), *zip("PT", stacked(550.2822, 491.8213, .028 * V)),
                ("PT", (575.9551, 409.4316)), ("CV", (444.499, 400.6035))])}


def tile_row(panel, gene, sex):
    r = TILES[(TILES.panel == panel) & (TILES.gene == gene) & (TILES.sex == sex)]
    assert len(r) == 1, f"{panel} {gene} {sex}: {len(r)} rows in main_figure_tiles.csv"
    r = r.iloc[0]
    assert (r.x0_um > 5000) == (sex == "female"), f"{r.export}: the {sex} cores lie on the other side of the slide"
    assert abs(r.scale_bar_px / r.scale_bar_um / r.px_per_um - 1) < 0.005, f"{r.export}: scale bar and registration disagree"
    return r


def tile_to_export(r):
    """Tile pixels (origin top left) to export pixels: a crop, or for the S13F and S13E male tile a turn and a crop."""
    return Affine2D().scale(r.export_px_per_tile_px).rotate_deg(r.rotation_deg).translate(r.tile_corner_px_x, r.tile_corner_px_y)


def tile_to_page(r, box):
    x, y, w, h = box
    return Affine2D().scale(w / r.tile_width, -h / r.tile_height).translate(x, y + h)


def pixels(r):
    """The export as shown on its own black background, transparency applied."""
    img = np.asarray(Image.open(SRC / f"{Path(r.export).name}.png").convert("RGBA")).astype(float)
    return np.rint(img[..., :3] * img[..., 3:] / 255).astype(np.uint8)


def place(ax, r, box, invert):
    img = pixels(r)
    H, W = img.shape[:2]
    corners = tile_to_export(r).transform([(0, 0), (r.tile_width, 0), (r.tile_width, r.tile_height), (0, r.tile_height)])
    field = Outline(np.vstack([corners, corners[:1]]))
    assert corners.min() >= 0 and (corners <= (W, H)).all(), f"{r.export}: field outside the export"
    for what, x0, y0, x1, y1 in (("navigator inset", 0, H - 560, 330, H),
                                 ("scale bar", W - r.scale_bar_px - 60, H - 85, W, H)):
        assert not field.intersects_path(Outline([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]), filled=True), \
            f"{r.export}: field covers the {what}"
    c0, r0 = np.floor(corners.min(0)).astype(int)
    c1, r1 = np.ceil(corners.max(0) - 1e-6).astype(int)
    img = img[r0:r1, c0:c1]
    if invert:
        assert (img.max(2) == img.min(2)).all(), f"{r.export}: not a grey image"
        img = 255 - img
    to_page = tile_to_export(r).inverted() + tile_to_page(r, box)
    shown = ax.imshow(img, extent=(c0, c1, r1, r0), interpolation="none", aspect="auto", zorder=1)
    shown.set_transform(to_page + ax.transData)
    shown.set_clip_path(Rectangle(box[:2], box[2], box[3], transform=ax.transData))


def outline(start, segments):
    points = [(0, 0)] + [p for s in segments for p in zip(s[::2], s[1::2])]
    return Outline(np.array(points) + start, [Outline.MOVETO] + [Outline.CURVE4] * (3 * len(segments)))


def symbol(operators, at):
    points, codes, stack = [], [], []
    for token in operators.split():
        if token not in "mlch":
            stack.append(float(token)); continue
        points += list(zip(stack[::2], stack[1::2])) or [points[-1]]
        codes += {"m": [Outline.MOVETO], "l": [Outline.LINETO], "c": [Outline.CURVE4] * 3, "h": [Outline.CLOSEPOLY]}[token]
        stack = []
    return Outline(np.array(points) + at, codes)


def row_symbol(ax, sex, x, y, colour, size=9.5, line=296 / 2048 * 8):
    """The sex symbol of manuscript_panel_io.R (msp_inline_symbol), its middle at x, y in points."""
    em = size / 2048; radius = 523.5 - line / em / 2
    if sex == "male":
        ring, tip = np.array([634.5, 261.5]), np.array([1157, 1441])
        strokes = [[(tip - ring) / np.hypot(*(tip - ring)) * radius + ring, tip], [(652, 1215), tip, (1292, 954)]]
        middle = np.array([768, 619])
    else:
        ring = np.array([767.5, 983.5])
        strokes = [[(767, ring[1] - radius), (767, -439)], [(277, 29.5), (1255, 29.5)]]
        middle = np.array([767.5, 534])
    at = lambda p: (np.array(p, float) - middle) * em + (x, y)
    style = dict(fill=False, ec=colour, lw=line, capstyle="butt", joinstyle="miter", zorder=6)
    ax.add_patch(PathPatch(Outline.circle(at(ring), radius * em), **style))
    for s in strokes:
        ax.add_patch(PathPatch(Outline(at(s)), **style))


def slide_outline(r, box, start, segments):
    """An outline of the artwork in slide micrometres."""
    px = (tile_to_page(r, box).inverted() + tile_to_export(r)).transform(flatten(outline(start, segments)))
    return px / r.px_per_um + [r.x0_um, r.y0_um]


def flatten(path, n=40):
    p, t = path.vertices, np.linspace(0, 1, n)[:, None]
    return np.vstack([(1 - t) ** 3 * p[i] + 3 * (1 - t) ** 2 * t * p[i + 1] + 3 * (1 - t) * t ** 2 * p[i + 2] + t ** 3 * p[i + 3]
                      for i in range(0, len(p) - 1, 3)])


CROP = {}
# The two genes Figure 2E draws, each on its upright window; the full G2 above is kept for check().
G2_DRAWN = {g: {**G2[g], **{sex: upright(g, sex, i) for sex in ("female", "male")}} for i, g in enumerate(("Cyp2b9", "C8a"))}


def draw(panel, output, log):
    x0, y0, x1, y1 = PAGES[panel]
    fig = plt.figure(figsize=((x1 - x0) / 72, (y1 - y0) / 72))
    ax = fig.add_axes([0, 0, 1, 1])
    def text(x, y, s, size, colour, **style):
        ax.text(x, y, s, fontsize=size, color=colour, **{"ha": "left", "va": "baseline", "zorder": 4, **style})
    def tile(number, gene, sex, spec, colour, bar_pt):
        box, (bx, by), vessels = spec
        r = tile_row(number, gene, sex)
        if number == "2E":
            r = windowed(r, gene, sex)
        place(ax, r, box, invert=number != "2E")
        um = r.scale_bar_px / r.scale_bar_um / r.export_px_per_tile_px * box[2] / r.tile_width      # points per um
        ax.add_patch(Rectangle((bx - BAR_UM * um, by), BAR_UM * um, bar_pt, color=colour, lw=0, zorder=5))
        assert 0 < bx - BAR_UM * um - box[0] and bx < box[0] + box[2], f"{panel}: scale bar leaves its tile"
        log.append({"panel": number, "gene": gene, "sex": sex, "item": f"{BAR_UM} um scale bar", "length_pt": round(BAR_UM * um, 3)})
        for vessel, start, segments, dash in vessels:
            ax.add_patch(PathPatch(outline(start, segments), fill=False, ec=colour, lw=1, ls=(0, (dash, dash)),
                                   capstyle="butt", joinstyle="miter", zorder=3))
            p = slide_outline(r, box, start, segments)
            area = 0.5 * abs(np.dot(p[:-1, 0], p[1:, 1]) - np.dot(p[1:, 0], p[:-1, 1]))
            log.append({"panel": number, "gene": gene, "sex": sex, "item": f"{vessel} outline", "centre_x_um": round(p[:, 0].mean(), 1),
                        "centre_y_um": round(p[:, 1].mean(), 1), "area_um2": round(area)})
    if panel == "Figure2E":
        for sex, colour in (("female", "#e54141"), ("male", "#4173d8")):      # tile_row() checks the sex of every tile below
            boxes = [g[sex][0] for g in G2_DRAWN.values()]
            row_symbol(ax, sex, min(b[0] for b in boxes) - 7, np.mean([b[1] + b[3] / 2 for b in boxes]), colour)
        for gene, g in G2_DRAWN.items():
            text(g["female"][0][0] + g["female"][0][2] / 2, 409.2852, gene, 7, g["title"][2], fontweight="bold", fontstyle="italic", ha="center")
            for sex, label in zip(("female", "male"), g["labels"]):
                tile("2E", gene, sex, g[sex], "white", 1.668)
                v = flatten(outline(*g[sex][2][0][1:3])); mid = (v.min(0) + v.max(0)) / 2
                text(mid[0], mid[1] - .358 * 7, "CV", 7, "white", ha="center")
    else:
        g = G4[panel]
        text(*g["title"], g["gene"], 9, INK, fontweight="bold", fontstyle="italic")
        for sex, frame, at, colour, path in zip(("female", "male"), g["frames"], g["symbols"], g["colours"], (FEMALE, MALE)):
            box, (bx, by), vessels = g[sex]
            tile(g["tiles"], g["gene"], sex, (box, (bx, by - 0.85), vessels), "black", 1.7)
            ax.add_patch(Rectangle(frame, 151.385, 73.424, fill=False, ec="black", lw=0.2, zorder=6))
            ax.add_patch(PathPatch(symbol(path, at), fc=colour, ec=colour, lw=0.5, zorder=3))
        for s, at in g["labels"]:
            text(*at, s, V, "black")
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.axis("off")
    folder = output / re.match(r"Figure(?:S)?\d+", panel).group(0)
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{panel}.pdf", transparent=True)      # never hides the panel letter
    plt.close(fig)


def check(transcripts):
    """Every transcript of the drawn gene has to lie on a dot, and each outline has to surround the vessel it names."""
    import pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
    from scipy.spatial import cKDTree
    markers = ["Glul", "Cyp2e1", "Cyp2f2", "Krt19"]
    wanted = pa.array(sorted(set(TILES.gene)) + markers)
    parts = [b.filter(pc.and_(pc.is_in(b["feature_name"].cast(pa.string()), value_set=wanted), pc.greater_equal(b["qv"], 20)))
             for b in pq.ParquetFile(transcripts).iter_batches(batch_size=4_000_000, columns=["feature_name", "x_location", "y_location", "qv"])]
    t = pa.Table.from_batches(parts).to_pandas()
    t["feature_name"] = [v.decode() if isinstance(v, bytes) else str(v) for v in t.feature_name]
    rows = []
    for r in TILES.itertuples():
        img = pixels(r).astype(int)
        red, green, blue = img[..., 0], img[..., 1], img[..., 2]
        dot = ((red > 180) & (green < 110)) | ((blue > 170) & (red < 110)) | (img.min(2) > 127)
        g = t[t.feature_name == r.gene]
        px = np.c_[(g.x_location - r.x0_um) * r.px_per_um, (g.y_location - r.y0_um) * r.px_per_um]
        inside = tile_to_export(r).inverted().transform(px)
        px = px[(inside > 0).all(1) & (inside < (r.tile_width, r.tile_height)).all(1)].astype(int)
        shifted = np.minimum(px + 30, (img.shape[1] - 1, img.shape[0] - 1))
        rows.append({"panel": r.panel, "export": r.export, "measure": f"{r.gene} transcripts of the field on a dot", "n": len(px),
                     "value": round(dot[px[:, 1], px[:, 0]].mean(), 4), "control": round(dot[shifted[:, 1], shifted[:, 0]].mean(), 4)})
        assert rows[-1]["value"] > 0.99, f"{r.export}: transcripts off the dots"
    rng = np.random.default_rng(42)
    specs = [("2E", "Nipal1", G2["Nipal1"]), ("S13F", "Cyp2c38", G4["FigureS13F"])]   # one tile per field
    for number, gene, g in specs:
        for sex in ("female", "male"):
            r, (box, _, vessels) = tile_row(number, gene, sex), g[sex]
            for vessel, start, segments, _ in vessels:
                p = slide_outline(r, box, start, segments)
                centre, hull, tree = p.mean(0), Outline(p), cKDTree(p)
                random = rng.uniform(-150, 150, (60000, 2)) + centre
                ring = lambda q: (~hull.contains_points(q)) & (tree.query(q)[0] < 25)
                area = ring(random).mean() * 300 ** 2
                for m in markers:
                    q = t.loc[(t.feature_name == m) & t.x_location.between(centre[0] - 150, centre[0] + 150)
                              & t.y_location.between(centre[1] - 150, centre[1] + 150), ["x_location", "y_location"]].to_numpy()
                    n = int(ring(q).sum()) if len(q) else 0
                    rows.append({"panel": number, "export": r.export, "measure": f"{vessel} outline: {m} per 100 um2 within 25 um",
                                 "n": n, "value": round(100 * n / area, 2)})
    result = pd.DataFrame(rows)
    result.to_csv(DATA / "main_figure_check.csv", index=False)
    print(result.to_string())


def main():
    args = sys.argv[1:]
    if len(args) > 1 or (args and not args[0].startswith(("--output=", "--check="))):
        sys.exit("Usage: xenium_main_figure_panels.py [--output=DIR | --check=transcripts.parquet]")
    if args and args[0].startswith("--check="):
        return check(args[0].removeprefix("--check="))
    if "Arial" not in {f.name for f in font_manager.fontManager.ttflist}:
        sys.exit("Arial is not installed")
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "text.color": "black", "image.composite_image": False})
    output = Path(args[0].removeprefix("--output=")) if args else REPO / "results/figure_panels"
    log = []
    for panel in PAGES:
        draw(panel, output, log)
    log = pd.DataFrame(log)
    log["area_um2"] = log["area_um2"].astype("Int64")
    log.to_csv((output if args else DATA) / "main_figure_log.csv", index=False)
    print(log.to_string())


if __name__ == "__main__":
    main()
