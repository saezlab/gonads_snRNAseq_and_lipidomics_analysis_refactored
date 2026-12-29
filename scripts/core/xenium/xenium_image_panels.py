"""Xenium image panels: Figures 5D, S13C, S13D and S17C.

Places Xenium Explorer exports; nothing is drawn by hand. All exports show one run
(BioImage Archive S-BIAD3448, slide 0018188, Region_1).

  python -s scripts/core/xenium/xenium_image_panels.py                 writes the canonical panels
  python -s scripts/core/xenium/xenium_image_panels.py --output=DIR    writes panels and log to DIR

Environment: scripts/core/xenium/environment.yml, with Arial installed. Inputs, evidence and open
points: data/Xenium/image_panels/README.md.

Scale: the scale bar Xenium Explorer burned into each export, measured in pixels
(panel_data/export_registration.csv) and confirmed by registering the export on the bundle.
Sex: the slide position of the export, with Xist-positive hepatocytes counted in that core.
Image changes, each applied to every pixel of both compared tiles:
  S13C  inverted (255 - value), so transcripts are black on white, as in the first submission
  S13D  none
  S17C  none
  5D    none; the two Aox3 density exports, cropped to the fields of panel_data/aox3_fields.csv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.collections import PolyCollection
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.ndimage import binary_fill_holes, gaussian_filter, label

REPO = Path(__file__).resolve().parents[3]
INPUT = REPO / "data/Xenium/image_panels"
SRC, DATA = INPUT / "source_images", INPUT / "panel_data"
if len(sys.argv) > 2 or (len(sys.argv) == 2 and not sys.argv[1].startswith("--output=")):
    sys.exit("Usage: xenium_image_panels.py [--output=DIR]")
OUT = Path(sys.argv[1].removeprefix("--output=")) if len(sys.argv) == 2 else REPO / "results/figure_panels"
LOG_FILE = (OUT if len(sys.argv) == 2 else DATA) / "panel_log.csv"
if "Arial" not in {f.name for f in font_manager.fontManager.ttflist}:
    sys.exit("Arial is not installed")
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": 0.5,
                     "text.color": "black", "image.interpolation": "none", "image.composite_image": False})
MM = 1 / 25.4
REG = pd.read_csv(DATA / "export_registration.csv").set_index("export")
PINK, GOLD = "#e58fae", "#d6a72b"            # pericentral, periportal: the first-submission panel's colours


def export(name):
    """Pixels of an export, its pixels per um and the slide position of its top left corner."""
    r = REG.loc[name]
    img = np.asarray(Image.open(SRC / f"{Path(name).name}.png").convert("RGB"))
    return img, r.scale_bar_px / r.scale_bar_um, r.x0_um, r.y0_um


def crop(name, x, y, w, h):
    """The field x, y, w, h (slide um), clear of the export's navigator inset and scale bar."""
    img, s, x0, y0 = export(name)
    c0, c1, r0, r1 = (int(round(v)) for v in ((x - x0) * s, (x + w - x0) * s, (y - y0) * s, (y + h - y0) * s))
    H, W, _ = img.shape
    assert 0 <= c0 < c1 <= W and 0 <= r0 < r1 <= H, f"{name}: field outside the export"
    assert not (c0 < 330 and r1 > H - 560), f"{name}: field covers the navigator inset"
    assert not (c1 > W - REG.loc[name].scale_bar_px - 60 and r1 > H - 85), f"{name}: field covers the scale bar"
    return img[r0:r1, c0:c1]


def page(w_mm, h_mm):
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    def tile(x, y, w, h, frame=False):       # mm from the top left corner
        ax = fig.add_axes([x / w_mm, 1 - (y + h) / h_mm, w / w_mm, h / h_mm])
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(frame)
        return ax
    def text(x, y, s, **k):
        return fig.text(x / w_mm, 1 - y / h_mm, s, **k)
    return fig, tile, text


def show(ax, img, x, y, w, h):
    ax.imshow(img, extent=(x, x + w, y + h, y), aspect="auto")
    ax.set_xlim(x, x + w); ax.set_ylim(y + h, y)


def scale_bar(ax, field, um, colour, left=False, thick_mm=0.7, mm_per_um=None):
    x, y, w, h = field
    pad, t = 0.035 * w, thick_mm / mm_per_um
    ax.add_patch(Rectangle((x + pad if left else x + w - pad - um, y + h - pad - t), um, t, color=colour, lw=0, zorder=5))


def lumens(names, field, seeds):
    """Vessel lumens: holes in the combined transcripts of both genes, as closed outlines in slide um."""
    from contourpy import contour_generator
    img = [crop(n, *field).max(axis=2) > 127 for n in names]
    h, w = min(i.shape[0] for i in img), min(i.shape[1] for i in img)
    s = w / field[2]
    cover = gaussian_filter((img[0][:h, :w] | img[1][:h, :w]).astype(float), LUMEN_BLUR_UM * s, mode="nearest")
    lab, _ = label(cover < LUMEN_COVER)
    out = {}
    for name, (sx, sy) in seeds.items():
        k = lab[int((sy - field[1]) * s), int((sx - field[0]) * s)]
        assert k, f"no lumen at the {name} seed"
        mask = gaussian_filter(binary_fill_holes(lab == k).astype(float), 3.0 * s)
        lines = contour_generator(z=mask).lines(0.35)
        p = max(lines, key=len) / s + [field[0], field[1]]
        assert np.allclose(p[0], p[-1]), f"{name} outline is cut by the edge of the field"
        out[name] = p
        a, b = p[:, 0], p[:, 1]
        area = 0.5 * abs(np.dot(a[:-1], b[1:]) - np.dot(a[1:], b[:-1]))
        LOG.append({"panel": "S13C", "vessel": name, "centre_x_um": round(a.mean(), 1), "centre_y_um": round(b.mean(), 1),
                    "width_um": round(np.ptp(a), 1), "height_um": round(np.ptp(b), 1), "area_um2": round(area)})
    return out


LUMEN_BLUR_UM, LUMEN_COVER = 3.0, 0.22       # blur and the covered share below which tissue counts as lumen
LOG = []


def save(fig, name):
    folder = OUT / name[:-1]                 # FigureS13C goes to FigureS13/
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{name}.pdf")
    plt.close(fig)


# ---- S13C: Cyp2f2 and Cyp2e1 in one field of a female core ------------------------------------
def s13c():
    field = (9058.0, 1348.0, 340.0, 204.0)
    tiles = {"Cyp2f2": "20260414/female_cyp2f2", "Cyp2e1": "20260414/female_cyp2e1"}
    veins = lumens(list(tiles.values()), field, {"PT": S13C_PT, "CV": S13C_CV})
    w, h, left, gap = 60.0, 36.0, 4.5, 2.0
    fig, tile, text = page(left + w + 0.3, 2 * h + gap + 0.6)
    for i, (gene, name) in enumerate(tiles.items()):
        y = 0.3 + i * (h + gap)
        ax = tile(left, y, w, h, frame=True)
        show(ax, 255 - crop(name, *field), *field)
        for lab, p in veins.items():
            ax.plot(p[:, 0], p[:, 1], color="white", lw=2.8)      # halo, so the dashes read against dense dots
            ax.plot(p[:, 0], p[:, 1], color="black", lw=1.0, ls=(0, (2.6, 1.4)))
            ax.text(*S13C_LABEL[lab], lab, ha="center", va="center", fontsize=7)
        ax.add_patch(Rectangle((field[0], field[1] + field[3] - 16), 62, 16, fc="white", ec="none", zorder=2.3))
        for sp in ax.spines.values():
            sp.set_zorder(6)
        scale_bar(ax, field, 50, "black", left=True, mm_per_um=w / field[2])
        text(1.9, y + h / 2, gene, rotation=90, ha="center", va="center", fontsize=8, fontstyle="italic", fontweight="bold")
    save(fig, "FigureS13C")


S13C_PT, S13C_CV = (9084.0, 1408.0), (9331.0, 1526.0)   # any point inside each lumen
S13C_LABEL = {"PT": (9089.5, 1377.0), "CV": (9326.5, 1521.5)}


# ---- S13D: segmentation in a pericentral and a periportal field of the same female core ---------
def s13d():
    cells = pd.read_csv(DATA / "s13d_cells.csv.gz")
    # The tile was 72 mm wide until 29 December 2026, when Figure S13H joined the figure. Row 3 could not
    # take a fourth panel (577.98 pt of text block against 526.96 pt for four panels and their three gaps),
    # so S13E moved up beside C and D and S13H took its place. That row holds three panels only if
    # C + D + E <= 543.97 pt, and at 72 mm D made it 557.68. At 65 mm the page is 185.95 pt wide and the row
    # is 537.84, inside it by 6.13 pt. The field drawn is unchanged - the same 240 x 150 um of the same two
    # exports - so this is a redraw at a new size, not a rescale: the labels stay at 7 pt and the scale bar
    # follows w. The page also loses 24.8 pt of height, to 847.70 pt (tests/test_supplementary_figure_pages.py).
    w_um, h_um, w, gap = 240.0, 150.0, 65.0, 5.5
    h = w * h_um / w_um
    fig, tile, text = page(w + 0.6, 2 * h + gap + 9.0)
    # The panel letter stands in the top left corner, so the first name starts after it.
    text(5.0, 2.2, "Pericentral hepatocytes", color="#c25a80", fontsize=7, fontweight="bold", va="center")
    text(w + 0.3, 2.2, "Periportal hepatocytes", color="#a67c10", fontsize=7, fontweight="bold", va="center", ha="right")
    for i, (name, title) in enumerate((("20260315/fpc_dapi", "Pericentral region"), ("20260315/fpp_dapi", "Periportal region"))):
        r = REG.loc[name]
        field = (r.x0_um + S13D_OFFSET[name][0], r.y0_um + S13D_OFFSET[name][1], w_um, h_um)
        y = 8.7 + i * (h + gap)
        ax = tile(0.3, y, w, h)
        show(ax, crop(name, *field), *field)
        d = cells[cells.export == name]
        polys = {k: [p[["vertex_x", "vertex_y"]].to_numpy() for _, p in g.groupby("cell_id")] for k, g in d.groupby("cell_type")}
        for kind, colour in (("Central", PINK), ("Portal", GOLD)):
            ax.add_collection(PolyCollection(polys.get(kind, []), facecolor=colour, alpha=0.45, edgecolor="none"))
        ax.add_collection(PolyCollection([p for v in polys.values() for p in v], facecolor="none", edgecolor="white", lw=0.3))
        scale_bar(ax, field, 50, "white", mm_per_um=w / w_um)
        text(0.3 + w / 2, y - 1.6, title, ha="center", va="center", fontsize=7)
        c = d.groupby("cell_id").agg(x=("vertex_x", "mean"), y=("vertex_y", "mean"), k=("cell_type", "first"))
        c = c[c.x.between(field[0], field[0] + w_um) & c.y.between(field[1], field[1] + h_um)]
        LOG.append({"panel": "S13D", "tile": title, "x_um": field[0], "y_um": field[1], "cells": len(c),
                    **c.k.value_counts().to_dict()})
    save(fig, "FigureS13D")


S13D_OFFSET = {"20260315/fpc_dapi": (103.0, 45.0), "20260315/fpp_dapi": (103.0, 45.0)}


# ---- S17C: Cyp2f2 and Aox3 density in a male and a female core -----------------------------------
def s17b():
    fields = {"male": (2344.0, 1236.0, 1131.0, 1580.0), "female": (8312.0, 1236.0, 1131.0, 1580.0)}
    # transcripts per 10 x 10 um bin at the two ends of the colour scale; see data/Xenium/image_panels/README.md
    genes = {"Cyp2f2": (1, 55), "Aox3": (1, 22)}
    w = 30.0
    h = w * 1580 / 1131
    left, top, gap, right = 4.5, 4.0, 1.2, 9.5
    fig, tile, text = page(left + 2 * w + gap + right, top + 2 * h + gap + 0.3)
    for j, sex in enumerate(fields):
        text(left + j * (w + gap) + w / 2, 1.9, sex.capitalize(), ha="center", va="center", fontsize=8, fontweight="bold")
    for i, (gene, (lo, hi)) in enumerate(genes.items()):
        y = top + i * (h + gap)
        text(1.9, y + h / 2, gene, rotation=90, ha="center", va="center", fontsize=8, fontstyle="italic", fontweight="bold")
        palettes = []
        for j, (sex, field) in enumerate(fields.items()):
            name = f"20260520/{sex}_{gene.lower()}_viridisdensity"
            assert REG.loc[name].sex == sex
            img = crop(name, *field)
            ax = tile(left + j * (w + gap), y, w, h)
            show(ax, img, *field)
            scale_bar(ax, field, 200, "white", mm_per_um=w / field[2])
            palettes.append(flat_colours(export(name)[0]))
        steps = max(palettes, key=len)
        assert len(steps) == hi - lo + 1 and set(map(tuple, min(palettes, key=len))) <= set(map(tuple, steps)), \
            f"{gene}: the two sexes were exported on different colour scales"
        ax = tile(left + 2 * w + gap + 1.8, y + h / 2 - 8, 1.8, 16)
        ax.imshow(np.array(steps, dtype=np.uint8)[::-1, None], aspect="auto", extent=(0, 1, 0, 1))
        for v, s, va in ((0, f"≤{lo}", "center"), (1, f"≥{hi}", "center")):
            ax.text(1.35, v, s, ha="left", va=va, fontsize=7)
    save(fig, "FigureS17C")


# ---- Figure 5D: Aox3 in one tight field of a female and a male core ------------------------------
# James, 29 December 2026: "replace the Cyp2c38 Xenium image with a panel on Aox3 sex inversion... Xenium
# images (cropped more than current ones)". The Cyp2c38 dot exports that held Figure 5D until today showed
# 419 x 203 um; these are 340 um square, and the window is not chosen by eye: scripts/core/xenium/
# aox3_panel_sources.py picks, in each core, the window holding the most cells of both zones while keeping
# its core's own direction, and writes it with the counts and means that justify it. The plot beside this
# page (Figure5D_plot.pdf) carries the numbers; the images carry the pattern.
#
# Aox3 is the only gene of the Xenium panel with this behaviour and the only convincing inversion of
# zonation in the transcriptome: of 20,123 genes in Table S10, four are zonated |t| > 4 in both sexes with
# opposite signs, and Aox3's interaction statistic (18.52) is more than twice the next gene's.
#
# THE ZONE CELLS ARE DRAWN OVER THE DENSITY. A 340 um square of a 10 um density map is 34 bins across, and
# on its own it reads as speckle: the reader can see that the male core is brighter but not WHERE the
# signal sits, which is the whole claim. So the pericentral and periportal hepatocytes of each field are
# ringed in the two zone colours this figure set already uses (S13C and S13D: PINK and GOLD), from
# panel_data/aox3_field_cells.csv.gz. Nothing is drawn that the annotation does not call a zoned cell.
AOX3_SCALE = (1, 22)                         # transcripts per 10 x 10 um bin at the ends of the colour scale
AOX3_FEMALE, AOX3_MALE = "#e54141", "#4173d8"
PT = 25.4 / 72


def fig5d():
    fields = pd.read_csv(DATA / "aox3_fields.csv").set_index("sex")
    assert set(fields.index) == {"female", "male"}, "aox3_fields.csv does not hold one field a sex"
    assert fields.loc["female", "portal_minus_central"] < 0 < fields.loc["male", "portal_minus_central"], \
        "the Aox3 fields no longer show the inversion they were chosen for"
    assert (fields["width_um"] == fields["height_um"]).all() and fields["width_um"].nunique() == 1, \
        "the two tiles are not the same square field, so their scales would differ"
    zone_cells = pd.read_csv(DATA / "aox3_field_cells.csv.gz")
    assert set(zone_cells.zone) == {"Central", "Portal"}, "aox3_field_cells.csv.gz holds a cell of no zone"
    lo, hi = AOX3_SCALE
    # 66 pt tiles, not 70: the zone key under the colour bar needs the 8 pt the taller tiles took.
    tile_pt, gap_pt, left_pt, title_pt, bar_pt = 66.0, 3.5, 10.0, 11.0, 4.0
    page_w, page_h = 78.0, 166.1     # the tiles and their 10 pt label margin, and nothing else
    fig, tile, text = page(page_w * PT, page_h * PT)
    text(left_pt * PT, 8.0 * PT, "Aox3", fontsize=8, fontstyle="italic", fontweight="bold", va="baseline")
    palettes = []
    for i, (sex, colour) in enumerate((("female", AOX3_FEMALE), ("male", AOX3_MALE))):
        r = fields.loc[sex]
        field = (r.x_um, r.y_um, r.width_um, r.height_um)
        name = r.export
        assert REG.loc[name].sex == sex, f"{name} is not a {sex} export"
        y = title_pt + i * (tile_pt + gap_pt)
        ax = tile(left_pt * PT, y * PT, tile_pt * PT, tile_pt * PT)
        show(ax, crop(name, *field), *field)
        here = zone_cells[zone_cells.sex == sex]
        for zone, ring in (("Central", PINK), ("Portal", GOLD)):
            z = here[here.zone == zone]
            ax.scatter(z.x_um, z.y_um, s=1.6, facecolors="none", edgecolors=ring, linewidths=.25, zorder=3)
            LOG.append({"panel": "5D", "tile": f"{sex} {zone} cells ringed", "cells": len(z)})
        scale_bar(ax, field, 100, "white", mm_per_um=tile_pt * PT / r.width_um)
        text((left_pt - 4.0) * PT, (y + tile_pt / 2) * PT, sex.capitalize(), rotation=90, ha="center",
             va="center", fontsize=7, fontweight="bold", color=colour)
        palettes.append(flat_colours(export(name)[0]))
        LOG.append({"panel": "5D", "tile": sex, "x_um": r.x_um, "y_um": r.y_um, "field_um": r.width_um,
                    "central_cells": int(r.central_cells), "portal_cells": int(r.portal_cells),
                    "portal_minus_central": round(float(r.portal_minus_central), 3)})
    steps = max(palettes, key=len)
    assert len(steps) == hi - lo + 1 and set(map(tuple, min(palettes, key=len))) <= set(map(tuple, steps)), \
        "Aox3: the two sexes were exported on different colour scales"
    bar_left, bar_width = left_pt + 12.0, tile_pt - 24.0
    y = title_pt + 2 * tile_pt + gap_pt + 5.0
    ax = tile(bar_left * PT, y * PT, bar_width * PT, bar_pt * PT)
    ax.imshow(np.array(steps, dtype=np.uint8)[None, :], aspect="auto", extent=(0, 1, 0, 1))
    text((bar_left - 1.2) * PT, (y + bar_pt / 2) * PT, f"\u2264{lo}", ha="right", va="center", fontsize=6.4)
    text((bar_left + bar_width + 1.2) * PT, (y + bar_pt / 2) * PT, f"\u2265{hi}", ha="left", va="center", fontsize=6.4)
    key_y = y + bar_pt + 7.5
    for x, zone, colour in ((left_pt, "Pericentral", PINK), (left_pt + 34.0, "Periportal", GOLD)):
        text(x * PT, key_y * PT, zone, ha="left", va="baseline", fontsize=6.4, color=colour, fontweight="bold")
    assert key_y + 1.5 < page_h, "the Aox3 colour key runs off the foot of Figure 5D"
    save(fig, "Figure5D")


def flat_colours(img):
    """The distinct bin colours of a density export, darkest first: one per transcript count."""
    a = img[60:1200, 400:2600].astype(int)
    c = a[1:-1, 1:-1]
    flat = np.logical_and.reduce([(c == n).all(2) for n in (a[:-2, 1:-1], a[2:, 1:-1], a[1:-1, :-2], a[1:-1, 2:])])
    v, n = np.unique(c[flat], axis=0, return_counts=True)
    v = v[n > 0.0004 * n.sum()]
    return v[np.argsort(v[:, 1])]


OUT.mkdir(parents=True, exist_ok=True)
for draw in (s13c, s13d, s17b, fig5d):
    draw()
pd.DataFrame(LOG).to_csv(LOG_FILE, index=False)
print(pd.DataFrame(LOG).to_string())
