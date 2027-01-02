"""Xenium image panels: Figures S13C and S13D, and the functions that draw Figure 4C.

Places Xenium Explorer exports (S13C, S13D) and transcript counts (4C); nothing is drawn by hand. All exports show one run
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
  4C    no export: transcripts per bin (panel_data/marker_density.csv.gz) as greys, white (<= 1) to black (>= 22)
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
sys.path.insert(0, str(REPO / "scripts/core"))
from sex_symbol import draw_sex_symbol  # noqa: E402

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
    # The tile was 72 mm wide until Figure S13H joined the figure. Row 3 could not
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


# ---- Figure 4C: Gls2 and Aox3 in a female and a male core --------------------------------------------
# One field per sex, the same for both genes, on one scale; the images show the middle 994 um of its 1131 um width. Gls2 is a periportal marker without a sex bias. The
# transcripts per bin were counted from the deposit by xenium_marker_density.py.
FIG5E_FIELDS = {"female": (8312.0, 1460.5, 1131.0, 1131.0), "male": (2344.0, 1460.5, 1131.0, 1131.0)}
FIG5E_GENES = ("Gls2", "Aox3")               # upper and lower row
FIG5E_SCALE = (1, 22)                         # transcripts per 10 x 10 um bin at the ends of the grey scale
FIG5E_COLOURS = {"female": "#e54141", "male": "#4173d8"}
BIN_UM = 10
PT = 25.4 / 72


FIG5E_SHOWN_UM = 994.0


def fig5e():
    # The foot of the lower images is the x axis of Figure 4D, and the sex symbols stand under them. Each image shows the middle FIG5E_SHOWN_UM of its field's width.
    page_w, page_h, left_pt, top_pt, tile_pt, gap_pt = 160.0, 158.0, 40.6, 7.68, 61.45, 10.0
    assert all(f[2] == f[3] for f in FIG5E_FIELDS.values()), "a field of Figure 4C is not square"
    assert top_pt + 2 * tile_pt + gap_pt < page_h, "the images of Figure 4C run off the foot of their page"
    fig, tile, text = page(page_w * PT, page_h * PT)
    fields = {s: (x + (w - FIG5E_SHOWN_UM) / 2, y, FIG5E_SHOWN_UM, h) for s, (x, y, w, h) in FIG5E_FIELDS.items()}
    wide_pt = tile_pt * FIG5E_SHOWN_UM / FIG5E_FIELDS["female"][3]
    density = pd.read_csv(DATA / "marker_density.csv.gz")
    lo, hi = FIG5E_SCALE
    for row, gene in enumerate(FIG5E_GENES):
        y = top_pt + row * (tile_pt + gap_pt)
        for i, (sex, field) in enumerate(fields.items()):
            x = left_pt + i * (wide_pt + gap_pt)
            if row == 1:
                draw_sex_symbol(fig, sex, x + wide_pt / 2, page_h - (y + tile_pt + 9.0), FIG5E_COLOURS[sex])
            ax = tile(x * PT, y * PT, wide_pt * PT, tile_pt * PT, frame=True)
            for sp in ax.spines.values():
                sp.set_linewidth(0.35); sp.set_zorder(10)
            img, box = binned(density[(density.gene == gene) & (density.sex == sex)], FIG5E_FIELDS[sex], lo, hi)
            show(ax, img, *box)
            ax.set_xlim(field[0], field[0] + field[2]); ax.set_ylim(field[1] + field[3], field[1])
            scale_bar(ax, field, 200, "black", mm_per_um=tile_pt * PT / field[3])
            LOG.append({"panel": "4E", "tile": f"{gene} {sex}", "x_um": field[0], "y_um": field[1],
                        "width_um": field[2], "height_um": field[3]})
        bar_x, bar_h = left_pt - 11.5, 36.0               # the grey scale stands left of its row of images
        bar_y = y + tile_pt - bar_h
        text((bar_x + 4.5) * PT, (bar_y - 7.0) * PT, gene, ha="right", fontsize=8, fontstyle="italic", fontweight="bold", va="baseline")
        ax = tile(bar_x * PT, bar_y * PT, 4.5 * PT, bar_h * PT, frame=True)      # the white end needs an outline
        for sp in ax.spines.values():
            sp.set_linewidth(0.2)
        greys = np.round(255 * np.linspace(0, 1, hi - lo + 1)).astype(np.uint8)
        ax.imshow(np.repeat(greys[:, None, None], 3, axis=2), aspect="auto", extent=(0, 1, 0, 1))
        for v, s in ((0, f"\u2264{lo}"), (1, f"\u2265{hi}")):
            ax.text(-0.4, v, s, ha="right", va="center", fontsize=7)
    save(fig, "Figure4E")


def binned(d, field, lo, hi):
    """Transcripts per bin as even greys, white (<= lo) to black (>= hi), and the slide box of the whole bins."""
    x0, y0 = (int(np.floor(v / BIN_UM)) for v in field[:2])
    x1, y1 = (int(np.ceil((v + w) / BIN_UM)) for v, w in zip(field[:2], field[2:]))
    counts = np.zeros((y1 - y0, x1 - x0))
    counts[d.y_um // BIN_UM - y0, d.x_um // BIN_UM - x0] = d.transcripts
    grey = np.round(255 * (1 - (np.clip(counts, lo, hi) - lo) / (hi - lo))).astype(np.uint8)
    return np.repeat(grey[..., None], 3, axis=2), (x0 * BIN_UM, y0 * BIN_UM, (x1 - x0) * BIN_UM, (y1 - y0) * BIN_UM)


OUT.mkdir(parents=True, exist_ok=True)
# fig5e() is not run: the Gls2 and Aox3 images are Figure 4C, drawn by scripts/reports/figure_4_image_panels.py with the functions above.
for draw in (s13c, s13d):
    draw()
pd.DataFrame(LOG).to_csv(LOG_FILE, index=False)
print(pd.DataFrame(LOG).to_string())
