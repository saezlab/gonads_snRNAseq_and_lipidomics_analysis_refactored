"""Figure 5H-I: Experiment 4 cores, one per sex (female core 05, male core 02), on one slide and one scale.

Row 1 of each panel is the same-section RNA FISH: Cyp2e1 (pericentral) in the dark and Cyp2f2 (periportal) in the light
zone colour of each sex (Figure 5 colours), added on black. Rows 2-3 are RMS-normalised lipid images in an inverted grey
scale (black = high). 5H: CerP 40:1;O2 and SM 40:1;O2; 5I: PI 36:2 and PI 40:6.

All six cores are on one slide and were imaged in one MALDI run and one FISH scan, so every scale is shared between the
sexes: each lipid runs from 0 to the 99.5th percentile of its RMS intensity over both cores, and each FISH channel from
the 90th percentile of its stored values in the opposite zone (black point) to the 90th percentile in its own zone, over
the tissue pixels of both cores, with gamma 0.45. Cyp2e1 is drawn at 65% of full brightness so that pericentral reads
darker than periportal. The FISH sets display only; the zones of record are the pixel calls used by Workflow 24.

GAMMA WAS 0.7 UNTIL 25 DECEMBER 2026, when it was lowered to 0.45 to make the red FISH easier to see. The change is the whole of what moved: the black and white points, the percentile that sets them
and Cyp2e1's 65% are all as they were, so the pericentral-darker-than-periportal contrast is untouched. Gamma is ONE
constant applied to BOTH sexes' channels in fish_tile() below, and the end points are still taken over the tissue
pixels of both cores together, so the female and the male tile are brightened by exactly the same transform. That
symmetry is the panel's point: brightening one sex alone would manufacture a sex difference out of the display.
Nothing quantitative is read off these images, so this is a display change and not a data change, and the gamma and
the per-channel brightness are written into source_data/Figure4IJ_display.csv with the limits so the record is what
is drawn.

The cores were chosen as those closest to their sex's mean per-mouse log2 PC / PP over the four lipids (female 05; male
02, as close as 04, whose FISH has a fibre across it). Each tile is the same 400 x 400 MALDI-pixel square (6.0 mm)
centred on the core; scale bars are 500 um. A caption under the tiles says what each panel shows.

THE FRAME ROUND EACH PANEL WAS REMOVED ON 28 DECEMBER 2026. James asked for a box round the merged Xenium
panel and an outer box round Figure 5D to 5I, in the theme of the two boxes that stood here, and for these
two to go: a panel inside an outer box does not also need its own. The remaining boxes are drawn by
connectors_4() in scripts/reports/figure_connectors.R, which owns the whole-artboard page that the boxes
span. With the frame went this page's only dependence on main_figure_layout.csv - the frame had to be
snapped to the 300 dpi pixel grid of the assembled page, which needed the panel's place on it - so the page
this script writes is now the same wherever the panel is placed.

Usage: python figure_4ij_expt4.py INPUT_NPZ OUTPUT_DIR
"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as patheffects

NPZ, OUT = sys.argv[1:3]
COLOURS = {"Female": ("#bf2e2e", "#ff6969"), "Male": ("#205cbc", "#7ba7ff")}   # pericentral, periportal (Figure 5)
SYMBOL = {"Female": "\u2640", "Male": "\u2642"}
SYMBOL_STROKE_PT = 0.26
MZ = {"CerP 40:1;O2": "700.56", "SM 40:1;O2": "771.64", "PI 36:2": "861.55", "PI 40:6": "909.55"}
PANELS = {"Figure5H": ["CerP 40:1;O2", "SM 40:1;O2"], "Figure5I": ["PI 36:2", "PI 40:6"]}
# As in the legend. SEX-INVERTED, not SEX-DEPENDENT: James, 28 December 2026. PI 40:6 is pericentral in females and
# periportal in males, so the zonation does not merely differ by sex, it runs the other way.
CAPTION = {"Figure5H": "SEX AND ZONATION BIAS", "Figure5I": "SEX-INVERTED ZONATION BIAS"}
PAGE_W, PAGE_H = 183, 286      # points
# Printed type is drawn type: the page is in points and FCGL_Fig4.ai links it at 100%. The gene labels on the FISH
# tiles were 5 pt and the row labels 6 pt, both under the paper's 7-9 pt floor (MSP_TEXT_PT in
# scripts/reports/manuscript_panel_io.R); they are now 7 pt, the floor. The caption and the sex symbols stay at
# 9 pt, the ceiling. Nothing moves: the tiles keep their place from the hard-coded margins below.
LABEL_PT, CAPTION_PT = 7, 9
LIPID_QUANTILE, FISH_QUANTILE, GAMMA, CYP2E1_BRIGHTNESS, BAR_UM = 99.5, 90, 0.45, 0.65, 500
plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": LABEL_PT, "pdf.fonttype": 42})

d = np.load(NPZ)
cores, sexes, names = list(d["cores"]), list(d["sexes"]), list(d["ion_names"])
pixel_um, up = float(d["pixel_um"]), int(d["upsample"])
rgb = lambda h: np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)])

fish_limits = {}
for key, own, other in (("Cyp2e1", "pericentral", "periportal"), ("Cyp2f2", "periportal", "pericentral")):
    fish_limits[key] = (float(np.percentile(d[f"stored_{key}_{other}"], FISH_QUANTILE)),
                        float(np.percentile(d[f"stored_{key}_{own}"], FISH_QUANTILE)))
lipid_limits = {}
for k, name in enumerate(names):
    values = np.concatenate([d[f"ions_{c}"][k][d[f"core_{c}"]] for c in cores])
    lipid_limits[name] = float(np.percentile(values, LIPID_QUANTILE))


def fish_tile(core, sex):
    mask = np.kron(d[f"core_{core}"], np.ones((up, up), bool))
    image = np.zeros(mask.shape + (3,))
    for key, brightness, colour in (("Cyp2e1", CYP2E1_BRIGHTNESS, COLOURS[sex][0]), ("Cyp2f2", 1.0, COLOURS[sex][1])):
        lo, hi = fish_limits[key]
        level = np.clip((d[f"fish_{key}_{core}"].astype(float) - lo) / (hi - lo), 0, 1) ** GAMMA
        image += brightness * level[..., None] * rgb(colour)
    image[~mask] = 0
    return np.clip(image, 0, 1)


def lipid_tile(core, name):
    values = d[f"ions_{core}"][names.index(name)]
    grey = 1 - np.clip(values / lipid_limits[name], 0, 1)
    grey[~d[f"core_{core}"]] = 1
    return grey


def check_labels_fit(fig, axes):
    """The margins and the tile grid above are the artwork's, so the type has to fit inside them.

    A longer lipid name, another m/z or a larger LABEL_PT fails here instead of printing over a tile, off the
    left edge of the page or through the frame. Measured on the renderer, so it is the real set text.
    """
    fig.draw_without_rendering()                    # places the rotated row labels, as saving would
    renderer = fig.canvas.get_renderer()
    for ax in axes.flat:
        tile = ax.get_window_extent()
        for text in ax.texts:                       # the two gene labels on a FISH tile
            box = text.get_window_extent(renderer)
            assert tile.contains(box.x0, box.y0) and tile.contains(box.x1, box.y1), \
                f"{text.get_text()!r} runs over its tile at {LABEL_PT} pt"
        if ax.get_ylabel():                         # the rotated row label, in the left margin
            box = ax.yaxis.label.get_window_extent(renderer)
            assert box.x0 >= 0 and box.y0 >= tile.y0 and box.y1 <= tile.y1, \
                f"{ax.get_ylabel()!r} runs off the page or past its row at {LABEL_PT} pt"
    # The frame the caption used to be checked against went on 28 December 2026, so the page itself is the
    # bound now: the caption must stay inside it and clear of the bottom row of tiles.
    caption, tiles = fig.texts[0].get_window_extent(renderer), axes[-1, 0].get_window_extent()
    assert 0 <= caption.x0 and caption.x1 <= fig.bbox.x1 and caption.y0 >= 0 and caption.y1 <= tiles.y0, \
        f"the caption runs off the page or into the tiles at {CAPTION_PT} pt"


def scale_bar(ax, side_px, um_per_px, colour):
    length = BAR_UM / um_per_px
    x1, y = side_px * 0.95, side_px * 0.94
    ax.plot([x1 - length, x1], [y, y], color=colour, lw=1.5, solid_capstyle="butt")


os.makedirs(os.path.join(OUT, "panels"), exist_ok=True)
os.makedirs(os.path.join(OUT, "source_data"), exist_ok=True)
log = []
for panel, lipids in PANELS.items():
    rows = ["FISH"] + lipids
    fig, axes = plt.subplots(len(rows), 2, figsize=(PAGE_W / 72, PAGE_H / 72))
    for j, (core, sex) in enumerate(zip(cores, sexes)):
        for i, row in enumerate(rows):
            ax = axes[i, j]
            if row == "FISH":
                tile = fish_tile(core, sex)
                ax.imshow(tile, interpolation="none")
                scale_bar(ax, tile.shape[0], pixel_um / up, "white")
                ax.text(0.02, 0.98, "Cyp2e1", color=COLOURS[sex][0], transform=ax.transAxes, va="top", ha="left", fontsize=LABEL_PT, fontstyle="italic")
                ax.text(0.98, 0.98, "Cyp2f2", color=COLOURS[sex][1], transform=ax.transAxes, va="top", ha="right", fontsize=LABEL_PT, fontstyle="italic")
            else:
                tile = lipid_tile(core, row)
                ax.imshow(tile, cmap="gray", vmin=0, vmax=1, interpolation="none")
                scale_bar(ax, tile.shape[0], pixel_um, "black")
            ax.set_xticks([]); ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            if i == 0:
                # sex symbols, as in the rest of Figure 4; a same-colour outline of SYMBOL_STROKE_PT doubles Arial's
                # 9 pt stroke (about 0.26 pt, measured), so the symbols read at twice their normal line weight
                ax.set_title(SYMBOL[sex], fontsize=CAPTION_PT, color=COLOURS[sex][0],
                             path_effects=[patheffects.withStroke(linewidth=SYMBOL_STROKE_PT, foreground=COLOURS[sex][0])])
            if j == 0:
                ax.set_ylabel("RNA FISH" if row == "FISH" else f"{row}\nm/z {MZ[row]}", fontsize=LABEL_PT)
            limits = fish_limits if row == "FISH" else None
            # The record has to be what is drawn, so the gamma and the per-channel brightness go in beside the
            # limits: the limits alone would not say how the values between them were mapped, and the gamma is the
            # one display constant that has moved (0.7 to 0.45 on 25 December 2026). Both are the same for every
            # row of the table, female and male alike, which is the shared scale the panel claims.
            log.append(dict(panel=panel, core=core, sex=sex, row=row,
                            display_low="; ".join(f"{k} {v[0]:.6g}" for k, v in limits.items()) if limits else "0",
                            display_high="; ".join(f"{k} {v[1]:.6g}" for k, v in limits.items()) if limits else f"{lipid_limits[row]:.6g}",
                            display_gamma=f"{GAMMA:g}" if limits else "1",
                            channel_brightness=f"Cyp2e1 {CYP2E1_BRIGHTNESS:g}; Cyp2f2 1" if limits else "1",
                            square_origin_row=int(d[f"origin_{core}"][0]), square_origin_column=int(d[f"origin_{core}"][1]),
                            square_maldi_pixels=int(d["square"]), image_pixels=tile.shape[0],
                            um_per_image_pixel=pixel_um / up if row == "FISH" else pixel_um))
    # The tiles keep the size and the place they had on the former page of 187.2 x 259.2 pt.
    plt.subplots_adjust(wspace=0.04, hspace=0.04, left=27.44 / PAGE_W, right=173.46 / PAGE_W, top=1 - 17.96 / PAGE_H,
                        bottom=1 - 261.61 / PAGE_H)
    fig.text(91.37 / PAGE_W, 1 - 276.6 / PAGE_H, CAPTION[panel], fontsize=CAPTION_PT, ha="center", va="baseline")
    check_labels_fit(fig, axes)
    fig.savefig(os.path.join(OUT, "panels", f"{panel}.pdf"), transparent=True)   # never hides the panel letter
    plt.close(fig)
    print("wrote", panel)
with open(os.path.join(OUT, "source_data", "Figure4IJ_display.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(log[0]), lineterminator="\n")
    w.writeheader(); w.writerows(log)
