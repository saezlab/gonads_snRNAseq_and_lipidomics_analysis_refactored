"""Figure 5I-J: Experiment 4 cores, one per sex (female core 05, male core 02), on one slide and one scale.

A 3 (assay) across x 2 (sex) down grid, the two panels stacked, each with a sorted-hepatocyte plot to its right.
Assay runs across (RNA FISH, then the panel's two ions) and sex runs down; no text is rotated.

EACH CORE IS CROPPED TO A RECTANGLE INSCRIBED IN IT, 267 x 221 MALDI pixels (4.005 x 3.315 mm) about the core's
own centroid, asserted at run time to lie wholly inside that core's mask. One common crop is used for every tile
so that the sexes keep one spatial scale. The tile has the crop's own shape, so the pixels stay square.

29 DECEMBER 2026 (James: "drop the capitalised text from below each panel and use the freed up white space to make
the panels a bit bigger", and close the white space before the sorted plots with more room between the columns).
The tile went from 54.59 x 54.59 pt of a 243 x 243 pixel crop to 71.72 x 59.36 pt of a 267 x 221 pixel crop: wider
because it shows more tissue across, never stretched, and printed at 55.8 um per point against 66.8 before.

Row 1 of each tile column is the same-section RNA FISH: Cyp2e1 (pericentral) in the dark and Cyp2f2 (periportal)
in the light zone colour of each sex (Figure 5 colours), added on black. Columns 2-3 are RMS-normalised lipid
images in an inverted grey scale (black = high). 5I: CerP 40:1;O2 and SM 40:1;O2; 5J: PI 36:2 and PI 40:6.

All six cores are on one slide and were imaged in one MALDI run and one FISH scan, so every scale is shared between
the sexes: each lipid runs from 0 to the 99.5th percentile of its RMS intensity over both cores, and each FISH
channel from the 90th percentile of its stored values in the opposite zone (black point) to the 90th percentile in
its own zone, over the tissue pixels of both cores, with gamma 0.45. Cyp2e1 is drawn at 65% of full brightness so
that pericentral reads darker than periportal. The percentiles are taken over the WHOLE core, as they always were,
and not over the crop, so the crop changes what is shown and not how it is scaled. The FISH sets display only; the
zones of record are the pixel calls used by Workflow 24.

GAMMA WAS 0.7 UNTIL 25 DECEMBER 2026, when it was lowered to 0.45 to make the red FISH easier to see. Gamma is ONE
constant applied to BOTH sexes' channels in fish_tile() below, and the end points are still taken over the tissue
pixels of both cores together, so the female and the male tile are brightened by exactly the same transform. That
symmetry is the panel's point: brightening one sex alone would manufacture a sex difference out of the display.
Nothing quantitative is read off these images, so this is a display change and not a data change, and the gamma,
the per-channel brightness and the crop are written into source_data/Figure4IJ_display.csv with the limits so the
record is what is drawn.

The cores were chosen as those closest to their sex's mean per-mouse log2 PC / PP over the four lipids (female 05;
male 02, as close as 04, whose FISH has a fibre across it).

THE FRAME ROUND EACH PANEL WAS REMOVED ON 28 DECEMBER 2026. James asked for a box round the merged Xenium
panel and an outer box round Figure 5D to 5I, in the theme of the two boxes that stood here, and for these
two to go: a panel inside an outer box does not also need its own. The remaining boxes are drawn by
connectors_4() in scripts/reports/figure_connectors.R, which owns the whole-artboard page that the boxes
span. The page this script writes is the same wherever the panel is placed.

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
# The two gene names that labelled the FISH tiles and the sex symbols that labelled the rows BOTH went on
# 28 December 2026, at James's request, and ONE label replaces them: each row is keyed by its own two
# sex-by-zone colours, written as coloured words. They are the four colours of ZONATION_GONAD_COLORS_FULL in
# scripts/config/plotting_themes.R, which Figure 5A already uses and which the zonation plot beside this panel
# now uses too, so the whole of Figure 5 reads off one key. They are also exactly the colours the FISH tiles
# are drawn in, so the key says what the tile shows without a word of it sitting on the tissue.
ROW_KEY = {"Female": (("F PC", "#bf2e2e"), ("F PP", "#ff6969")),
           "Male": (("M PC", "#205cbc"), ("M PP", "#7ba7ff"))}
MZ = {"CerP 40:1;O2": "700.56", "SM 40:1;O2": "771.64", "PI 36:2": "861.55", "PI 40:6": "909.55"}
PANELS = {"Figure5I": ["CerP 40:1;O2", "SM 40:1;O2"], "Figure5J": ["PI 36:2", "PI 40:6"]}
# The page is in points and is placed at 100%, so printed type is drawn type. Every number below is an absolute
# page point measured from the top left.
#   down:   the tiles end at 131.228 pt, where the caption's ink ended, so the lower panel still ends on the
#           738.66 pt the figure's columns share: 9.5 + 2 x TILE_H_PT + GAP_ROW_PT = 131.228.
#   across: TILE_W_PT = TILE_H_PT x 267 / 221 = 71.721; 22 + 3 x TILE_W_PT + 2 x GAP_COLUMN_PT = 253.
PAGE_W, PAGE_H = 253.0, 134.0        # points
LEFT_PT = 22.0                       # the zone-key column, left of the tiles
CROP_W_PX, CROP_H_PX = 267, 221      # the crop, in MALDI pixels, across and down; both odd
TILE_H_PT = 59.364
TILE_W_PT = TILE_H_PT * CROP_W_PX / CROP_H_PX
GAP_ROW_PT = 3.0                     # between the two sexes
GAP_COLUMN_PT = (PAGE_W - LEFT_PT - 3 * TILE_W_PT) / 2   # between the three columns, 7.92
HEAD_BASELINE_PT = 7.0               # the ion heading, baseline from the page top
TILES_TOP_PT = 9.5                   # top of the first tile row, from the page top
ROW_LEADING_PT = 7.7                 # between the two lines of a row's zone key
# 7 pt is the paper's floor for in-panel type (MSP_TEXT_PT in scripts/reports/manuscript_panel_io.R) and 9 pt the
# ceiling. The headings and the zone keys are at the floor. Nothing here may go below
# 7 pt: a label that does not fit is wrapped or shortened instead.
LABEL_PT = 7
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


def crop_window(core):
    """The crop rectangle of one core, in MALDI pixels, about that core's own centroid."""
    mask = d[f"core_{core}"]
    rows, columns = np.nonzero(mask)
    r0 = int(round(rows.mean())) - CROP_H_PX // 2
    c0 = int(round(columns.mean())) - CROP_W_PX // 2
    r1, c1 = r0 + CROP_H_PX, c0 + CROP_W_PX
    assert 0 <= r0 and 0 <= c0 and r1 <= mask.shape[0] and c1 <= mask.shape[1], \
        f"the crop of core {core} runs off its 400 x 400 square"
    assert mask[r0:r1, c0:c1].all(), f"the crop of core {core} is not wholly inside the core"
    return r0, c0


def crop(image, core, scale):
    """Cut the crop window out of an image whose pixels are `scale` times the MALDI grid."""
    r0, c0 = crop_window(core)
    return image[r0 * scale:(r0 + CROP_H_PX) * scale, c0 * scale:(c0 + CROP_W_PX) * scale]


def fish_tile(core, sex):
    mask = np.kron(d[f"core_{core}"], np.ones((up, up), bool))
    image = np.zeros(mask.shape + (3,))
    for key, brightness, colour in (("Cyp2e1", CYP2E1_BRIGHTNESS, COLOURS[sex][0]), ("Cyp2f2", 1.0, COLOURS[sex][1])):
        lo, hi = fish_limits[key]
        level = np.clip((d[f"fish_{key}_{core}"].astype(float) - lo) / (hi - lo), 0, 1) ** GAMMA
        image += brightness * level[..., None] * rgb(colour)
    image[~mask] = 0
    return crop(np.clip(image, 0, 1), core, up)


def lipid_tile(core, name):
    values = d[f"ions_{core}"][names.index(name)]
    grey = 1 - np.clip(values / lipid_limits[name], 0, 1)
    grey[~d[f"core_{core}"]] = 1
    return crop(grey, core, 1)


def tile_axes(fig, column, row):
    """One tile, placed in absolute page points from the top left of the page."""
    x = LEFT_PT + column * (TILE_W_PT + GAP_COLUMN_PT)
    y = TILES_TOP_PT + row * (TILE_H_PT + GAP_ROW_PT)
    return fig.add_axes([x / PAGE_W, 1 - (y + TILE_H_PT) / PAGE_H, TILE_W_PT / PAGE_W, TILE_H_PT / PAGE_H])


def page_text(fig, x, baseline, label, size, **kwargs):
    """Text at an absolute page point, measured from the top left, on the text's baseline."""
    return fig.text(x / PAGE_W, 1 - baseline / PAGE_H, label, fontsize=size, **kwargs)


def check_labels_fit(fig, axes, headings, keys):
    """The grid above is absolute page points, so the type has to fit inside it.

    A longer lipid name, a longer zone key or a larger LABEL_PT fails here instead of printing over a tile, off
    the edge of the page or into its neighbour. Measured on the renderer, so it is the real set text.
    """
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for column, text in enumerate(headings):        # each heading, inside its own tile column
        tile = axes[0][column].get_window_extent()
        box = text.get_window_extent(renderer)
        assert tile.x0 - 1e-6 <= box.x0 and box.x1 <= tile.x1 + 1e-6, \
            f"the heading {text.get_text()!r} runs outside its column at {LABEL_PT} pt"
    left = axes[0][0].get_window_extent().x0       # the zone keys, inside the left column and on their row
    for row, texts in enumerate(keys):
        tile = axes[row][0].get_window_extent()
        for text in texts:
            box = text.get_window_extent(renderer)
            assert box.x0 >= 0 and box.x1 <= left + 1e-6, \
                f"the zone key {text.get_text()!r} runs off the page or into the tiles at {LABEL_PT} pt"
            assert tile.y0 - 1e-6 <= box.y0 and box.y1 <= tile.y1 + 1e-6, \
                f"the zone key {text.get_text()!r} runs past its row at {LABEL_PT} pt"


def scale_bar(ax, shape, um_per_px, colour):
    """500 um, drawn from the tile's own pixel count, so it rescales with the crop."""
    length = BAR_UM / um_per_px
    x1, y = shape[1] * 0.95, shape[0] * 0.94
    ax.plot([x1 - length, x1], [y, y], color=colour, lw=1.5, solid_capstyle="butt")


os.makedirs(os.path.join(OUT, "panels"), exist_ok=True)
os.makedirs(os.path.join(OUT, "source_data"), exist_ok=True)
log = []
for panel, lipids in PANELS.items():
    columns = ["FISH"] + lipids
    fig = plt.figure(figsize=(PAGE_W / 72, PAGE_H / 72))
    axes = [[tile_axes(fig, j, i) for j in range(len(columns))] for i in range(len(cores))]
    headings = []
    for j, column in enumerate(columns):
        centre = LEFT_PT + j * (TILE_W_PT + GAP_COLUMN_PT) + TILE_W_PT / 2
        # The m/z lines went on 28 December 2026 at James's request; the masses are in the legend and in
        # source_data/Figure4IJ_display.csv, and dropping them is what buys the heading row back to one line.
        label = "RNA FISH" if column == "FISH" else column
        headings.append(page_text(fig, centre, HEAD_BASELINE_PT, label, LABEL_PT, ha="center", va="baseline"))
    keys = []
    for i, (core, sex) in enumerate(zip(cores, sexes)):
        # The row label is the row's own two sex-by-zone colours, written as coloured words: it replaces both
        # the sex symbol that labelled the row and the two gene names that sat on the FISH tile.
        middle = TILES_TOP_PT + i * (TILE_H_PT + GAP_ROW_PT) + TILE_H_PT / 2
        keys.append([page_text(fig, LEFT_PT - 2.0, middle + (k - 0.5) * ROW_LEADING_PT + 0.358 * LABEL_PT,
                               label, LABEL_PT, ha="right", va="baseline", color=colour)
                     for k, (label, colour) in enumerate(ROW_KEY[sex])])
        for j, column in enumerate(columns):
            ax = axes[i][j]
            if column == "FISH":
                tile = fish_tile(core, sex)
                ax.imshow(tile, interpolation="none")
                scale_bar(ax, tile.shape, pixel_um / up, "white")
            else:
                tile = lipid_tile(core, column)
                ax.imshow(tile, cmap="gray", vmin=0, vmax=1, interpolation="none")
                scale_bar(ax, tile.shape, pixel_um, "black")
            ax.set_xticks([]); ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            limits = fish_limits if column == "FISH" else None
            # The record has to be what is drawn, so the gamma, the per-channel brightness and the crop go in
            # beside the limits: the limits alone would not say how the values between them were mapped.
            origin = crop_window(core)
            log.append(dict(panel=panel, core=core, sex=sex, row=column,
                            display_low="; ".join(f"{k} {v[0]:.6g}" for k, v in limits.items()) if limits else "0",
                            display_high="; ".join(f"{k} {v[1]:.6g}" for k, v in limits.items()) if limits else f"{lipid_limits[column]:.6g}",
                            display_gamma=f"{GAMMA:g}" if limits else "1",
                            channel_brightness=f"Cyp2e1 {CYP2E1_BRIGHTNESS:g}; Cyp2f2 1" if limits else "1",
                            mz=MZ.get(column, ""),
                            square_origin_row=int(d[f"origin_{core}"][0]), square_origin_column=int(d[f"origin_{core}"][1]),
                            square_maldi_pixels=int(d["square"]),
                            crop_origin_row=origin[0], crop_origin_column=origin[1],
                            crop_maldi_rows=CROP_H_PX, crop_maldi_columns=CROP_W_PX,
                            image_rows=tile.shape[0], image_columns=tile.shape[1],
                            um_per_image_pixel=pixel_um / up if column == "FISH" else pixel_um,
                            tile_width_pt=round(TILE_W_PT, 3), tile_height_pt=TILE_H_PT,
                            um_per_pt=CROP_H_PX * pixel_um / TILE_H_PT))
    check_labels_fit(fig, axes, headings, keys)
    fig.savefig(os.path.join(OUT, "panels", f"{panel}.pdf"), transparent=True)   # never hides the panel letter
    plt.close(fig)
    print("wrote", panel)
with open(os.path.join(OUT, "source_data", "Figure4IJ_display.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(log[0]), lineterminator="\n")
    w.writeheader(); w.writerows(log)
