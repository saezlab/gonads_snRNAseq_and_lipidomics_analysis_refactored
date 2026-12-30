"""Figure 5I: Experiment 4 cores, one per sex (female core 05, male core 02), on one slide and one scale.

A 3 (image) down x 2 (sex) across grid: RNA FISH, SM 40:1;O2 and PI 36:2. The sorted-hepatocyte abundance of the
same two lipids is Figure 5J, drawn beside it by scripts/reports/cohort_panels_sorted.R.

EACH CORE IS CROPPED TO A SQUARE INSCRIBED IN IT, 193 x 193 MALDI pixels (2.895 x 2.895 mm) about the core's
own centroid, asserted at run time to lie wholly inside that core's mask. One common crop is used for every tile
so that the sexes keep one spatial scale. The tile has the crop's own shape, so the pixels stay square.

The top row is the same-section RNA FISH: Cyp2e1 (pericentral) in the dark and Cyp2f2 (periportal)
in the light zone colour of each sex (Figure 5 colours), added on black. The rows below are RMS-normalised lipid
images in an inverted grey scale (black = high). The lipids are SM 40:1;O2 and PI 36:2.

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
the per-channel brightness and the crop are written into source_data/Figure5I_display.csv with the limits so the
record is what is drawn.

The cores were chosen as those closest to their sex's mean per-mouse log2 PC / PP over the four lipids (female 05;
male 02, as close as 04, whose FISH has a fibre across it).

Usage: python figure_4ij_expt4.py INPUT_NPZ OUTPUT_DIR
"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from sex_symbol import draw_sex_symbol, width_pt  # noqa: E402

NPZ, OUT = sys.argv[1:3]
COLOURS = {"Female": ("#bf2e2e", "#ff6969"), "Male": ("#205cbc", "#7ba7ff")}   # pericentral, periportal (Figure 5)
# Each column is keyed by its own two sex-by-zone colours, a sex symbol and a zone each: the four colours of
# ZONATION_GONAD_COLORS_FULL in scripts/config/plotting_themes.R, used by Figures 5A and 5J and by the FISH tiles.
SEX_KEY = {"Female": (("PC", "#bf2e2e"), ("PP", "#ff6969")),
           "Male": (("PC", "#205cbc"), ("PP", "#7ba7ff"))}
MZ = {"CerP 40:1;O2": "700.56", "SM 40:1;O2": "771.64", "PI 36:2": "861.55", "PI 40:6": "909.55"}
# Only the two lipids whose sex-by-zone pattern the sorted hepatocytes reproduce (Figure 5J). James, 29 December 2026:
# "here show only lipids with corroborating spatial sorting data as the highest confidence hits".
PANELS = {"Figure5I": ["SM 40:1;O2", "PI 36:2"]}
# One row per image, one column per sex. The page is in points and is placed at 100%, so printed type is drawn type.
#   down:   TILES_TOP_PT + 3 x TILE_H_PT + 2 x GAP_PT = 270.14, the 738.66 pt the figure's columns end on.
#   across: LEFT_PT + 2 x TILE_W_PT + GAP_PT = PAGE_W.
LEFT_PT = 15.0                       # the row-label column, left of the tiles
CROP_W_PX, CROP_H_PX = 193, 193      # the crop, in MALDI pixels, across and down; both odd
TILE_H_PT = 74.88
TILE_W_PT = TILE_H_PT * CROP_W_PX / CROP_H_PX
GAP_PT = 14.0                        # between tiles, both ways
PAGE_W, PAGE_H = LEFT_PT + 2 * TILE_W_PT + GAP_PT, 273.0
HEAD_BASELINE_PT = 10.5              # the sex-by-zone key, baseline from the page top
TILES_TOP_PT = 17.5                  # top of the first tile row, from the page top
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
    x = LEFT_PT + column * (TILE_W_PT + GAP_PT)
    y = TILES_TOP_PT + row * (TILE_H_PT + GAP_PT)
    return fig.add_axes([x / PAGE_W, 1 - (y + TILE_H_PT) / PAGE_H, TILE_W_PT / PAGE_W, TILE_H_PT / PAGE_H])


def page_text(fig, x, baseline, label, size, **kwargs):
    """Text at an absolute page point, measured from the top left, on the text's baseline."""
    return fig.text(x / PAGE_W, 1 - baseline / PAGE_H, label, fontsize=size, **kwargs)


def check_labels_fit(fig, axes, keys, labels):
    """The grid is absolute page points, so a longer name or larger type fails here instead of overprinting."""
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for column, texts in enumerate(keys):           # each sex's key, inside its own column and not overlapping
        tile = axes[0][column].get_window_extent()
        boxes = [t.get_window_extent(renderer) for t in texts]
        assert all(abs(b.width / fig.dpi * 72 - 9.8) < 0.7 for b in boxes), "PC or PP is not as wide as its place"
        assert tile.x0 + 8 <= boxes[0].x0 and boxes[0].x1 < boxes[1].x0 and boxes[1].x1 <= tile.x1, "a sex-by-zone key does not fit"
    left = axes[0][0].get_window_extent().x0
    for row, text in enumerate(labels):             # each row label, in the left column and on its own row
        tile, box = axes[row][0].get_window_extent(), text.get_window_extent(renderer)
        assert 0 <= box.x0 and box.x1 <= left and tile.y0 <= box.y0 and box.y1 <= tile.y1, \
            f"the row label {text.get_text()!r} does not fit"


def scale_bar(ax, shape, um_per_px, colour):
    """500 um, drawn from the tile's own pixel count, so it rescales with the crop."""
    length = BAR_UM / um_per_px
    x1, y = shape[1] * 0.95, shape[0] * 0.94
    ax.plot([x1 - length, x1], [y, y], color=colour, lw=1.5, solid_capstyle="butt")


os.makedirs(os.path.join(OUT, "panels"), exist_ok=True)
os.makedirs(os.path.join(OUT, "source_data"), exist_ok=True)
log = []
for panel, lipids in PANELS.items():
    rows = ["FISH"] + lipids
    fig = plt.figure(figsize=(PAGE_W / 72, PAGE_H / 72))
    axes = [[tile_axes(fig, j, i) for j in range(len(cores))] for i in range(len(rows))]
    keys = []
    for j, sex in enumerate(sexes):
        centre = LEFT_PT + j * (TILE_W_PT + GAP_PT) + TILE_W_PT / 2
        # Symbol, 1.5 pt, zone name; the two pairs stand 8 pt apart about the middle of the tile.
        name_w = 9.8                                      # "PC" and "PP" at 7 pt, checked below
        pair_w = width_pt(sex.lower()) + 1.5 + name_w
        pair = []
        for left, (label, colour) in zip((centre - 4.0 - pair_w, centre + 4.0), SEX_KEY[sex]):
            draw_sex_symbol(fig, sex.lower(), left + width_pt(sex.lower()) / 2, PAGE_H - HEAD_BASELINE_PT + 0.358 * LABEL_PT,
                            colour)
            pair.append(page_text(fig, left + pair_w - name_w, HEAD_BASELINE_PT, label, LABEL_PT, va="baseline", ha="left",
                                  color=colour))
        keys.append(pair)
    # The m/z values are in the legend and in source_data/Figure5I_display.csv.
    labels = [page_text(fig, LEFT_PT - 5.0, TILES_TOP_PT + i * (TILE_H_PT + GAP_PT) + TILE_H_PT / 2,
                        "RNA FISH" if row == "FISH" else row, LABEL_PT, ha="right", va="center", rotation=90,
                        fontweight="normal" if row == "FISH" else "bold")
              for i, row in enumerate(rows)]
    for i, column in enumerate(rows):
        for j, (core, sex) in enumerate(zip(cores, sexes)):
            ax = axes[i][j]
            if column == "FISH":
                tile = fish_tile(core, sex)
                ax.imshow(tile, interpolation="none")
                scale_bar(ax, tile.shape, pixel_um / up, "white")
            else:
                tile = lipid_tile(core, column)
                ax.imshow(tile, cmap="gray", vmin=0, vmax=1, interpolation="none")
                scale_bar(ax, tile.shape, pixel_um, "white" if sex == "Male" else "black")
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
    check_labels_fit(fig, axes, keys, labels)
    fig.savefig(os.path.join(OUT, "panels", f"{panel}.pdf"), transparent=True)   # never hides the panel letter
    plt.close(fig)
    print("wrote", panel)
with open(os.path.join(OUT, "source_data", "Figure5I_display.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(log[0]), lineterminator="\n")
    w.writeheader(); w.writerows(log)
