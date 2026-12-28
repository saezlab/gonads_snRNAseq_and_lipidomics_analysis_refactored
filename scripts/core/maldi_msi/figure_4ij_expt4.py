"""Figure 5H-I: Experiment 4 cores, one per sex (female core 05, male core 02), on one slide and one scale.

LANDSCAPE SINCE 28 DECEMBER 2026 ("Option C", approved by James). The panel was a 2 (sex) x 3 (assay) portrait
grid of 71.58 pt tiles on a 183 x 286 pt page, placed beside its sibling. It is now a 3 (assay) across x 2 (sex)
down grid of 50 pt tiles on a 167 x 130 pt page, and the two panels are STACKED, each with a zonation plot to its
right. Three things changed and nothing else did:

  1. EACH CORE IS CROPPED TO A SQUARE INSCRIBED IN IT. The cores are round inside a 400 x 400 MALDI-pixel square,
     so the four corners of every tile were empty. The largest square inside a circle has side D / sqrt(2) =
     0.7071 D; the cores are not perfect circles, so CROP_HALF_PX below is the largest half-side for which the
     square about EACH core's own centroid lies wholly inside that core's mask, asserted at run time. One common
     side in pixels is used for every tile so that the sexes keep one spatial scale, as they keep one intensity
     scale. The crop is about the core's centroid, not the image centre, so an off-centre core loses no tissue.
     Scale bars are drawn from the tile's own pixel count and so rescale with the crop automatically.
  2. THE GRID TURNED, THE TYPE DID NOT. Assay runs across (RNA FISH, then the panel's two ions) and sex runs down.
     The ion names that were rotated row labels are upright column headings; the sex symbols that were column
     headings are upright row labels. No text is rotated anywhere on the page.
  3. THE PAGE IS SMALLER AND THE TISSUE IS BIGGER. A tile is 50 pt for a 243-pixel crop (3.645 mm), so it prints
     at 71.84 um per point against the 83.82 um per point of the 71.58 pt tile that held the whole 6.0 mm square:
     the tissue reaches the reader 1.17x larger even though the tile is smaller.

Row 1 of each tile column is the same-section RNA FISH: Cyp2e1 (pericentral) in the dark and Cyp2f2 (periportal)
in the light zone colour of each sex (Figure 5 colours), added on black. Columns 2-3 are RMS-normalised lipid
images in an inverted grey scale (black = high). 5H: CerP 40:1;O2 and SM 40:1;O2; 5I: PI 36:2 and PI 40:6.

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
male 02, as close as 04, whose FISH has a fibre across it). A caption under the tiles says what each panel shows.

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
PANELS = {"Figure5H": ["CerP 40:1;O2", "SM 40:1;O2"], "Figure5I": ["PI 36:2", "PI 40:6"]}
# As in the legend. SEX-INVERTED, not SEX-DEPENDENT: James, 28 December 2026. PI 40:6 is pericentral in females and
# periportal in males, so the zonation does not merely differ by sex, it runs the other way.
CAPTION = {"Figure5H": "SEX AND ZONATION BIAS", "Figure5I": "SEX-INVERTED ZONATION BIAS"}
# The page is in points and is placed at 100%, so printed type is drawn type. Every number below is an absolute
# page point measured from the top left; the old page's own grid (2 x 3 tiles of 71.5784 pt at x 27.44 and
# 101.8816, y 192.6972, 110.4258 and 28.1544 from the page bottom) was read off the committed PDF before it
# was replaced, and is recorded here because the new grid is derived from the same tile pitch logic.
# The vertical chain is fixed by the space the two stacked panels have on the artboard: the figure's ink runs
# from 470.41 pt (where this panel's ink has started since 28 December 2026) to 738.66 pt (where Figure 5F, 5G
# and this panel all end, and where the outer box is measured), which is 268.25 pt for two panels and the gap
# between them. With a 10 pt gap each panel gets 129.13 pt of ink, and the chain below spends it as
#   5.01 heading cap + 2.50 + 2 x TILE_PT + GAP_PT + 3.00 + 6.44 caption cap = 129.13,
# which is what sets TILE_PT. Changing any line of that chain changes the tile.
PAGE_W, PAGE_H = 191.77, 134.0       # points
LEFT_PT = 22.0                       # the zone-key column, left of the tiles
TILE_PT = 54.59                      # one square tile
GAP_PT = 3.0                         # between tiles, the same across and down
HEAD_BASELINE_PT = 7.0               # the ion heading, baseline from the page top
TILES_TOP_PT = 9.5                   # top of the first tile row, from the page top
CAPTION_BASELINE_PT = 131.12         # the caption's baseline, from the page top
ROW_LEADING_PT = 7.7                 # between the two lines of a row's zone key
# 7 pt is the paper's floor for in-panel type (MSP_TEXT_PT in scripts/reports/manuscript_panel_io.R) and 9 pt the
# ceiling. The headings and the zone keys are at the floor; the caption at the ceiling. Nothing here may go below
# 7 pt: a label that does not fit is wrapped or shortened instead.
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


# THE CROP. The cores are round in a 400 x 400 MALDI-pixel (6.0 mm) square, so the corners of every tile were
# empty. 243 pixels is the side of the square that fits inside BOTH cores about their own centroids; the largest
# square inside a circle has side 0.7071 D, which is 250.3 px for core 05 and 247.6 px for core 02 by
# equivalent-circle diameter, so 243 is inside that bound as well as inside the masks. Both assertions are made
# at run time in crop_window(), so a different core, a redrawn mask or a larger half-side fails loudly here
# instead of cutting tissue off a tile silently. One side for every tile keeps one spatial scale across the sexes.
CROP_HALF_PX = 121                       # half-side in MALDI pixels; the side is 2 * CROP_HALF_PX + 1 = 243
CROP_SIDE_PX = 2 * CROP_HALF_PX + 1


def crop_window(core):
    """The crop square of one core, in MALDI pixels, about that core's own centroid."""
    mask = d[f"core_{core}"]
    rows, columns = np.nonzero(mask)
    centre = (int(round(rows.mean())), int(round(columns.mean())))
    r0, c0 = centre[0] - CROP_HALF_PX, centre[1] - CROP_HALF_PX
    r1, c1 = r0 + CROP_SIDE_PX, c0 + CROP_SIDE_PX
    assert 0 <= r0 and 0 <= c0 and r1 <= mask.shape[0] and c1 <= mask.shape[1], \
        f"the crop of core {core} runs off its 400 x 400 square"
    assert mask[r0:r1, c0:c1].all(), f"the crop of core {core} is not wholly inside the core"
    diameter = 2 * np.sqrt(mask.sum() / np.pi)
    assert CROP_SIDE_PX <= 0.7071 * diameter + 1e-9, \
        f"the crop of core {core} is larger than the square inscribed in a circle of its area"
    return r0, c0


def crop(image, core, scale):
    """Cut the crop window out of an image whose pixels are `scale` times the MALDI grid."""
    r0, c0 = crop_window(core)
    return image[r0 * scale:(r0 + CROP_SIDE_PX) * scale, c0 * scale:(c0 + CROP_SIDE_PX) * scale]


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
    x = LEFT_PT + column * (TILE_PT + GAP_PT)
    y = TILES_TOP_PT + row * (TILE_PT + GAP_PT)
    return fig.add_axes([x / PAGE_W, 1 - (y + TILE_PT) / PAGE_H, TILE_PT / PAGE_W, TILE_PT / PAGE_H])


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
    caption, bottom = fig.texts[0].get_window_extent(renderer), axes[-1][0].get_window_extent()
    assert 0 <= caption.x0 and caption.x1 <= fig.bbox.x1 and caption.y0 >= 0 and caption.y1 <= bottom.y0, \
        f"the caption runs off the page or into the tiles at {CAPTION_PT} pt"


def scale_bar(ax, side_px, um_per_px, colour):
    """500 um, drawn from the tile's own pixel count, so it rescales with the crop."""
    length = BAR_UM / um_per_px
    x1, y = side_px * 0.95, side_px * 0.94
    ax.plot([x1 - length, x1], [y, y], color=colour, lw=1.5, solid_capstyle="butt")


os.makedirs(os.path.join(OUT, "panels"), exist_ok=True)
os.makedirs(os.path.join(OUT, "source_data"), exist_ok=True)
log = []
for panel, lipids in PANELS.items():
    columns = ["FISH"] + lipids
    fig = plt.figure(figsize=(PAGE_W / 72, PAGE_H / 72))
    axes = [[tile_axes(fig, j, i) for j in range(len(columns))] for i in range(len(cores))]
    # The caption first, so that fig.texts[0] is the caption for check_labels_fit().
    page_text(fig, LEFT_PT + (len(columns) * TILE_PT + (len(columns) - 1) * GAP_PT) / 2, CAPTION_BASELINE_PT,
              CAPTION[panel], CAPTION_PT, ha="center", va="baseline")
    headings = []
    for j, column in enumerate(columns):
        centre = LEFT_PT + j * (TILE_PT + GAP_PT) + TILE_PT / 2
        # The m/z lines went on 28 December 2026 at James's request; the masses are in the legend and in
        # source_data/Figure4IJ_display.csv, and dropping them is what buys the heading row back to one line.
        label = "RNA FISH" if column == "FISH" else column
        headings.append(page_text(fig, centre, HEAD_BASELINE_PT, label, LABEL_PT, ha="center", va="baseline"))
    keys = []
    for i, (core, sex) in enumerate(zip(cores, sexes)):
        # The row label is the row's own two sex-by-zone colours, written as coloured words: it replaces both
        # the sex symbol that labelled the row and the two gene names that sat on the FISH tile.
        middle = TILES_TOP_PT + i * (TILE_PT + GAP_PT) + TILE_PT / 2
        keys.append([page_text(fig, LEFT_PT - 2.0, middle + (k - 0.5) * ROW_LEADING_PT + 0.358 * LABEL_PT,
                               label, LABEL_PT, ha="right", va="baseline", color=colour)
                     for k, (label, colour) in enumerate(ROW_KEY[sex])])
        for j, column in enumerate(columns):
            ax = axes[i][j]
            if column == "FISH":
                tile = fish_tile(core, sex)
                ax.imshow(tile, interpolation="none")
                scale_bar(ax, tile.shape[0], pixel_um / up, "white")
            else:
                tile = lipid_tile(core, column)
                ax.imshow(tile, cmap="gray", vmin=0, vmax=1, interpolation="none")
                scale_bar(ax, tile.shape[0], pixel_um, "black")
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
                            crop_origin_row=origin[0], crop_origin_column=origin[1], crop_maldi_pixels=CROP_SIDE_PX,
                            image_pixels=tile.shape[0],
                            um_per_image_pixel=pixel_um / up if column == "FISH" else pixel_um,
                            tile_pt=TILE_PT, um_per_pt=CROP_SIDE_PX * pixel_um / TILE_PT))
    check_labels_fit(fig, axes, headings, keys)
    fig.savefig(os.path.join(OUT, "panels", f"{panel}.pdf"), transparent=True)   # never hides the panel letter
    plt.close(fig)
    print("wrote", panel)
with open(os.path.join(OUT, "source_data", "Figure4IJ_display.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(log[0]), lineterminator="\n")
    w.writeheader(); w.writerows(log)
