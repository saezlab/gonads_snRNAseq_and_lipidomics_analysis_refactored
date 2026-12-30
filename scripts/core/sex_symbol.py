"""Female and male symbols in strokes, for the Python panels.

The geometry and the stroke (MSP_SEX_LINE_PT) are those of msp_sex_symbol() in scripts/reports/manuscript_panel_io.R, so every
figure carries one symbol. Drawn, not set as type: the glyphs of Arial are thinner than the lines beside them.
"""
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

STROKE_PT = 296 / 2048 * 8                   # 1.16 pt, MSP_SEX_LINE_PT
SIZE = 0.72                                  # of msp_sex_symbol()'s millimetres, the size that stands with 7 pt type
UNIT_PT = SIZE * 72 / 25.4                   # the ring's radius
# Segments in ring radii from the ring's centre, y up; the box is the whole symbol's.
STROKES = {"female": ((0, -1, 0, -2.9), (-1, -1.9, 1, -1.9)), "male": ((.71, .71, 2, 2), (2, 2, .9, 2), (2, 2, 2, .9))}
BOX = {"female": (-1, -2.9, 1, 1), "male": (-1, -1, 2, 2)}


def width_pt(sex):
    return (BOX[sex][2] - BOX[sex][0]) * UNIT_PT + STROKE_PT


def draw_sex_symbol(fig, sex, x_pt, y_pt, colour):
    """The symbol with the middle of its box at x_pt, y_pt: page points from the lower left corner of the figure."""
    x0, y0, x1, y1 = BOX[sex]
    cx, cy = x_pt - (x0 + x1) / 2 * UNIT_PT, y_pt - (y0 + y1) / 2 * UNIT_PT
    place = dict(transform=fig.dpi_scale_trans, zorder=10)
    fig.add_artist(Circle((cx / 72, cy / 72), UNIT_PT / 72, fill=False, ec=colour, lw=STROKE_PT, **place))
    for a, b, c, d in STROKES[sex]:
        fig.add_artist(Line2D([(cx + a * UNIT_PT) / 72, (cx + c * UNIT_PT) / 72],
                              [(cy + b * UNIT_PT) / 72, (cy + d * UNIT_PT) / 72], color=colour, lw=STROKE_PT,
                              solid_capstyle="butt", **place))
