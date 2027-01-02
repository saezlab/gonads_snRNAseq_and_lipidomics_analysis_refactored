"""Image panels of main Figure 4: B (Cyp2c38 and C9 Xenium), C (Aox3 and Gls2 transcript density),
F and G (the MALDI-MSI and RNA FISH image pairs).

Run from the repository root, one panel a call:

    python3 scripts/reports/figure_4_image_panels.py <B|C|FG> [plot height in pt] [--output=DIR]

Each call writes <output>/Figure4<letter>.pdf and <output>/geometry/Figure4<letter>.csv, the measurements
scripts/reports/figure_4_page.py needs: axis_pt, the foot of the panel's lower images in points below the page
top, and span_left_pt / span_right_pt, the two ends of the image block, which set the width of the 0.4 pt rule
and the caption the page draws under B, C, F and G.

B redraws the two Xenium tiles of Figures S13F and S13E at Figure 4's size, from the same table and outlines, so
the main figure and the supplement cannot drift apart. C redraws the transcript-density fields of the Xenium
image panels with Aox3 beside Gls2, the periportal reference without a sex bias. F and G cut one field out of the
two Experiment 4 cores of data/maldi_msi/expt4/figure4ij_cores.npz (female core 05, male core 02) at one
magnification, one display scale for both sexes, and draw the FISH pair once as the zonation reference for both.

Needs the Xenium image environment (numpy, pandas, matplotlib, Pillow); see data/Xenium/image_panels/README.md.
"""
import os, sys
R = os.getcwd(); job = sys.argv[1]; H = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 0.0
OUTPUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--output=")), "results/figure_panels/Figure4")
import glob as _glob
GEOMETRY = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--geometry=")),
                _glob.glob("results/current/04*/figure_script_source_data")[0] + "/figure4_geometry")
sys.argv = ["figure_4_image_panels.py", "--output=" + os.path.join(OUTPUT, "unused")]
sys.path[:0] = [R + "/scripts/core", R + "/scripts/core/xenium"]
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.transforms import Affine2D
from sex_symbol import draw_sex_symbol
STYLE = {"font.family": ["Arial", "DejaVu Sans"], "font.size": 7, "pdf.fonttype": 42, "text.color": "black", "image.composite_image": False}
COL = {"female": "#e54141", "male": "#4173d8"}
GENE = dict(fontsize=7, fontweight="bold", fontstyle="italic"); HEAD = 10.0; GAP = 9.0      # gene name over the images; white between two images
BORDER = .35        # pt, the black line around every image of B, C, F and G, centred on the image edge
# The field of F and G, in MALDI pixels of 15 um: 1.68 x 3.09 mm, the same magnification as the first submission.
FIELD_ROWS, FIELD_COLUMNS = 206, 112
os.makedirs(GEOMETRY, exist_ok=True)


def geometry(letter, **values):
    with open(f"{GEOMETRY}/Figure4{letter}.csv", "w", newline="\n") as out:
        out.write("key,value\n")
        for key, value in values.items():
            out.write(f"{key},{value:.15g}\n")


def save(fig, letter, axis, span):
    fig.savefig(f"{OUTPUT}/Figure4{letter}.pdf", transparent=True); plt.close(fig)
    geometry(letter, axis_pt=axis, span_left_pt=span[0], span_right_pt=span[1])


def page(w, h):
    fig = plt.figure(figsize=(w / 72, h / 72)); ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off"); return fig, ax


if job == "B":       # Cyp2c38 and C9, female over male; the images and their two names fill the height of A's plot
    import xenium_main_figure_panels as X
    plt.rcParams.update(STYLE)
    TH = (H - HEAD - GAP) / 2; TW = TH * 151.4841 / 73.4649; L = 13.0; PW = L + 2 * TW + GAP + 1; PH = H + 1
    fig, ax = page(PW, PH)
    off = {"female": {"CV": (11, -1), "PT": (-11, 0)}, "male": {"CV": (13, -3), "PT": (-12, 0)}}   # vessel names, pt from the centre of the outline
    for c, key in enumerate(("FigureS13F", "FigureS13E")):
        g = X.G4[key]; x = L + c * (TW + GAP); ax.text(x + TW / 2, PH - 6, g["gene"], ha="center", va="baseline", **GENE)
        for r, sex in enumerate(("female", "male")):
            y = PH - HEAD - TH - r * (TH + GAP); box, _, vessels = g[sex]
            tag, = set(X.TILES.panel[X.TILES.gene == g["gene"]]); row = X.tile_row(tag, g["gene"], sex)    # by gene: the table keeps older panel names
            X.place(ax, row, (x, y, TW, TH), True)
            um = row.scale_bar_px / row.scale_bar_um / row.export_px_per_tile_px * TW / row.tile_width      # pt per um
            ax.add_patch(Rectangle((x + TW - 4 - 50 * um - 1.5, y + 2.6), 50 * um + 3, 4, fc="white", ec="none", zorder=4))
            ax.add_patch(Rectangle((x + TW - 4 - 50 * um, y + 4), 50 * um, 1.4, color="black", lw=0, zorder=5))
            tr = Affine2D().translate(-box[0], -box[1]).scale(TW / box[2], TH / box[3]).translate(x, y)
            for v, start, seg, dash in vessels:
                o = X.outline(start, seg).transformed(tr); p = PathPatch(o, fill=False, ec="black", lw=.8, ls=(0, (2, 1.6)), zorder=3); ax.add_patch(p)
                p.set_clip_path(Rectangle((x, y), TW, TH, transform=ax.transData))
                b = o.get_extents(); dx, dy = off[sex][v]; tx = (b.x0 + b.x1) / 2 + dx; ty = (b.y0 + b.y1) / 2 + dy
                assert x + 5 < tx < x + TW - 5 and y + 4 < ty < y + TH - 4, (key, sex, v, tx - x, ty - y)
                ax.text(tx, ty, v, fontsize=7, ha="center", va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=.6))
            ax.add_patch(Rectangle((x, y), TW, TH, fill=False, ec="black", lw=BORDER, zorder=7))
            if c == 0: draw_sex_symbol(fig, sex, 5, y + TH / 2, COL[sex])
    save(fig, "B", H, (L, L + 2 * TW + GAP))

if job == "C":       # transcript density: Aox3 beside the periportal marker Gls2, one field a sex, female over male, in the rows of B; one grey scale
    s = open(R + "/scripts/core/xenium/xenium_image_panels.py").read(); a = "Path(__file__).resolve().parents[3]"; b = "OUT.mkdir(parents=True"
    assert s.count(a) == 1 and s.count(b) == 1
    M = {"__name__": "xenium_image_panels"}
    exec(compile(s[:s.index(b)].replace(a, f"Path({R!r})"), "xenium_image_panels.py", "exec"), M)   # its functions; nothing is drawn
    plt.rcParams.update(STYLE)
    lo, hi = M["FIG5E_SCALE"]; shown = M["FIG5E_SHOWN_UM"]; full = M["FIG5E_FIELDS"]; mm = 25.4 / 72
    density = M["pd"].read_csv(M["DATA"] / "marker_density.csv.gz")
    fields = {k: (x + (w - shown) / 2, y, shown, h) for k, (x, y, w, h) in full.items()}; high = full["female"][3]
    TH = (H - HEAD - GAP) / 2; TW = TH * shown / high; L = 24.0; PW = L + 2 * TW + GAP + 1; PH = H + 1; fig, _ = page(PW, PH)

    def tile(x, top, w, h, lw):
        ax = fig.add_axes([x / PW, 1 - (top + h) / PH, w / PW, h / PH]); ax.set_xticks([]); ax.set_yticks([])
        for p in ax.spines.values(): p.set_linewidth(lw); p.set_zorder(10); p.set_visible(lw > 0)
        return ax

    for c, gene in enumerate(("Aox3", "Gls2")):
        x = L + c * (TW + GAP); fig.text((x + TW / 2) / PW, 1 - 7 / PH, gene, ha="center", va="baseline", **GENE)
        for r, sex in enumerate(fields):
            top = HEAD + r * (TH + GAP); ax = tile(x, top, TW, TH, BORDER); f = fields[sex]
            img, box = M["binned"](density[(density.gene == gene) & (density.sex == sex)], full[sex], lo, hi)
            M["show"](ax, img, *box); ax.set_xlim(f[0], f[0] + f[2]); ax.set_ylim(f[1] + f[3], f[1])
            M["scale_bar"](ax, f, 200, "black", mm_per_um=TH * mm / f[3])
            if c == 0: draw_sex_symbol(fig, sex, 16, PH - top - TH / 2, COL[sex])
    BH = 30.0; mid = HEAD + TH + GAP / 2; ax = tile(2, mid - BH / 2, 4.5, BH, .2)      # the key left of the images and reading upward, as in F and G
    g = np.round(255 * np.linspace(0, 1, hi - lo + 1)).astype(np.uint8)
    ax.imshow(np.repeat(g[:, None, None], 3, axis=2), aspect="auto", extent=(0, 1, 0, 1))
    for v, s, va in ((mid + BH / 2 + 2, f"\u2264{lo}", "top"), (mid - BH / 2 - 2, f"\u2265{hi}", "bottom")):
        fig.text(4.25 / PW, 1 - v / PH, s, ha="center", va=va, rotation=90, fontsize=7)
    save(fig, "C", H, (L, L + 2 * TW + GAP))

if job == "FG":      # female / male pairs: F the FISH and three lipids (2 x 2), G two lipids (1 x 2), one magnification and one scale for both sexes
    plt.rcParams.update(STYLE); ZONE = {"female": ("#bf2e2e", "#ff6969"), "male": ("#205cbc", "#7ba7ff")}
    GAMMA, BRIGHT = .45, {"Cyp2e1": .65, "Cyp2f2": 1.0}   # as scripts/core/maldi_msi/figure_4ij_expt4.py
    d = np.load("data/maldi_msi/expt4/figure4ij_cores.npz")
    cores = dict(female="05", male="02"); up = int(d["upsample"]); um = float(d["pixel_um"])
    ion = {c: dict(zip(d["ion_names"], d["ions_" + c])) for c in cores.values()}
    rgb = lambda h: np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    # ONE scale for both sexes. FISH: each gene from the 90th percentile of the other zone to that of its own zone,
    # over both cores. Lipid: 0 to the 99.5th percentile over the pixels of both cores together.
    fish = {g: tuple(float(np.percentile(d[f"stored_{g}_{z}"], 90)) for z in zz)
            for g, zz in (("Cyp2e1", ("periportal", "pericentral")), ("Cyp2f2", ("pericentral", "periportal")))}
    HX, WX = FIELD_ROWS, FIELD_COLUMNS; PT = 74.88 / 193; TH, TW = HX * PT, WX * PT
    G = 5.0; RG = 11.0; T = 15.0; FOOT = 1.0; BAR = 500; LI = 21.0; BG = 10.0
    PANELS = {"F": [["FISH", "PE 38:6"], ["SM 40:1;O2", "CerP 40:1;O2"]], "G": [["PI 36:2", "PI 34:2"]]}
    pair = 2 * TW + G; PH = T + 2 * TH + RG + FOOT; vert = dict(fontsize=7, rotation=90, ha="center")
    org = {}
    for c in cores.values():
        m = d["core_" + c]; rr, cc = np.nonzero(m)
        r0 = int(round(rr.mean())) - HX // 2; c0 = int(round(cc.mean())) - WX // 2
        assert m[r0:r0 + HX, c0:c0 + WX].all(), f"the field of core {c} leaves the tissue"
        org[c] = (r0, c0)

    def images(name, x0, y):
        for c, (sex, core) in enumerate(cores.items()):
            r0, c0 = org[core]; x = x0 + c * (TW + G); a = fig.add_axes([x / PW, 1 - (y + TH) / PH, TW / PW, TH / PH])
            if name == "FISH":
                im = np.zeros((HX * up, WX * up, 3))
                for g, colour in zip(("Cyp2e1", "Cyp2f2"), ZONE[sex]):
                    lo, hi = fish[g]
                    im += BRIGHT[g] * (np.clip((d[f"fish_{g}_{core}"][r0 * up:(r0 + HX) * up, c0 * up:(c0 + WX) * up].astype(float) - lo) / (hi - lo), 0, 1) ** GAMMA)[..., None] * rgb(colour)
                im = np.clip(im, 0, 1)
            else:
                im = 1 - np.clip(ion[core][name][r0:r0 + HX, c0:c0 + WX] / lim[name], 0, 1); assert np.isfinite(im).all()
            a.imshow(im, cmap="gray", vmin=0, vmax=1, interpolation="none", extent=(0, WX, HX, 0), aspect="auto")
            a.set_xticks([]); a.set_yticks([])
            [s.set_linewidth(BORDER) for s in a.spines.values()]
            bp = BAR / um
            a.plot([WX * .94 - bp, WX * .94], [HX * .96] * 2, lw=1.5, solid_capstyle="butt",
                   color="white" if name == "FISH" or im[int(HX * .93):int(HX * .99), int(WX * .94 - bp):int(WX * .94)].mean() < .62 else "black")
            if y == T: draw_sex_symbol(fig, sex, x + TW / 2, PH - 6, COL[sex])

    for letter, GRIDS in PANELS.items():
        PW = len(GRIDS) * (LI + pair) + (len(GRIDS) - 1) * BG + 1
        fig = plt.figure(figsize=(PW / 72, PH / 72)); fr = fig.add_axes([0, 0, 1, 1]); fr.set_xlim(0, PW); fr.set_ylim(PH, 0); fr.axis("off")
        left = [LI + k * (pair + BG + LI) for k in range(len(GRIDS))]
        for k, names in enumerate(GRIDS):
            x0 = left[k]; b = x0 - LI
            for r, name in enumerate(names):
                y = T + r * (TH + RG); mid = y + TH / 2
                if name == "FISH":
                    images(name, x0, y)
                    for g, c, dy, va in (("Cyp2e1", "#666666", 2, "top"), ("Cyp2f2", "#BBBBBB", -2, "bottom")):
                        fr.text(b + 15.25, mid + dy, g, color=c, va=va, fontweight="bold", fontstyle="italic", **vert)
                    continue
                lim = {name: float(np.percentile(np.concatenate([ion[c][name][d["core_" + c]] for c in cores.values()]), 99.5))}
                print(name, "limit", lim[name]); images(name, x0, y)
                bh = 30.0; by = mid - bh / 2 + 8
                a = fig.add_axes([(b + 12.5) / PW, 1 - (by + bh) / PH, 4.5 / PW, bh / PH])
                a.imshow(np.linspace(0, 1, 256)[:, None], cmap="gray", vmin=0, vmax=1, aspect="auto"); a.set_xticks([]); a.set_yticks([])
                [s.set_linewidth(.2) for s in a.spines.values()]
                fr.text(b + 14.75, by + bh + 2, "0", va="top", **vert)
                fr.text(b + 14.75, by - 2, f"\u2265{lim[name]:,.0f}", va="bottom", **vert)
                fr.text(b + 5, mid, name, va="center", fontweight="bold", **vert)
        foot = T + 2 * TH + RG
        save(fig, letter, foot, (left[0], left[-1] + pair))
        print(letter, "page", round(PW, 1), round(PH, 1), "image", round(TW, 2), round(TH, 2), "field mm", WX * um / 1000, HX * um / 1000)
