#!/usr/bin/env python3
"""Lay out main Figure 4 and draw the page furniture that stands between its panels.

Figure 4 is the one main figure whose layout is not borrowed from FCGL_Fig4.ai. It was rebuilt from its
panels on 1 January 2027 and has three unframed sections, each with a vertical heading, and a caption under
each of the four image panels. So the geometry is COMPUTED here from the panels the repository draws, rather
than measured from artwork: the panels of a row stand on one axis line with equal white between them, the
right edge of all three rows is flush, and the white above and below each row is equal. Run after any Figure 4
panel changes, from the repository root:

    python3 scripts/reports/figure_4_page.py            # rewrite the layout and the furniture page
    python3 scripts/reports/figure_4_page.py --check    # fail if either is out of date, and write nothing

It writes two things and nothing else:

  * results/figure_panels/Figure4/Figure4_connectors.pdf, an artboard-sized page with the three vertical
    headings (XENIUM, MALDI-MSI, SPATIAL SORTING) and the 0.4 pt rule and caption under 4B, 4C, 4F and 4G.
    Figure 4 has had no frames since 1 January 2027, so this page carries no boxes.
  * the Figure 4 rows of results/figure_panels/main_figure_layout.csv, which
    scripts/reports/assemble_main_figures.py reads to place the panels and draw their letters.

The ink of a panel is measured with ghostscript's bbox device, not from its crop box, so the white space the
brief asks for is even on ink. Everything else a panel knows about itself - where its x axis or the foot of
its lower images lies, how far its image block reaches, where a connector arrow stands - is in
results/current/.../figure_script_source_data/figure4_geometry/, written by the panel scripts
(figure_4_helpers.R); the panel shelf itself holds panels and nothing else.

Needs pypdf, reportlab and ghostscript (envs/python_figure_reports.txt).
"""
import argparse
import csv
import io
import os
import re
import subprocess
import sys
from pathlib import Path

from pypdf import PdfReader, PdfWriter
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfgen import canvas

sys.path.insert(0, str(Path(__file__).resolve().parent))
from assemble_supplementary_figures import register_fonts                      # noqa: E402
from index_manuscript_replays import ROOT                                       # noqa: E402

PANELS = Path("results/figure_panels/Figure4")
GEOMETRY = Path("results/current/04_pericentral_and_periportal_hepatocyte_bias/figure_script_source_data/figure4_geometry")
LAYOUT = Path("results/figure_panels/main_figure_layout.csv")
CONNECTORS = PANELS / "Figure4_connectors.pdf"
ARTBOARD = (612.0, 792.0)
LETTERS = "ABCDEFGHIJK"
# The page, in points. BL and BR are the left and right ends of the art span Figure 4 shares with the other
# main figures; LX is the column the letters A, D, E and H stand in; LEFT is where the panels start, clear of
# the vertical headings; TOP is the white above the first row and PAD the white inside each row.
BL, BR, LX, TOP, PAD, HEADING, CAP, CAPTION = 5.157, 597.572, 25.0, 10.0, 12.5, 11, 8.6, 7
LEFT = BL + 27
INNER = 12          # the least white between two panels of the MALDI-MSI row
FLOOR = 788         # the last row must end above this
CAPTIONS = {"B": "SEX AND ZONATION BIAS", "C": "SEX-INVERTED ZONATION BIAS",
            "F": "SEX AND ZONATION BIAS", "G": "SEX-INVERTED ZONATION BIAS"}
ROWS = (("XENIUM", "ABC"), ("MALDI-MSI", "DEFG"), ("SPATIAL SORTING", "HIJK"))
# Connector arrows and their like stand on the grid 0.72 n + 0.24 pt of the finished page: 0.72 pt is a whole
# number of pixels at 100, 200 and 300 dpi and the 0.24 pt shift keeps a line off the pixel edges, so every
# 0.4 pt line prints the same width (the shared figure brief, 31 December 2026).
GRID = lambda v: round((v - .24) / .72) * .72 + .24


def ink(panel):
    """Left, right, top and bottom of a panel's ink on its own page, top down, from ghostscript."""
    source = PANELS / f"Figure4{panel}.pdf"
    report = subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=bbox", str(source)],
                            capture_output=True, text=True, check=True).stderr
    found = re.search(r"HiRes\w+: (.*)", report)
    if not found:
        raise ValueError(f"ghostscript reported no bounding box for {source}")
    box = [float(v) for v in found.group(1).split()]
    height = float(PdfReader(str(source)).pages[0].mediabox.height)
    return box[0], box[2], height - box[3], height - box[1]


def geometry(panel):
    with (GEOMETRY / f"Figure4{panel}.csv").open(encoding="utf-8", newline="") as stream:
        return {row["key"]: float(row["value"]) for row in csv.DictReader(stream)}


def build():
    """Place every panel, and return the placements, the caption rules and the heading positions."""
    box = {k: ink(k) for k in LETTERS}
    geo = {k: geometry(k) for k in LETTERS}
    width = lambda k: box[k][1] - box[k][0]
    height = lambda k: box[k][3] - box[k][2]
    at, page_at, lines = {}, {}, []

    def put(k, x, y):
        """x: where the panel's ink starts; y: the top of its page. Records both frames."""
        if "arrow_row_pt" in geo[k]:                       # a panel whose arrows must land on the page grid
            a = geo[k]["arrow_row_pt"]; y = GRID(y + a) - a; lines.append((k, round(y + a, 3)))
        page_at[k] = (x - box[k][0], y)
        at[k] = (x, y + box[k][2], x + width(k), y + box[k][3])

    def spread(ks, first, last=9):
        """Equal white between the panels of a row; the first ink at `first`, `last` before the right end."""
        gap = (BR - last - first - sum(map(width, ks))) / (len(ks) - 1)
        if gap < 9:
            raise ValueError(f"row {ks} leaves only {gap:.2f} pt between its panels")
        x = first; places = {}
        for k in ks:
            places[k] = x; x += width(k) + gap
        print(f"row {ks}: gap {gap:.2f} pt")
        return places

    def level(ks, places, y):
        """The x axes and image feet of a row on one level, the tallest panel starting at y."""
        axis = y + max(geo[k]["axis_pt"] - box[k][2] for k in ks)
        for k in ks:
            put(k, places[k], axis - geo[k]["axis_pt"])

    captions, heads, bands = [], [], []

    def caption(k, text):
        """A 0.4 pt rule under a panel's images, on the grid, and its caption. Returns left, right, foot."""
        a, b = (page_at[k][0] + geo[k][key] for key in ("span_left_pt", "span_right_pt"))
        y = GRID(at[k][3] + 6)
        if pdfmetrics.stringWidth(text, FONTS["text"], CAPTION) > b - a:
            text = text.replace(" ", "\n", 1)              # a caption wider than its images takes two lines
        rows = text.split("\n")
        if max(pdfmetrics.stringWidth(r, FONTS["text"], CAPTION) for r in rows) > b - a:
            raise ValueError(f"the caption of 4{k} is wider than its images even on two lines")
        captions.append((a, b, y, rows))
        return y + 9 + 8.5 * (len(rows) - 1)

    letters = []
    top = TOP
    # Row 1, XENIUM: the Xenium scatter and the two image panels, on one axis line.
    y = top + PAD
    places = spread("ABC", LEFT + 8)
    level("ABC", places, y)
    letters += [(k, LX if k == "A" else places[k], y + CAP) for k in "ABC"]
    feet = [caption(k, CAPTIONS[k]) for k in "BC"]
    foot = max([at[k][3] for k in "ABC"] + feet) + PAD
    bands.append((top, foot)); heads.append(("XENIUM", (top + foot) / 2)); top = foot

    # Row 2, MALDI-MSI: 4G ends flush with 4C and 4K; 4E, 4F and 4G with equal gaps; the y axis of 4E under
    # that of 4A; the cartoon 4D centred on 4E's plot and halfway between the top of the row and 4E.
    y = top + PAD
    axis_x = lambda k: page_at[k][0] + geo[k]["plot_left_pt"]
    right = BR - 9
    put("G", right - width("G"), y - box["G"][2])
    # The y axis of 4E lands under the y axis of 4A, as the brief asks; 4F then splits what is left evenly.
    x_e = at["A"][0] + geo["A"]["plot_left_pt"] - box["A"][0] - geo["E"]["plot_left_pt"] + box["E"][0]
    gap = (at["G"][0] - x_e - width("E") - width("F")) / 2
    put("F", at["G"][0] - gap - width("F"), y - box["F"][2])
    # The x axis of 4E stands on the foot of the lower images of 4F and 4G, as 4A does with 4B and 4C.
    put("E", x_e, at["F"][1] - box["F"][2] + geo["F"]["axis_pt"] - geo["E"]["axis_pt"])
    middle = axis_x("E") + geo["E"]["plot_width_pt"] / 2
    put("D", middle - width("D") / 2, (y + at["E"][1] - height("D")) / 2 - box["D"][2])
    if at["F"][0] - at["E"][2] < INNER:
        raise ValueError(f"4E and 4F are {at['F'][0] - at['E'][2]:.2f} pt apart, less than {INNER} pt")
    feet = [caption(k, CAPTIONS[k]) for k in "FG"]
    letters += [("D", LX, y + CAP), ("E", LX, at["E"][1] + CAP - 4)] + [(k, at[k][0] - 2, y + CAP) for k in "FG"]
    foot = max([at["E"][3]] + feet) + PAD
    bands.append((top, foot)); heads.append(("MALDI-MSI", (top + foot) / 2)); top = foot
    print(f"MALDI-MSI white: D-E {at['E'][1] - at['D'][3]:.1f}, E-F {at['F'][0] - at['E'][2]:.1f}, "
          f"F-G {at['G'][0] - at['F'][2]:.1f}")

    # Row 3, SPATIAL SORTING: the sorting cartoon left of the three plots, its left edge on the ink of 4A and
    # 4E and its foot on the foot of the row; the x axes of 4I, 4J and 4K level.
    y = top + PAD
    places = spread("HIJK", LEFT + 8)
    a = geo["H"]["arrow_column_pt"] - box["H"][0]
    places["H"] = GRID(places["H"] + a) - a
    level("IJK", places, y)
    put("H", places["H"], max(at[k][3] for k in "IJK") - box["H"][3])
    letters += [("H", LX, y + CAP)] + [(k, places[k], y + CAP) for k in "IJK"]
    foot = max(at[k][3] for k in "HIJK") + PAD
    bands.append((top, foot)); heads.append(("SPATIAL SORTING", (top + foot) / 2))

    # The page has to hold together: every panel inside the art span and its own row, no two overlapping, and
    # the last row clear of the page foot.
    if bands[-1][1] >= FLOOR:
        raise ValueError(f"Figure 4 ends at {bands[-1][1]:.1f} pt, below the {FLOOR} pt floor")
    for i, k in enumerate(LETTERS):
        one = at[k]
        if not (one[0] > BL and one[2] < BR):
            raise ValueError(f"4{k} runs outside the art span {BL:.2f} to {BR:.2f} pt")
        if not any(t < one[1] and one[3] < f for t, f in bands):
            raise ValueError(f"4{k} is not inside any row of the page")
        for other in LETTERS[i + 1:]:
            two = at[other]
            if not (one[2] <= two[0] or two[2] <= one[0] or one[3] <= two[1] or two[3] <= one[1]):
                raise ValueError(f"the ink of 4{k} and 4{other} overlap")
    print("row heights", [round(f - t, 1) for t, f in bands], "connector levels", lines)
    return page_at, letters, captions, heads, box


def furniture(captions, heads):
    """The artboard-sized page of headings and caption rules that lies under the panels."""
    out = io.BytesIO()
    drawing = canvas.Canvas(out, pagesize=ARTBOARD, invariant=1, initialFontName=FONTS["letter"])
    drawing.setFont(FONTS["letter"], HEADING)
    for name, y in heads:                                   # reading upward, centred on their row
        drawing.saveState(); drawing.translate(BL + 6 + .716 * HEADING, ARTBOARD[1] - y)
        drawing.rotate(90); drawing.drawCentredString(0, 0, name); drawing.restoreState()
    drawing.setLineWidth(.4); drawing.setFont(FONTS["text"], CAPTION)
    for a, b, y, rows in captions:
        drawing.line(a, ARTBOARD[1] - y, b, ARTBOARD[1] - y)
        for i, row in enumerate(rows):
            drawing.drawCentredString((a + b) / 2, ARTBOARD[1] - y - 9 - 8.5 * i, row)
    drawing.showPage(); drawing.save(); out.seek(0)
    writer = PdfWriter()
    writer.add_metadata({"/Title": "Figure 4 headings and captions"})
    sheet = writer.add_blank_page(*ARTBOARD)
    sheet.merge_page(PdfReader(out).pages[0])
    sheet.compress_content_streams()
    staged = io.BytesIO(); writer.write(staged); staged.seek(0)
    final = io.BytesIO(); PdfWriter(clone_from=PdfReader(staged)).write(final)
    return final.getvalue()


NOTE = ("Computed by scripts/reports/figure_4_page.py from the panels themselves, not measured from "
        "FCGL_Fig4.ai: Figure 4 was rebuilt on 1 January 2027 with three unframed sections, equal white "
        "between and around its panels, and the right edge of all three rows flush at {right:.1f} pt.")


def rows(page_at, letters, box):
    places = dict((k, (x, y)) for k, x, y in letters)
    right = max(page_at[k][0] + box[k][1] for k in LETTERS)
    out = [dict(figure="4", kind="connectors", reference="Fig4_connectors",
                file="Figure4/Figure4_connectors.pdf", left_pt=0.0, top_pt=0.0,
                width_pt=ARTBOARD[0], height_pt=ARTBOARD[1], scale=1.0, artwork_scale=1.0,
                letter="", letter_x_pt="", letter_baseline_pt="", letter_font="", letter_size_pt="",
                measured_from="The three vertical headings and the four caption rules "
                              "(scripts/reports/figure_4_page.py).")]
    for k in LETTERS:
        page = PdfReader(str(PANELS / f"Figure4{k}.pdf")).pages[0]
        left, top = page_at[k]
        out.append(dict(figure="4", kind="panel", reference=f"Fig4{k}", file=f"Figure4/Figure4{k}.pdf",
                        left_pt=round(left, 4), top_pt=round(top, 4),
                        width_pt=round(float(page.cropbox.width), 4),
                        height_pt=round(float(page.cropbox.height), 4), scale=1.0, artwork_scale=1.0,
                        letter=k, letter_x_pt=round(places[k][0], 4),
                        letter_baseline_pt=round(places[k][1], 4), letter_font="Arial Bold",
                        letter_size_pt=12.0, measured_from=NOTE.format(right=right)))
    return out


def write_layout(new):
    with LAYOUT.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream); fields = reader.fieldnames; existing = list(reader)
    kept = [row for row in existing if row["figure"] != "4"]
    at = next(i for i, row in enumerate(existing) if row["figure"] == "4")
    merged = kept[:at] + [{key: row.get(key, "") for key in fields} for row in new] + kept[at:]
    out = io.StringIO()
    writer = csv.DictWriter(out, fields, lineterminator="\n")
    writer.writeheader(); writer.writerows(merged)
    return out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="compare only; write nothing")
    args = parser.parse_args()
    FONTS.update(register_fonts())
    page_at, letters, captions, heads, box = build()
    wanted = {CONNECTORS: furniture(captions, heads), LAYOUT: write_layout(rows(page_at, letters, box)).encode()}
    stale = []
    for path, content in wanted.items():
        current = path.read_bytes() if path.exists() else b""
        same = current == content
        if path is CONNECTORS and not same:
            same = current[current.find(b"stream"):] == content[content.find(b"stream"):]
        if not same:
            stale.append(path)
    if args.check:
        if stale:
            parser.error("out of date, rerun scripts/reports/figure_4_page.py: "
                         + ", ".join(str(p) for p in stale))
        print("Figure 4's layout and furniture page are current")
        return
    for path, content in wanted.items():
        path.write_bytes(content)
    print(f"Wrote {CONNECTORS} and the Figure 4 rows of {LAYOUT}")


FONTS = {}

if __name__ == "__main__":
    os.chdir(ROOT)
    main()
