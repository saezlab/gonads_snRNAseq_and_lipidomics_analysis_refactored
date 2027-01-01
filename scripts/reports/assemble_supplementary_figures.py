#!/usr/bin/env python3
"""Assemble full supplementary figures from the checksummed panels in results/figure_panels.

Each figure is one page that places the vector panel PDFs in manuscript order with their
printed letters. A figure listed in SPLITS is divided into separate,
consecutively numbered figures (every later figure is renumbered and the parts are
relettered from A); SPLITS is empty since the manuscript adopted that split. A panel without a repository PDF (a schematic drawn in
Illustrator, other external artwork, or pending data) becomes a labelled grey placeholder, so the layout shows what still
has to be added by hand. The pages are layout proofs: publication assembly uses
the individual panels.

The page follows the six main figures rather than a paper size, so a supplementary figure
and a main figure reach the reader at the same magnification once both are placed at the
manuscript's column width (measured 24 December 2026 in FCGL_Fig1.ai ... FCGL_Fig6.ai):

  * the page is as wide as their artboard, 612 pt, with their median 6 mm margin, and
    grows downwards instead of scaling the panels to fit a fixed height, so every panel
    is placed at 100% unless one is wider than the text block on its own;
  * the panel letters are their Arial Bold 12 pt, black, set at the panel's top-left
    corner with the baseline 1 mm below the panel's top edge;
  * no figure title is drawn, because the manuscript's legend already carries it.
"""

import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import string
import subprocess
import tempfile
import textwrap

import pypdf
from pypdf import PdfReader, PdfWriter, Transformation

# This script was written against pypdf 5.4.0. pypdf 6 and 7 added parsing budgets that abort on a
# PDF whose content streams are long, a defence against hostile files; our own panels trip
# stream_parsing_work_maximum_count and the assembly dies with LimitReachedError part way through.
# The inputs here are the repository's own checksummed panels, listed in panel_manifest.csv and
# verified against it below, so the budgets are raised rather than the panels simplified. Older
# pypdf has no configuration API and needs none.
if hasattr(pypdf, "overwrite_configuration"):
    pypdf.overwrite_configuration(pypdf.get_configuration().with_overwrites(
        stream_parsing_work_maximum_count=200_000_000,
        stream_decoding_work_maximum_length=3_000_000_000,
        array_maximum_element_count=10_000_000,
        dictionary_maximum_element_count=10_000_000,
    ))

from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from assemble_manuscript_figures import COLUMN_GAP, ROW_GAP, ROWS
from index_manuscript_replays import INDEX, ROOT

PANEL_ROOT = ROOT / "results/figure_panels"
OUTPUT = PANEL_ROOT / "full_supp_figures"
# Measured 24 December 2026 from the main figures themselves (their %AI3_Cropmarks artboard,
# their Illustrator link boxes and the text objects of their panel letters); see the module
# docstring. The artboard is US Letter wide, so the page width is given in points, not mm.
PAGE_WIDTH = 612
MARGIN = 6 * mm
LETTER_FONT = "PanelLetter"
TEXT_FONT = "PlaceholderText"
LETTER_SIZE = 12
# Arial sets capitals at .716 of the type size, as manuscript_panel_io.R records, and the
# main figures drop the baseline 1 mm below the panel's top edge (median of 27 letters,
# range -2.1 to +8.8 mm). The rest of the capital stands above the panel, so the first row
# needs that much headroom under the top margin and every later row takes it out of ROW_GAP.
LETTER_DROP = 1 * mm
LETTER_RISE = 0.716 * LETTER_SIZE - LETTER_DROP
PLACEHOLDER = (80 * mm, 55 * mm)
FONTS = {}  # filled by register_fonts(): the panel letter face and the placeholder text face
# Manuscript figure -> letter groups that each become their own supplementary figure.
# Empty since 18 December 2026, when the manuscript itself split old S6, S10, S15 and S17 (19 -> 24 figures).
SPLITS = {}
# Figures whose rows stand INK_GAP apart from ink to ink, as in the main figures, where a panel's own margins do
# not count and the letters do. In every other figure ROW_GAP separates the panel pages, which is close enough.
INK_SPACED = {"S2", "S3", "S9", "S12", "S13", "S15", "S17", "S18", "S20"}
INK_GAP = 19.5
# Figures whose panels all go in at one scale below 100%, so that a page with a further row stays one page of the manuscript.
# S17 took the bottom row of Figure 5 on 31 December 2026 (James: all panels smaller together, no new figure).
# S7 took three panels of Figures 2 and 3 on 1 January 2027: B and D share a row only at .82, which prints 7 pt type at 5.74 pt.
FIGURE_SCALE = {"S7": 0.82, "S17": 0.88}
# Points, at 100%, a panel stands below the top of its row, so that the x axes of a row are level: S17F, G and H.
PANEL_DROP = {"FigS17F": 3.73, "FigS17G": 0.52}
# Figures whose panels stand at fixed places instead of being packed into rows: one row per panel, in points from the top
# left corner of the page, with the scale, the place of the letter and its size. S19 since 1 January 2027.
LAYOUT = PANEL_ROOT / "supp_figure_layout.csv"


class Slot:
    """One panel position: a vector PDF page or a placeholder box."""

    def __init__(self, ref, letter, entry, page=None, source=None, digest=None):
        self.ref, self.letter, self.entry = ref, letter, entry
        self.original_letter = letter
        self.page, self.source, self.sha256 = page, source, digest
        if page is None:
            self.width, self.height = PLACEHOLDER
        else:
            self.width, self.height = float(page.cropbox.width), float(page.cropbox.height)


def read_manifest():
    with (PANEL_ROOT / "panel_manifest.csv").open(encoding="utf-8", newline="") as stream:
        return {row["reference"]: row for row in csv.DictReader(stream) if row["format"] == "pdf"}


def read_slot(ref, letter, entry, row):
    source = PANEL_ROOT / row["file"] if row else None
    if source is None:
        if entry.get("state") not in ("external", "partial", "pending", "schematic"):
            raise ValueError(f"{ref} has no panel PDF but the manuscript index marks it {entry.get('state')}")
        return Slot(ref, letter, entry)
    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != row["sha256"]:
        raise ValueError(f"{source} differs from panel_manifest.csv")
    reader = PdfReader(io.BytesIO(raw))
    if len(reader.pages) != 1:
        raise ValueError(f"Expected a single-page panel: {source}")
    page = reader.pages[0]
    if page.rotation:
        page.transfer_rotation_to_content()
    return Slot(ref, letter, entry, page, source, digest)


def pack_rows(curated, slots):
    """Use the curated grouping while it still matches the letters, otherwise fill rows left to right in letter order."""
    letters = "".join(slot.letter for slot in slots)
    if curated and sorted("".join(ROWS.get(curated, ()))) == sorted(letters):  # a curated row may hold letters out of order
        by_letter = {slot.letter: slot for slot in slots}
        return [[by_letter[letter] for letter in row] for row in ROWS[curated]]
    usable = PAGE_WIDTH - 2 * MARGIN
    rows, current, span = [], [], 0
    for slot in slots:
        need = slot.width + (COLUMN_GAP if current else 0)
        if current and span + need > usable:
            rows.append(current)
            current, span = [], 0
            need = slot.width
        current.append(slot)
        span += need
    rows.append(current)
    return rows


def ink_edges(path):
    """The top and bottom of a panel's ink in its own page coordinates, from Ghostscript's bounding box."""
    report = subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=bbox", str(path)],
                            capture_output=True, text=True, check=True).stderr
    box = [line.split()[1:] for line in report.splitlines() if line.startswith("%%HiResBoundingBox:")]
    if len(box) != 1:
        raise ValueError(f"Ghostscript reports no single bounding box for {path}")
    return float(box[0][3]), float(box[0][1])


def row_gaps(figure, sized):
    """The distance from the bottom of each row's box to the top of the next one, in points."""
    if figure not in INK_SPACED:
        return [ROW_GAP] * (len(sized) - 1)
    edges = []  # of each row: white above its ink (negative where a letter rises over the box) and below it
    for row, scale, height in sized:
        above, below = [-LETTER_RISE], []
        for slot in row:
            if slot.source is None:
                above.append(0)
                below.append(height - slot.height * scale)
                continue
            top, bottom = ink_edges(slot.source)
            drop = PANEL_DROP.get(slot.ref, 0)
            above.append((float(slot.page.cropbox.top) - top + drop) * scale)
            below.append(height - (float(slot.page.cropbox.top) - bottom + drop) * scale)
        edges.append((min(above), min(below)))
    return [INK_GAP - edges[i][1] - edges[i + 1][0] for i in range(len(edges) - 1)]


def fit_page(rows, largest=1):
    """Scale each row to the text block, keeping every panel at 100% unless its row cannot fit.

    Only the width is fixed. A row packed here never overflows, so it is scaled down only when
    one panel is wider than the text block on its own, or when a curated grouping in ROWS asks
    for a row that is; the height follows from the rows, because page_height() lets the page grow.
    """
    usable = PAGE_WIDTH - 2 * MARGIN
    sized = []
    for row in rows:
        gap = (len(row) - 1) * COLUMN_GAP
        scale = min(largest, (usable - gap) / sum(slot.width for slot in row))
        sized.append((row, scale, scale * max(slot.height + PANEL_DROP.get(slot.ref, 0) for slot in row)))
    return sized


def page_height(sized, gaps):
    """As tall as the rows need: the margins, the headroom for the first row's letter and the gaps."""
    return (2 * MARGIN + LETTER_RISE + sum(height for _, _, height in sized)
            + sum(gaps))


def place(sized, height_of_page, gaps):
    """Every row centred on the page, with one gap between its panels.

    Rows were flush left against MARGIN until 28 December 2026, so a row of narrow panels left
    the whole of its slack in one block at the right-hand edge: Figure S6's second row ran out
    125 pt short of its right margin while its left margin was 17. James, 28 December 2026:
    "space all panels within each row evenly, here and elsewhere" - equal gaps between
    neighbouring panels and equal white either side of the row. The gap is still COLUMN_GAP and
    the row's height and scale are untouched, so no page in this folder changes height; only the
    x of every panel that is not in a row that already fills the text block.

    The gaps are equal between panel PAGES, not between the ink inside them, which is as near as
    this packer can come: a panel's own margins are its script's business and are not measured
    here. A main figure, whose panels are placed by hand in main_figure_layout.csv, is evened on
    the ink itself.
    """
    top = height_of_page - MARGIN - LETTER_RISE
    for row_number, (row, scale, height) in enumerate(sized, 1):
        span = sum(slot.width * scale for slot in row) + (len(row) - 1) * COLUMN_GAP
        left = (PAGE_WIDTH - span) / 2
        for column, slot in enumerate(row, 1):
            yield row_number, column, slot, left, top, scale
            left += slot.width * scale + COLUMN_GAP
        top -= height + (gaps[row_number - 1] if row_number <= len(gaps) else 0)


def draw_placeholder(drawing, figure, slot, x, y, scale):
    width, height = slot.width * scale, slot.height * scale
    drawing.setFillGray(0.92)
    drawing.setStrokeGray(0.6)
    drawing.setDash(3, 2)
    drawing.rect(x, y, width, height, stroke=1, fill=1)
    drawing.setDash()
    reason = {"external": "External artwork (not in the repository)",
              "schematic": "Drawn in Illustrator (not in the repository)",
              "partial": "Pending experimental data"}.get(slot.entry.get("state"), "Not in the repository")
    label = f"{figure}{slot.letter}"
    if label != slot.ref.removeprefix("Fig"):
        label += f" (manuscript {slot.ref.removeprefix('Fig')})"
    lines = [label, reason, ""] + textwrap.wrap(slot.entry["title"], 38)
    drawing.setFillGray(0.3)
    size = 8 * min(1, scale)
    drawing.setFont(FONTS["text"], size)
    start = y + height / 2 + (len(lines) - 1) * size * 0.65
    for number, line in enumerate(lines):
        drawing.drawCentredString(x + width / 2, start - number * size * 1.3, line)


def read_layout():
    """The rows of supp_figure_layout.csv by figure, then by panel reference."""
    fixed = {}
    with LAYOUT.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            fixed.setdefault(row["figure"], {})[row["reference"]] = row
    return fixed


def place_fixed(figure, slots, rows, height_of_page):
    """Every panel where supp_figure_layout.csv puts it, in the form place() returns, with the letter's place and size."""
    if set(rows) != {slot.ref for slot in slots}:
        raise ValueError(f"supp_figure_layout.csv and the manuscript index name different panels of {figure}")
    for slot in slots:
        row = rows[slot.ref]
        if slot.page is None or max(abs(slot.width - float(row["width_pt"])), abs(slot.height - float(row["height_pt"]))) > .02:
            raise ValueError(f"{slot.ref} no longer has the page size supp_figure_layout.csv was made for")
        yield (int(row["row"]), int(row["column"]), slot, float(row["left_pt"]), height_of_page - float(row["top_pt"]),
               float(row["scale"]), (float(row["letter_x_pt"]), height_of_page - float(row["letter_baseline_pt"]),
                                     float(row["letter_size_pt"])))


def assemble(figure, curated, slots, directory, fixed=None):
    if fixed:
        heights = {float(row["page_height_pt"]) for row in fixed.values()}
        if len(heights) != 1:
            raise ValueError(f"supp_figure_layout.csv gives {figure} more than one page height")
        page = (PAGE_WIDTH, heights.pop())
        positions = place_fixed(figure, slots, fixed, page[1])
    else:
        sized = fit_page(pack_rows(curated, slots), FIGURE_SCALE.get(figure, 1))
        gaps = row_gaps(figure, sized)
        page = (PAGE_WIDTH, page_height(sized, gaps))
        positions = ((*item, (item[3], item[4] - LETTER_DROP, LETTER_SIZE)) for item in place(sized, page[1], gaps))
    labels_pdf = io.BytesIO()
    # The canvas declares its initial font in every page's resources whether or not a glyph is
    # set in it, so it starts on the panel letters' face and the page carries no unembedded one.
    drawing = canvas.Canvas(labels_pdf, pagesize=page, invariant=1, initialFontName=FONTS["letter"],
                            initialFontSize=LETTER_SIZE)
    writer = PdfWriter()
    writer.add_metadata({"/Title": f"Figure {figure}"})
    sheet = writer.add_blank_page(*page)
    placements = []
    for row, column, slot, x, top, scale, (letter_x, letter_y, letter_size) in positions:
        y = top - (slot.height + PANEL_DROP.get(slot.ref, 0)) * scale
        if slot.page is None:
            draw_placeholder(drawing, figure, slot, x, y, scale)
        else:
            box = slot.page.cropbox
            sheet.merge_transformed_page(slot.page, Transformation().translate(-float(box.left), -float(box.bottom))
                                         .scale(scale).translate(x, y))
        drawing.setFillGray(0)
        drawing.setFont(FONTS["letter"], letter_size)
        drawing.drawString(letter_x, letter_y, slot.letter)
        placements.append((figure, slot.letter, slot.ref, row, column,
                           "panel" if slot.page is not None else "placeholder", slot.entry.get("state", ""),
                           slot.entry["title"], os.path.relpath(slot.source, OUTPUT) if slot.source else "",
                           slot.sha256 or "", x / mm, y / mm, slot.width * scale / mm, slot.height * scale / mm,
                           scale, page[0] / mm, page[1] / mm))
    drawing.showPage()
    drawing.save()
    sheet.merge_page(PdfReader(labels_pdf).pages[0])
    sheet.compress_content_streams()
    # Each merge_transformed_page() call replaces the sheet's content stream and leaves the
    # previous one in the writer, unreferenced; write() serialises it anyway, so the file
    # carries one uncompressed copy of the page per panel. On pypdf 5.4.0 that took Figure S9
    # from 1.0 MB to 28.8 MB and the folder from 21 MB to 172 MB. Cloning the finished
    # document keeps only what the page tree reaches. Checked: text and a 60 dpi raster of
    # every page are identical either way.
    staged = io.BytesIO()
    writer.write(staged)
    staged.seek(0)
    with (directory / f"Figure{figure}.pdf").open("wb") as stream:
        PdfWriter(clone_from=PdfReader(staged)).write(stream)
    return placements


def plan(figures, spec):
    """Number the assembled figures consecutively, splitting the figures listed in SPLITS."""
    layout, number = [], 0
    for original in figures:
        letters = spec["figures"][original]
        groups = SPLITS.get(original, (letters,))
        if "".join(groups) != letters:
            raise ValueError(f"SPLITS for {original} do not cover its letters {letters}")
        for group in groups:
            number += 1
            layout.append((f"S{number}", original, group, None if len(groups) > 1 else original))
    return layout


def write_index(staging, layout, placements):
    with (staging / "assembly.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(("figure", "printed_label", "manuscript_reference", "row", "column", "kind", "index_state",
                      "analysis", "source_from_assembly", "source_sha256", "x_mm", "y_mm", "width_mm", "height_mm",
                      "scale", "page_width_mm", "page_height_mm"))
        for item in placements:
            out.writerow((*item[:10], *(f"{value:.4f}" for value in item[10:])))
    lines = ["# Full supplementary figures", "",
             "Layout proofs: each PDF is one page with the vector panels from the folder above, in manuscript",
             "order with their printed letters. Any figure listed in SPLITS (none at present) is split into separate,",
             "renumbered figures; the table maps each assembled figure back to its manuscript panels. Panels that",
             "have no repository PDF are grey placeholders. Publication assembly uses the individual panels; rebuild these pages after",
             "any panel changes with", "", "```sh", "python3 scripts/reports/assemble_supplementary_figures.py",
             "```", "",
             "Each page is as wide as the main figures' artboard (612 pt) and as tall as its panels need, so a",
             "supplementary figure placed at the manuscript's column width reaches the reader at the same",
             "magnification as a main figure. The letters are the main figures' Arial Bold 12 pt. No figure title is",
             "drawn: the manuscript legend carries it. Figures listed in",
             "[supp_figure_layout.csv](../supp_figure_layout.csv) stand at fixed places, with letters at the scale of the page.", "",
             f"[Manuscript index]({quote_rel(INDEX)}) · [Panel placement, scale and source hashes](assembly.csv)", "",
             "| Figure | Panels | Manuscript panels | Page (mm) | Scale |", "| --- | --- | --- | --- | --- |"]
    for figure, original, group, curated in layout:
        mine = [item for item in placements if item[0] == figure]
        letters = "".join(item[1] for item in mine)
        source = original if curated else original + (f"{group[0]}–{group[-1]}" if len(group) > 1 else group)
        lines.append(f"| [Figure {figure}](Figure{figure}.pdf) | {letters} | {source} | "
                     f"{mine[0][15]:.0f} × {mine[0][16]:.0f} | {min(item[14] for item in mine):.0%} |")
    lines.extend(["", "## Placeholders", "", "| Panel | Manuscript panel | Index state | Analysis |",
                  "| --- | --- | --- | --- |"])
    for item in placements:
        if item[5] == "placeholder":
            lines.append(f"| {item[0]}{item[1]} | {item[2].removeprefix('Fig')} | {item[6]} | {item[7]} |")
    (staging / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def quote_rel(target):
    return os.path.relpath(target, OUTPUT).replace(" ", "%20")


def register_fonts():
    """Register Arial, the typeface the main figures set their panel letters in.

    fontconfig resolves it the way the repository's R panels already do, every one of which
    is drawn with family = "Arial" (manuscript_panel_io.R). fontconfig answers every request
    with something, so the family it reports is checked. Without Arial the drawing falls back
    to the base-14 Helvetica-Bold, which shares Arial's metrics, so the letters keep their
    size and position; the run says which was used.
    """
    chosen = {}
    for key, style, fallback in (("letter", "Bold", "Helvetica-Bold"), ("text", "Regular", "Helvetica")):
        name = LETTER_FONT if key == "letter" else TEXT_FONT
        try:
            matched = subprocess.run(["fc-match", "-f", "%{family}\t%{file}", f"Arial:style={style}"],
                                     capture_output=True, text=True, check=True).stdout.split("\t")
        except (OSError, subprocess.SubprocessError):
            matched = []
        if len(matched) == 2 and "Arial" in matched[0].split(","):
            pdfmetrics.registerFont(TTFont(name, matched[1]))
            chosen[key] = name
        else:
            chosen[key] = fallback
    return chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.parse_args()
    spec = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
    entries = {ref: entry for entry in spec["entries"] for ref in entry["refs"] if ref.startswith("Fig")}
    figures = sorted((figure for figure in spec["figures"] if figure.startswith("S")), key=lambda f: int(f[1:]))
    FONTS.update(register_fonts())
    manifest = read_manifest()
    try:
        fixed = read_layout()
        layout = plan(figures, spec)
        with tempfile.TemporaryDirectory(prefix=".full-supp-", dir=PANEL_ROOT.parent) as scratch:
            staging = Path(scratch) / "ready"
            staging.mkdir()
            placements = []
            for figure, original, group, curated in layout:
                slots = []
                for new_letter, letter in zip(string.ascii_uppercase, group):
                    ref = f"Fig{original}{letter}"
                    slot = read_slot(ref, letter, entries[ref], manifest.get(ref))
                    slot.letter = new_letter
                    slots.append(slot)
                placements.extend(assemble(figure, curated, slots, staging, fixed.get(figure)))
            write_index(staging, layout, placements)
            if OUTPUT.exists():
                shutil.rmtree(OUTPUT)
            staging.rename(OUTPUT)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    shrunk = {}
    for item in placements:
        if item[14] < 1:
            shrunk[item[0]] = min(item[14], shrunk.get(item[0], 1))
    shrunk = sorted(shrunk.items(), key=lambda item: int(item[0][1:]))
    print(f"Assembled {len(layout)} supplementary figures from {len(figures)} manuscript figures in {OUTPUT}")
    face = pdfmetrics.getFont(FONTS["letter"]).face.name
    face = face.decode("latin1") if isinstance(face, bytes) else face
    print(f"Panel letters in {face} {LETTER_SIZE} pt on a {PAGE_WIDTH:.0f} pt page; "
          + ("every panel at 100%" if not shrunk else
             "below 100%: " + ", ".join(f"{figure} {scale:.0%}" for figure, scale in shrunk)))


if __name__ == "__main__":
    main()
