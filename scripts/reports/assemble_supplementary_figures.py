#!/usr/bin/env python3
"""Assemble full supplementary figures from the checksummed panels in results/figure_panels.

Each figure is one A4 page that places the vector panel PDFs in manuscript order with
their printed letters. A figure listed in SPLITS is divided into separate,
consecutively numbered figures (every later figure is renumbered and the parts are
relettered from A); SPLITS is empty since the manuscript adopted that split. A panel without a repository PDF (a schematic drawn in
Illustrator, other external artwork, or pending data) becomes a labelled grey placeholder, so the layout shows what still
has to be added by hand. The pages are layout proofs: publication assembly uses
the individual panels.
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
import tempfile
import textwrap

import pypdf
from pypdf import PdfReader, PdfWriter, Transformation
import reportlab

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

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from assemble_manuscript_figures import (COLUMN_GAP, LABEL_FONT, LABEL_SIZE, LETTER_GUTTER, MARGIN, ROW_GAP,
                                         ROWS)
from index_manuscript_replays import INDEX, ROOT

PANEL_ROOT = ROOT / "results/figure_panels"
OUTPUT = PANEL_ROOT / "full_supp_figures"
TITLE_FONT = "FigureTitle"
TEXT_FONT = "PlaceholderText"
TITLE_SIZE = 12
TITLE_SPACE = 9 * mm
PLACEHOLDER = (80 * mm, 55 * mm)
# Manuscript figure -> letter groups that each become their own supplementary figure.
# Empty since 18 December 2026, when the manuscript itself split old S6, S10, S15 and S17 (19 -> 24 figures).
SPLITS = {}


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
    if curated and sorted("".join(ROWS.get(curated, ()))) == sorted(letters):  # a curated row may hold letters out of order (S21)
        by_letter = {slot.letter: slot for slot in slots}
        return [[by_letter[letter] for letter in row] for row in ROWS[curated]]
    usable = A4[0] - 2 * MARGIN
    rows, current, span = [], [], 0
    for slot in slots:
        need = LETTER_GUTTER + slot.width + (COLUMN_GAP if current else 0)
        if current and span + need > usable:
            rows.append(current)
            current, span = [], 0
            need = LETTER_GUTTER + slot.width
        current.append(slot)
        span += need
    rows.append(current)
    return rows


def fit_page(rows):
    """Scale each row to the page width, then the whole figure to the page height."""
    page_width, page_height = A4
    available = page_height - 2 * MARGIN - TITLE_SPACE
    sized = []
    for row in rows:
        gap = len(row) * LETTER_GUTTER + (len(row) - 1) * COLUMN_GAP
        scale = min(1, (page_width - 2 * MARGIN - gap) / sum(slot.width for slot in row))
        sized.append((row, scale, scale * max(slot.height for slot in row)))
    fit = min(1, (available - (len(sized) - 1) * ROW_GAP) / sum(item[2] for item in sized))
    return [(row, scale * fit, height * fit) for row, scale, height in sized]


def place(sized):
    top = A4[1] - MARGIN - TITLE_SPACE
    for row_number, (row, scale, height) in enumerate(sized, 1):
        left = MARGIN
        for column, slot in enumerate(row, 1):
            yield row_number, column, slot, left, top, scale
            left += LETTER_GUTTER + slot.width * scale + COLUMN_GAP
        top -= height + ROW_GAP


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
    drawing.setFont(TEXT_FONT, size)
    start = y + height / 2 + (len(lines) - 1) * size * 0.65
    for number, line in enumerate(lines):
        drawing.drawCentredString(x + width / 2, start - number * size * 1.3, line)


def assemble(figure, curated, slots, directory):
    labels_pdf = io.BytesIO()
    drawing = canvas.Canvas(labels_pdf, pagesize=A4, invariant=1)
    drawing.setFont(TITLE_FONT, TITLE_SIZE)
    drawing.drawString(MARGIN, A4[1] - MARGIN - TITLE_SIZE, f"Figure {figure}")
    writer = PdfWriter()
    writer.add_metadata({"/Title": f"Figure {figure}"})
    sheet = writer.add_blank_page(*A4)
    placements = []
    for row, column, slot, left, top, scale in place(fit_page(pack_rows(curated, slots))):
        x = left + LETTER_GUTTER
        y = top - slot.height * scale
        if slot.page is None:
            draw_placeholder(drawing, figure, slot, x, y, scale)
        else:
            box = slot.page.cropbox
            sheet.merge_transformed_page(slot.page, Transformation().translate(-float(box.left), -float(box.bottom))
                                         .scale(scale).translate(x, y))
        drawing.setFillGray(0)
        drawing.setFont(LABEL_FONT, LABEL_SIZE)
        drawing.drawString(left, top - LABEL_SIZE, slot.letter)
        placements.append((figure, slot.letter, slot.ref, row, column,
                           "panel" if slot.page is not None else "placeholder", slot.entry.get("state", ""),
                           slot.entry["title"], os.path.relpath(slot.source, OUTPUT) if slot.source else "",
                           slot.sha256 or "", x / mm, y / mm, slot.width * scale / mm, slot.height * scale / mm,
                           scale))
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
                      "scale"))
        for item in placements:
            out.writerow((*item[:10], *(f"{value:.4f}" for value in item[10:])))
    lines = ["# Full supplementary figures", "",
             "Layout proofs: each PDF is one A4 page with the vector panels from the folder above, in manuscript",
             "order with their printed letters. Any figure listed in SPLITS (none at present) is split into separate,",
             "renumbered figures; the table maps each assembled figure back to its manuscript panels. Panels that",
             "have no repository PDF are grey placeholders. Publication assembly uses the individual panels; rebuild these pages after",
             "any panel changes with", "", "```sh", "python3 scripts/reports/assemble_supplementary_figures.py",
             "```", "",
             f"[Manuscript index]({quote_rel(INDEX)}) · [Panel placement, scale and source hashes](assembly.csv)", "",
             "| Figure | Panels | Manuscript panels | Scale |", "| --- | --- | --- | --- |"]
    for figure, original, group, curated in layout:
        mine = [item for item in placements if item[0] == figure]
        letters = "".join(item[1] for item in mine)
        source = original if curated else original + (f"{group[0]}–{group[-1]}" if len(group) > 1 else group)
        lines.append(f"| [Figure {figure}](Figure{figure}.pdf) | {letters} | {source} | "
                     f"{min(item[14] for item in mine):.0%} |")
    lines.extend(["", "## Placeholders", "", "| Panel | Manuscript panel | Index state | Analysis |",
                  "| --- | --- | --- | --- |"])
    for item in placements:
        if item[5] == "placeholder":
            lines.append(f"| {item[0]}{item[1]} | {item[2].removeprefix('Fig')} | {item[6]} | {item[7]} |")
    (staging / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def quote_rel(target):
    return os.path.relpath(target, OUTPUT).replace(" ", "%20")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.parse_args()
    spec = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
    entries = {ref: entry for entry in spec["entries"] for ref in entry["refs"] if ref.startswith("Fig")}
    figures = sorted((figure for figure in spec["figures"] if figure.startswith("S")), key=lambda f: int(f[1:]))
    font_dir = Path(reportlab.__file__).parent / "fonts"
    pdfmetrics.registerFont(TTFont(LABEL_FONT, str(font_dir / "VeraBd.ttf")))
    pdfmetrics.registerFont(TTFont(TITLE_FONT, str(font_dir / "VeraBd.ttf")))
    pdfmetrics.registerFont(TTFont(TEXT_FONT, str(font_dir / "Vera.ttf")))
    manifest = read_manifest()
    try:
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
                placements.extend(assemble(figure, curated, slots, staging))
            write_index(staging, layout, placements)
            if OUTPUT.exists():
                shutil.rmtree(OUTPUT)
            staging.rename(OUTPUT)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Assembled {len(layout)} supplementary figures from {len(figures)} manuscript figures in {OUTPUT}")


if __name__ == "__main__":
    main()
