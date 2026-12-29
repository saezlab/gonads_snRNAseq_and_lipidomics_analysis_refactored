#!/usr/bin/env python3
"""Assemble complete manuscript figures from checksummed panel PDFs."""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile
from urllib.parse import quote

from pypdf import PageObject, PdfReader, PdfWriter, Transformation
import reportlab
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from index_manuscript_replays import INDEX, ROOT, RUNS


ROWS = {
    "S17": ("A", "B", "CD"),
    # A and B, and C and D, are pairs of one width that stand one above the other.
    "S5": ("AC", "BD", "EFG", "H"),
    # Figure S16 packs into five rows on its own and reaches 1133.91 pt, over the 946.45 pt that
    # fits one page of the manuscript Doc. E, F and G are the three narrow panels, so putting them
    # in one row takes a whole row out; they are drawn smaller (95 and 68 mm, and G 210 pt tall)
    # so that the row scales by 0.854 rather than the 0.742 the panels at their old sizes would
    # need, which keeps their 7 pt type at 5.98 pt. The assembled page is 922.48 pt. A, B, C and D
    # are untouched and sit at 100%. See tests/test_supplementary_figure_pages.py.
    "S16": ("AB", "C", "D", "EFG"),
    # Figure S6 took the gene-agreement cloud from Figure 2 on 28 December 2026, as its new F. On
    # its own row the figure would have reached 1074.80 pt against the 946.45 pt that fits one page
    # of the manuscript Doc, so it shares E's row: E was redrawn three millimetres narrower (439 ->
    # 431 pt) and 431 + 17.01 + 126 = 574.01 pt fits the 577.98 pt text block with every panel at
    # 100%. The packer would reach these four rows on its own; they are written down so that a
    # later width change fails visibly instead of quietly moving F onto a fifth row.
    "S6": ("AB", "CD", "EF", "GH"),
    # Figure S13 took the four sex-inverted zonation genes as its new H on 29 December 2026. The packer
    # would have put it on a fourth row of its own: row 3 (E 168.2 + F 168.2 + G 196 = 566.42 pt with its
    # gaps) cannot hold a fourth panel, since four panels and three 17.01 pt gaps leave only 526.96 pt, and
    # a fourth row costs ROW_GAP plus the panel, which leaves a panel 44.7 pt tall inside the 930 pt build
    # target. So S13E rose into row 2 and S13H took its place: S13D was redrawn from 72 to 65 mm wide
    # (205.80 -> 185.95 pt), which brings C + D + E to 537.84 pt against the 543.97 pt a three-panel row
    # allows, and F + G + H to 572.22 pt against 577.98. The page falls from 872.51 to 847.70 pt, because
    # D is 24.80 pt shorter as well. Both rows clear their block by about 6 pt, so a later width change
    # fails loudly in tests/test_supplementary_figure_pages.py instead of moving a panel to a new row.
    "S13": ("AB", "CDE", "FGH"),
}
MARGIN = 14 * mm
LETTER_GUTTER = 5.5 * mm
ROW_GAP = 4.5 * mm
COLUMN_GAP = 6 * mm
LABEL_FONT = "PanelLabel"
LABEL_SIZE = 11


@dataclass(frozen=True)
class Panel:
    ref: str
    source: Path
    sha256: str
    entry: dict
    page: PageObject

    @property
    def width(self):
        return float(self.page.cropbox.width)

    @property
    def height(self):
        return float(self.page.cropbox.height)


def read_panel_records(replay, entries):
    records = {}
    with (replay / "artifacts.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            ref = row["reference"]
            if not ref.startswith("Fig") or not row["file_from_index"].endswith(".pdf"):
                continue
            if ref in records or ref not in entries:
                raise ValueError(f"Unknown or repeated panel PDF in the replay index: {ref}")
            entry = entries[ref]
            if row["producer"] != entry.get("producer") or row["sections"].split() != entry["sections"]:
                raise ValueError(f"Replay and manuscript index disagree on the producer or sections for {ref}")
            records[ref] = row
    return records


def read_panel(replay, entry, record):
    ref = record["reference"]
    source = (replay / record["file_from_index"]).resolve(strict=True)
    run = (ROOT / record["run_from_repo"]).resolve(strict=True)
    if run not in source.parents or source.name != f"Figure{ref.removeprefix('Fig')}.pdf":
        raise ValueError(f"PDF filename or run does not match {ref}: {source}")
    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != record["sha256"]:
        raise ValueError(f"Replay checksum changed for {ref}: {source}")
    reader = PdfReader(io.BytesIO(raw))
    if len(reader.pages) != 1:
        raise ValueError(f"Expected a single-page plot for {ref}: {source}")
    page = reader.pages[0]
    if page.rotation:
        page.transfer_rotation_to_content()
    panel = Panel(ref, source, digest, entry, page)
    if panel.width <= 0 or panel.height <= 0:
        raise ValueError(f"Invalid PDF crop box for {ref}: {source}")
    return panel


def place_panels(panels, rows):
    """Fit the rows within A4 while keeping each source panel's aspect ratio."""
    page_width, page_height = A4
    spans = [sum(panels[letter].width for letter in row) for row in rows]
    gaps = [len(row) * LETTER_GUTTER + (len(row) - 1) * COLUMN_GAP for row in rows]
    scales = [min(1, (page_width - 2 * MARGIN - gap) / span) for span, gap in zip(spans, gaps)]
    heights = [scale * max(panels[letter].height for letter in row) for row, scale in zip(rows, scales)]
    row_space = (len(rows) - 1) * ROW_GAP
    fit = min(1, (page_height - 2 * MARGIN - row_space) / sum(heights))
    top = (page_height + fit * sum(heights) + row_space) / 2
    for row_number, (row, span, gap, scale, height) in enumerate(zip(rows, spans, gaps, scales, heights), 1):
        scale *= fit
        left = (page_width - span * scale - gap) / 2
        for column, letter in enumerate(row, 1):
            panel = panels[letter]
            yield row_number, column, letter, panel, left, top, scale
            left += LETTER_GUTTER + panel.width * scale + COLUMN_GAP
        top -= height * fit + ROW_GAP


def assemble_figure(figure, letters, panels, output):
    rows = ROWS.get(figure, tuple(letters[i:i + 2] for i in range(0, len(letters), 2)))
    if sorted("".join(rows)) != sorted(letters):
        raise ValueError(f"Figure {figure} layout does not hold the letters {letters}")
    labels_pdf = io.BytesIO()
    labels = canvas.Canvas(labels_pdf, pagesize=A4, invariant=1, initialFontName=LABEL_FONT,
                           initialFontSize=LABEL_SIZE)
    labels.setFont(LABEL_FONT, LABEL_SIZE)
    writer = PdfWriter()
    sheet = writer.add_blank_page(*A4)
    writer.add_metadata({"/Title": f"Figure {figure}"})
    manifest = []
    for row, column, letter, panel, left, top, scale in place_panels(panels, rows):
        x = left + LETTER_GUTTER
        y = top - panel.height * scale
        box = panel.page.cropbox
        transform = (Transformation().translate(-float(box.left), -float(box.bottom))
                     .scale(scale).translate(x, y))
        sheet.merge_transformed_page(panel.page, transform)
        labels.drawString(left, top - LABEL_SIZE, letter)
        manifest.append((figure, letter, panel.ref, row, column, panel.entry["title"], panel.entry["producer"],
                         " ".join(panel.entry["sections"]), panel.source, panel.sha256,
                         x / mm, y / mm, panel.width * scale / mm, panel.height * scale / mm,
                         left / mm, (top - LABEL_SIZE) / mm))
    labels.showPage()
    labels.save()
    sheet.merge_page(PdfReader(labels_pdf).pages[0])
    sheet.compress_content_streams()
    with output.open("wb") as stream:
        writer.write(stream)
    return manifest


def write_index(staging, destination, replay, selected, missing, figures, placements):
    def link(label, target):
        return f"[{label}]({quote(os.path.relpath(target, destination))})"

    with (staging / "panel_assembly.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("figure", "printed_label", "reference", "row", "column", "analysis", "producer", "sections",
                         "source_from_assembly", "source_sha256", "x_mm", "y_mm", "width_mm", "height_mm",
                         "label_x_mm", "label_y_mm"))
        for item in placements:
            fields = (*item[:8], os.path.relpath(item[8], destination), item[9])
            writer.writerow((*fields, *(f"{value:.4f}" for value in item[10:])))

    lines = ["# Revised figure assembly", "",
             "Each assembled PDF is one A4 page with the original PDF artwork and manuscript panel letters.", "",
             link("Manuscript index", INDEX) + " · " + link("Verified replay files", replay / "README.md") +
             " · [Panel placement and source hashes](panel_assembly.csv)", "",
             "| Assembled figure | Panel order |", "| --- | --- |"]
    for figure in selected:
        filename = f"Figure{figure}.pdf"
        lines.append(f"| [Figure {figure}]({filename}) | {', '.join(figures[figure])} |")
    lines.extend(["", "## Remaining panel coverage", "", "| Figure | Missing verified panels |", "| --- | --- |"])
    for figure, letters in missing.items():
        if letters:
            lines.append(f"| {figure} | {', '.join(figure + letter for letter in letters)} |")
    (staging / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True, help="Verified replay directory containing artifacts.csv")
    parser.add_argument("--output", type=Path, required=True, help="Fresh assembly directory under results/runs")
    parser.add_argument("--figure", action="append", metavar="FIGURE", help="Figure to assemble, such as S8. Repeat for several.")
    args = parser.parse_args()
    replay, output = args.replay.resolve(), args.output.resolve()
    if RUNS.resolve() not in output.parents or output.exists():
        parser.error("--output must be a fresh directory inside results/runs")
    spec = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
    entries = {ref: entry for entry in spec["entries"] for ref in entry["refs"] if ref.startswith("Fig")}
    figures = spec["figures"]
    try:
        records = read_panel_records(replay, entries)
        missing = {figure: [letter for letter in letters if f"Fig{figure}{letter}" not in records]
                   for figure, letters in figures.items()}
        selected = args.figure or sorted((figure for figure in figures if not missing[figure]), key=lambda f: f != "S8")
        if not selected or len(set(selected)) != len(selected):
            raise ValueError("Select at least one complete figure and list each figure only once")
        for figure in selected:
            if figure not in figures:
                raise ValueError(f"Unknown manuscript figure {figure}")
            if missing[figure]:
                raise ValueError(f"Figure {figure} needs verified panels {', '.join(missing[figure])}")
        font = Path(reportlab.__file__).parent / "fonts/VeraBd.ttf"
        pdfmetrics.registerFont(TTFont(LABEL_FONT, str(font)))
        output.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".figure-assembly-", dir=output.parent) as scratch:
            staging = Path(scratch) / "ready"
            staging.mkdir()
            placements = []
            for figure in selected:
                letters = figures[figure]
                refs = {letter: f"Fig{figure}{letter}" for letter in letters}
                panels = {letter: read_panel(replay, entries[ref], records[ref]) for letter, ref in refs.items()}
                placements.extend(assemble_figure(figure, letters, panels, staging / f"Figure{figure}.pdf"))
            write_index(staging, output, replay, selected, missing, figures, placements)
            if output.exists():
                raise FileExistsError(f"Output already exists: {output}")
            staging.rename(output)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Assembled {', '.join(selected)} in {output}")


if __name__ == "__main__":
    main()
