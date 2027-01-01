#!/usr/bin/env python3
"""Assemble the six complete main figures from the checksummed panels in results/figure_panels.

The supplementary proofs (assemble_supplementary_figures.py) pack panels into rows because no
artwork exists for them. The main figures are the other way round: they were already laid out
in FCGL_Fig1.ai ... FCGL_Fig6.ai, so nothing here is free to choose a position. The hard rule is
**the artwork's layout, the repo's numbers** — this script borrows the geometry and redraws the
content from the repository's own panel PDFs.

Every position comes from results/figure_panels/main_figure_layout.csv, measured from the six
.ai files on 25 December 2026 (their %AI3_Cropmarks artboard, their Illustrator link matrices and
the text matrices of their panel letters). Nothing is read from outside the repository at run
time, and nothing is traced or typed in by eye.

  * the page is the artboard, 612 x 792 pt; Figure 6, rebuilt in three rows, ends at 661 pt;
  * each figure draws, bottom to top, the connector page of Figures 1, 3 and 4
    (figure_connectors.R: the lines, frames, brackets and the "MALDI-MS IMAGING" heading), then
    the panel PDFs at the position and scale the artwork gives them, then the panel letters;
  * the letters are the artwork's own: Arial Bold 12 pt, black, each at the baseline and left edge
    measured from the artwork, which is NOT the supplementary convention (there the letter sits
    at the panel's left edge with its baseline 1 mm below the panel top; the artwork's letters run from
    28.8 pt left of that to 31.8 pt right of it, and from 37.7 pt above it to 24.5 pt below);
  * some panels, 2C, old 3D and 5D among them, were still drawn by hand in the artwork and are not
    links. Their scripts draw them on the exact artboard region they occupy, so this assembly
    places the repository's version of each and the page is complete without them being relinked;
  * every panel is placed at 100%, because type must print at more than 7 pt with sufficient
    white space between panels: a link at 94.9% prints 7 pt type at 6.6 pt, so scaling at
    placement is what breaks that rule. Five links were off 100% in the artwork
    (1J 99.71%, old 2I 102.42%, the gene-agreement cloud 104.17%, 2I 94.86%, 4G 96.42%; the cloud was
    old 2J then and is Figure S6F since 28 December 2026); rather than let the artwork
    scale, each of those five scripts was changed to draw its page at the slot size.
    artwork_scale is now 1 for every row, as
    scale always was, so every panel prints the type size its own script sets.

The page is the reference for what a main figure currently is. The six .ai files were archived on
25 December 2026 (scripts/maintenance/REFRESH_DOC_FIGURES.md): they are the record of the first
submission's layout and the source of the geometry, nothing more. Rebuild after any panel changes with

  python3 scripts/reports/assemble_main_figures.py

Needs pypdf and reportlab (envs/python_figure_reports.txt).
"""

import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfgen import canvas

# Importing the supplementary assembler also raises pypdf's parsing budgets, which our own panels
# trip on pypdf 6 and 7; see the comment on that block.
from assemble_supplementary_figures import PANEL_ROOT, read_manifest, register_fonts
from index_manuscript_replays import INDEX, ROOT

LAYOUT = PANEL_ROOT / "main_figure_layout.csv"
CONNECTOR_MANIFEST = PANEL_ROOT / "connector_manifest.csv"
OUTPUT = PANEL_ROOT / "full_main_figures"
FIGURES = ("1", "2", "3", "4", "5", "6")
# The artboard of all six .ai files, measured from %AI3_Cropmarks on 25 December 2026. US Letter,
# so the page is given in points.
ARTBOARD = (612.0, 792.0)
# A figure whose page ends before the artboard does, in points. Figure 6 has three rows since 1 January 2027.
PAGE_HEIGHTS = {"6": 661.0}
LETTER_SIZE = 12
# A placed panel must still be the size the artwork gave it. 0.02 pt is below a printer's dot and
# well below the 0.0001 pt the layout table is written to; anything larger means a panel's page
# size has changed and the figure would silently drift.
TOLERANCE = 0.02
FONTS = {}


def page_size(figure):
    return ARTBOARD[0], PAGE_HEIGHTS.get(figure, ARTBOARD[1])


def read_layout():
    """The measured layout, one row per connector page and per panel, grouped by figure."""
    with LAYOUT.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_figure = {figure: [] for figure in FIGURES}
    for row in rows:
        figure = row["figure"]
        if figure not in by_figure:
            raise ValueError(f"main_figure_layout.csv names a figure that is not 1-6: {figure}")
        for key in ("left_pt", "top_pt", "width_pt", "height_pt", "scale", "artwork_scale"):
            row[key] = float(row[key])
        if row["scale"] != 1:
            raise ValueError(f"{row['reference']} is placed at {row['scale']:.4%}. Every panel must be "
                             "placed at 100%, with the script drawing it "
                             "at the size it has to occupy; artwork_scale records what the .ai does.")
        by_figure[figure].append(row)
    return by_figure


def checksums():
    """sha256 of every panel and connector page, from the two ledgers the repository keeps."""
    digests = {row["file"]: row["sha256"] for row in read_manifest().values()}
    with CONNECTOR_MANIFEST.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            digests[row["file"]] = row["sha256"]
    return digests


def read_page(relative, digests):
    source = PANEL_ROOT / relative
    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if relative not in digests:
        raise ValueError(f"{relative} is in the layout but in neither panel nor connector manifest")
    if digest != digests[relative]:
        raise ValueError(f"{source} differs from its manifest checksum")
    reader = PdfReader(io.BytesIO(raw))
    if len(reader.pages) != 1:
        raise ValueError(f"Expected a single-page panel: {source}")
    page = reader.pages[0]
    if page.rotation:
        page.transfer_rotation_to_content()
    return page, digest


def check_fits(row, page):
    """The borrowed geometry still has to fit the panel the repository draws today."""
    box = page.cropbox
    drawn = (float(box.width) * row["scale"], float(box.height) * row["scale"])
    for measured, value, axis in zip((row["width_pt"], row["height_pt"]), drawn, "width height".split()):
        if abs(measured - value) > TOLERANCE:
            raise ValueError(
                f"{row['reference']}: the layout expects {measured:.4f} pt of {axis} at "
                f"{row['scale']:.4%}, the repository panel gives {value:.4f} pt. Its page size has "
                f"changed, so the figure would no longer match FCGL_Fig{row['figure']}.ai; measure "
                "the artwork again before changing the number here.")
    width, height = page_size(row["figure"])
    right, bottom = row["left_pt"] + drawn[0], row["top_pt"] + drawn[1]
    if row["left_pt"] < -TOLERANCE or row["top_pt"] < -TOLERANCE or right > width + TOLERANCE \
            or bottom > height + TOLERANCE:
        raise ValueError(f"{row['reference']} runs off the {width:.0f} x {height:.0f} pt page: "
                         f"{row['left_pt']:.2f}, {row['top_pt']:.2f} to {right:.2f}, {bottom:.2f}")


def assemble(figure, rows, digests, directory):
    """One artboard-sized page: connectors, then panels, then the panel letters on top."""
    letters_pdf = io.BytesIO()
    page_width, page_height = page_size(figure)
    # The canvas declares its initial font in every page's resources whether or not a glyph is set
    # in it, so it starts on the panel letters' face and the page carries no unembedded one.
    drawing = canvas.Canvas(letters_pdf, pagesize=(page_width, page_height), invariant=1,
                            initialFontName=FONTS["letter"], initialFontSize=LETTER_SIZE)
    writer = PdfWriter()
    writer.add_metadata({"/Title": f"Figure {figure}"})
    sheet = writer.add_blank_page(page_width, page_height)
    placements = []
    for row in sorted(rows, key=lambda item: item["kind"] != "connectors"):  # connectors underneath
        page, digest = read_page(row["file"], digests)
        check_fits(row, page)
        box = page.cropbox
        # The layout gives the top left corner; PDF counts from the bottom left.
        x = row["left_pt"]
        y = page_height - row["top_pt"] - float(box.height) * row["scale"]
        sheet.merge_transformed_page(page, Transformation()
                                     .translate(-float(box.left), -float(box.bottom))
                                     .scale(row["scale"]).translate(x, y))
        if row["letter"]:
            drawing.setFillGray(0)
            drawing.setFont(FONTS["letter"], float(row["letter_size_pt"]))
            drawing.drawString(float(row["letter_x_pt"]), page_height - float(row["letter_baseline_pt"]),
                               row["letter"])
        placements.append((figure, row["letter"], row["reference"], row["kind"], row["file"], digest,
                           row["left_pt"], row["top_pt"], float(box.width) * row["scale"],
                           float(box.height) * row["scale"], row["scale"], row["artwork_scale"],
                           row["letter_x_pt"], row["letter_baseline_pt"], row["measured_from"]))
    drawing.showPage()
    drawing.save()
    sheet.merge_page(PdfReader(letters_pdf).pages[0])
    sheet.compress_content_streams()
    # merge_transformed_page() leaves every intermediate content stream in the writer, and write()
    # serialises them all; cloning the finished document keeps only what the page tree reaches.
    # Same reason as assemble_supplementary_figures.py, measured there at 1.0 MB against 28.8 MB.
    staged = io.BytesIO()
    writer.write(staged)
    staged.seek(0)
    with (directory / f"Figure{figure}.pdf").open("wb") as stream:
        PdfWriter(clone_from=PdfReader(staged)).write(stream)
    return placements


def overlaps(placements):
    """Panels whose placed rectangles meet, now that nothing is scaled down at placement."""
    found = []
    panels = [item for item in placements if item[3] != "connectors"]
    for index, one in enumerate(panels):
        for other in panels[index + 1:]:
            if one[0] != other[0]:
                continue
            width = min(one[6] + one[8], other[6] + other[8]) - max(one[6], other[6])
            height = min(one[7] + one[9], other[7] + other[9]) - max(one[7], other[7])
            if width > TOLERANCE and height > TOLERANCE:
                found.append((one[0], one[2], other[2], width, height))
    return found


def write_index(staging, placements, spec):
    with (staging / "assembly.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(("figure", "printed_label", "reference", "kind", "source_file", "source_sha256",
                      "left_pt", "top_pt", "width_pt", "height_pt", "scale", "artwork_scale",
                      "letter_x_pt", "letter_baseline_pt", "measured_from"))
        for item in placements:
            out.writerow((*item[:6], *(f"{value:.4f}" for value in item[6:12]), *item[12:]))
    off_scale = [item for item in placements if abs(item[11] - 1) > 1e-4]
    hand = [item for item in placements if item[3] == "panel_not_yet_linked"]
    clashes = overlaps(placements)
    lines = [
        "# Full main figures", "",
        "Each PDF is one page the size of the artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai`, 612 x 792 pt (Figure 6: 612 x 661 pt),",
        "carrying the connector page of Figures 1, 3 and 4, the current checksummed panels from the folder above,",
        "and the artwork's own panel letters. Every position, scale and letter comes from",
        "[main_figure_layout.csv](../main_figure_layout.csv), measured from those six files on 25 December 2026.",
        "", "These pages are the reference for the main figures. The `.ai` files were archived on 25 December",
        "2026 and serve only as the source of the layout. Rebuild after any panel changes with", "", "```sh", "python3 scripts/reports/assemble_main_figures.py", "```", "",
        f"[Manuscript index]({quote_rel(INDEX)}) · [Panel placement, scale and source hashes](assembly.csv)", "",
        "| Figure | Panels | Connector page | Page (pt) |", "| --- | --- | --- | --- |"]
    for figure in FIGURES:
        mine = [item for item in placements if item[0] == figure]
        letters = "".join(item[1] for item in mine if item[1])
        connectors = "yes" if any(item[3] == "connectors" for item in mine) else "—"
        lines.append(f"| [Figure {figure}](Figure{figure}.pdf) | {letters} | {connectors} | "
                     f"{page_size(figure)[0]:.0f} × {page_size(figure)[1]:.0f} |")
        # Row order in the layout is merge order, and merge order is z-order: a panel whose page is
        # opaque hides whatever was merged before it. Figure 5 places 5C before 5B so that 5B's
        # connector arrows are drawn over 5C's white page rather than clipped by it. So compare the
        # set of panels, not their order; the index fixes which panels a figure has, not how they stack.
        if sorted(letters) != sorted(spec["figures"][figure]):
            raise ValueError(f"Figure {figure} assembles panels {''.join(sorted(letters))}, the "
                             f"manuscript index says {''.join(sorted(spec['figures'][figure]))}")
    lines.extend(["", "## Panels the artwork does not link yet", "",
                  "Drawn by hand in the .ai file; their scripts draw them on the artboard region they occupy, so",
                  "the assembly below is already the repository's version.", "",
                  "| Panel | Top left (pt) | Size (pt) |", "| --- | --- | --- |"])
    for item in hand:
        lines.append(f"| {item[2].removeprefix('Fig')} | {item[6]:.1f}, {item[7]:.1f} | {item[8]:.1f} × {item[9]:.1f} |")
    lines.extend(["", "## Links the artwork does not place at 100%", "",
                  "Placed here at 100%: the script has to",
                  "draw the panel at the slot size, because scaling at placement shrinks the type below 7 pt.",
                  "Until each script is changed, the panel on this page is its own size, not the artwork's.", ""]
                 + (["| Panel | Artwork scale | Panel page (pt) | Slot on the artboard (pt) |", "| --- | --- | --- | --- |"]
                    + [f"| {item[2].removeprefix('Fig')} | {item[11]:.2%} | {item[8]:.1f} × {item[9]:.1f} | "
                       f"{item[8] * item[11]:.1f} × {item[9] * item[11]:.1f} |"
                       for item in sorted(off_scale, key=lambda item: item[2])]
                    if off_scale else
                    ["None: every link is at 100% since 25 December 2026, when 1J, old 2I, the gene-agreement cloud (old 2J then,",
                     "Figure S6F now), 2I and 4G were redrawn at",
                     "their slot sizes. A row appearing here again means a panel's script no longer draws it at the size",
                     "the artwork gives it, and its type will not print at the size the script sets."]))
    lines.extend(["", "## Panels whose rectangles overlap", "",
                  "Crop boxes, not ink: a panel with a white margin can overlap its neighbour's box and still",
                  "print clear of it. Compare the list with the artwork before treating one as a collision.", ""]
                 + (["| Figure | Panels | Overlap (pt) |", "| --- | --- | --- |"]
                    + [f"| {figure} | {one.removeprefix('Fig')} and {other.removeprefix('Fig')} | "
                       f"{width:.1f} × {height:.1f} |" for figure, one, other, width, height in clashes]
                    if clashes else ["None."]))
    (staging / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return off_scale, hand, clashes


def quote_rel(target):
    return os.path.relpath(target, OUTPUT).replace(" ", "%20")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.parse_args()
    spec = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
    FONTS.update(register_fonts())
    try:
        layout = read_layout()
        # Build into a staging directory beside the output, then swap it in with two renames.
        # The old code emptied OUTPUT with rmtree() before it had anything to put back, so a run
        # that died in between — or a second run of this script racing the first — left
        # full_main_figures/ empty, or failed with Errno 39 after the other run had already
        # claimed the name. Here OUTPUT is moved aside atomically first and is put straight back
        # if the swap fails, so no failed or racing run can destroy the figures that are there.
        with tempfile.TemporaryDirectory(prefix=".full-main-", dir=PANEL_ROOT) as scratch:
            staging = Path(scratch) / "ready"
            staging.mkdir()
            digests = checksums()
            placements = []
            for figure in FIGURES:
                if not layout[figure]:
                    raise ValueError(f"main_figure_layout.csv has no rows for Figure {figure}")
                placements.extend(assemble(figure, layout[figure], digests, staging))
            off_scale, hand, clashes = write_index(staging, placements, spec)
            superseded = None
            if OUTPUT.exists():
                superseded = Path(scratch) / "superseded"
                OUTPUT.rename(superseded)
            try:
                staging.rename(OUTPUT)
            except OSError:
                if superseded is not None and not OUTPUT.exists():
                    superseded.rename(OUTPUT)
                raise
    except (OSError, ValueError) as error:
        parser.error(str(error))
    face = pdfmetrics.getFont(FONTS["letter"]).face.name
    face = face.decode("latin1") if isinstance(face, bytes) else face
    panels = [item for item in placements if item[3] != "connectors"]
    print(f"Assembled {len(FIGURES)} main figures from {len(panels)} panels and "
          f"{len(placements) - len(panels)} connector pages in {OUTPUT}")
    print(f"Panel letters in {face} {LETTER_SIZE} pt at the artwork's own positions, not the "
          f"{1 * mm:.3f} pt supplementary drop, on a {ARTBOARD[0]:.0f} x {ARTBOARD[1]:.0f} pt artboard")
    if hand:
        print("Still drawn by hand in the artwork, placed here from the repository: "
              + ", ".join(item[2].removeprefix("Fig") for item in hand))
    print("Every panel at 100%"
          + ("" if not off_scale else "; the artwork scales "
             + ", ".join(f"{item[2].removeprefix('Fig')} to {item[11]:.2%}"
                         for item in sorted(off_scale, key=lambda item: item[2]))
             + ", so each of those scripts has to draw at the slot size in the README"))
    if clashes:
        print("Panels that overlap at 100%: "
              + ", ".join(f"{one.removeprefix('Fig')}/{other.removeprefix('Fig')} by "
                          f"{width:.1f} x {height:.1f} pt" for _, one, other, width, height in clashes))


if __name__ == "__main__":
    main()
