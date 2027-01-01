#!/usr/bin/env python3
"""Compare the figures shown in the manuscript Google Doc with the repository's.

This is a MONITOR. It reads, renders and compares; it writes nothing to the
Doc, to Dropbox or to the repository, and it exits non-zero when anything is
stale, missing or unidentifiable.

WHY IT EXISTS, AND WHY IT GOES NOWHERE NEAR DROPBOX
---------------------------------------------------
``refresh_doc_figures.py`` pushes PNGs into the Doc and decides what is stale
by comparing the Dropbox PNG's SHA-256 with the one it last pushed, and by
reading the Dropbox file name out of each image's ``sourceUri``. That makes
Dropbox load-bearing for *detection*, not only for delivery: if the local
Dropbox client stalls, if a file is re-uploaded under a new share key, or if an
image was ever inserted by hand, the record stops describing the Doc.

The reference for what a figure *is* has always been the repository's own
assembled PDF, ``results/figure_panels/full_main_figures/Figure<N>.pdf`` and
``full_supp_figures/FigureS<N>.pdf``. This tool compares the Doc against those
PDFs directly. The two things it reads are the Google Docs API and the local
repository. Dropbox is not consulted, and neither is any pushed-image record.

WHAT IT READS
-------------
A Doc image's ``imageProperties.contentUri`` is a Google-hosted copy of the
picture that can be fetched over plain HTTP with no credentials. That is the
Doc-side input: the pixels Google is actually serving, not a file name, not a
provenance stamp. **It is short-lived** -- minutes, not hours -- so the Doc
must be read and the images fetched in the same run.

There are no Google credentials on this machine, so the Doc itself is read by
the Claude session's Google Docs connector and saved to a file, exactly as
``refresh_doc_figures.py`` expects:

    # read_doc(documentId=DOC_ID, suggestionsViewMode="SUGGESTIONS_INLINE")
    python3 scripts/maintenance/check_doc_figures.py check --doc DOC.json

HOW AN IMAGE IS IDENTIFIED
--------------------------
By document structure, never by a file name. Each figure's image sits in a
paragraph of its own directly above its legend, so the legend names the image:
``Figure 3: ...`` for a main figure, a bare ``Figure S14`` line for a
supplementary one.

The complication is tracked suggestions. Read in SUGGESTIONS_INLINE mode a
half-accepted renumbering reads as ``Figure 4Figure 3: Gonadal sex ...`` -- the
inserted number and the deleted one run together and no legend pattern matches
the paragraph as a whole. So each legend paragraph is resolved into two
versions from the suggestion ids on its text runs: the *accepted* text (what
the Doc will say once the suggestions are taken) and the *rejected* text (what
it says if they are thrown away). The accepted text decides the figure's
number, because that is the numbering the repository has already moved to, and
the tool says which version it used whenever the two disagree.

Document order is kept only as corroboration, and only in the weakest form:
figures must appear in increasing order. It is never used to name an image.
An image with no legend above it is reported as UNIDENTIFIED and fails the
run; it is not matched to a figure by guesswork.

Independently of the legend, every Doc image is also matched against all 33
references by picture alone (see below), so a figure inserted under the wrong
legend is caught even though its legend reads correctly.

HOW TWO PICTURES ARE COMPARED
-----------------------------
Google re-encodes and downscales every image it is given -- measured here,
PNG in and PNG out, but capped at 2048 px on the long side and resampled to
get there. Bytes, SHA-256 and any exact hash are therefore useless. What is
left must be robust to resampling and sensitive to a small, local edit: a
dropped axis label, a panel nudged a few points, a renumbered letter.

Three measures, cheap and complementary:

* **Aspect ratio.** The first and bluntest check. A wrong figure or a figure
  the repository has rebuilt taller almost always changes shape, and a frame
  that is the wrong shape is cropping or squeezing the artwork whatever the
  pixels say.
* **Difference hash**, 16x16 (256 bits). Catches a different figure outright
  and costs nothing. Useless for small edits -- it is a coarse sieve, not the
  test.
* **Tiled SSIM**, which is the one that decides. Both pictures are cropped to
  their ink, rendered to a common 768 px-wide greyscale canvas, softened just
  enough to absorb the pixel the two crop boxes disagree by, and cut into
  48 px tiles; SSIM is computed per tile. The reported statistic is the
  **worst tile**, not the mean. A resampling difference is spread thinly over
  every tile; a real edit is concentrated in one. Taking the mean would
  average a genuine change into nothing, which is precisely the failure that
  would make this tool worth less than no tool at all.

Cropping to the ink is not cosmetic. The repository's figure is a letter page
with the artwork inside its margins; the picture in the Doc was rendered by the
export chain cropped to the artwork, at its own resolution. Compared as they
stand, all seven main figures read as 3-26% the wrong shape with nothing
whatever changed. See ``artwork()``.

The thresholds below are measured, not chosen; ``calibrate`` reproduces the
measurement and prints the separation it finds.
"""

from __future__ import annotations

import argparse
import functools
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image, ImageFilter

sys.path.insert(0, str(Path(__file__).resolve().parent))
import refresh_doc_figures as refresh  # noqa: E402  (sibling module, same folder)

DOC_ID = refresh.DOC_ID
ROOT = refresh.ROOT
MAIN_PDFS = ROOT / "results" / "figure_panels" / "full_main_figures"
SUPP_PDFS = ROOT / "results" / "figure_panels" / "full_supp_figures"

# Every figure the manuscript carries: six main, twenty supplementary.
ALL_FIGURES = [str(n) for n in refresh.FIGURES] + [f"S{n}" for n in refresh.SUPP_FIGURES]

# Rendering. 200 dpi on a 612 pt page is 1700 px, which is what the export
# chain already uses, so a reference render here and a Dropbox PNG are the same
# picture at the same size and any difference between them is real.
RENDER_DPI = 200

# Comparison geometry. 768 px across is enough that 6 pt type survives as
# something SSIM can see, and small enough that 26 references and 26 Doc images
# compare in seconds.
CANVAS_WIDTH = 768
TILE = 48

# Softening applied on that canvas before SSIM, to absorb the pixel of
# disagreement between two independently found crop boxes. See grey().
ALIGNMENT_BLUR = 1.8

# --------------------------------------------------------------------------
# Thresholds. Every one of them is measured, not chosen to look reasonable, and
# `calibrate` reproduces the measurement from the live Doc and the repository's
# own commit history. The numbers below were measured on 26 December 2026,
# against the manuscript Doc as it stood that evening.
#
# Three populations, all from real material:
#
#   identical content   all 33 of the live Doc's images against the repository
#                       PDF they came from, for the 28 whose picture matches
#                       the repository's current build better than any earlier
#                       build of the same figure. Worst-tile SSIM: 0.7519 at
#                       worst (Figure 6), 1.0000 for the eleven figures small
#                       enough that Google did not downscale them at all.
#   real small edits    the two changes this tool was built to catch, compared
#                       across the same re-encoding the Doc applies: Figure 3B
#                       losing its "(n = ...)" axis counts scores 0.0289, and
#                       Figure 3C's RNA-seq read-out moving 8.584 pt scores
#                       0.2997.
#   different figures   the five figures the Doc was genuinely showing an
#                       older, differently shaped build of: -0.5115 to
#                       -0.1542, and 92 to 116 of 256 hash bits.
#
# So identical content never fell below 0.7519 and the quietest edit that
# matters never rose above 0.2997. The regimes are 0.45 apart, which is a gap
# and not a judgement call -- but it is narrower than it looks, because the two
# sides are rendered by different tools (see artwork()), and that is where
# nearly all of the 0.25 the floor gives up has gone.

# Aspect ratio of the artwork, both sides cropped to their ink. The same
# tolerance refresh_doc_figures.py refuses a swap on, deliberately -- the two
# tools must not disagree about the same figure.
ASPECT_TOLERANCE_PCT = refresh.RATIO_TOLERANCE * 100  # 0.3%

# Worst-tile SSIM. 0.20 below the worst confirmed-current figure in the live
# Doc and 0.25 above the quietest edit that must not be missed: as near the
# middle of the measured gap as makes no difference, because neither kind of
# error is cheap here. A false STALE costs one re-push of a figure that was
# already right; a missed edit costs a wrong figure in a submitted manuscript.
SSIM_MIN_TILE_THRESHOLD = 0.55

# What this cannot see, stated plainly, because a monitor trusted beyond its
# resolution is worse than no monitor.
#
#  * The two sides are rendered by different tools and aligned only to about a
#    pixel, so the picture is softened before scoring (ALIGNMENT_BLUR). A
#    change finer than that softening -- a hairline's weight, a label moved a
#    point or two -- is below the floor. The 8.584 pt move this was calibrated
#    on is 24 px at 200 dpi and is caught with room to spare; a 2 pt move is
#    not.
#  * A very small change spread evenly over the whole figure rather than
#    concentrated in one place. The worst-tile statistic is what gives this
#    tool its sensitivity to a local edit, and it is exactly what makes a
#    diffuse one invisible: measured before the render conventions were
#    reconciled, a p-value baseline shift touching 0.165% of Figure S6 scored
#    0.9024 and passed.
#
# `calibrate` re-measures all of this and prints the overlap, naming the edits
# that would be missed, rather than reporting a separation it has not got.

# Difference hash, 256 bits. Only ever used to say "that is a different
# figure": measured at most 19 bits for identical content across the two render
# conventions, and at least 92 for a figure the Doc was genuinely behind on. A
# small edit barely moves it, so it never clears a figure on its own and never
# condemns one on its own.
DHASH_DIFFERENT_BITS = 48


# --------------------------------------------------------------------------
# Identification: which figure is this image?


def _runs(element: dict) -> list[dict]:
    return element.get("paragraph", {}).get("elements", [])


def paragraph_variants(element: dict) -> tuple[str, str]:
    """(accepted, rejected) text of a paragraph read in SUGGESTIONS_INLINE mode.

    A text run carries ``suggestedInsertionIds`` if it is a pending insertion
    and ``suggestedDeletionIds`` if it is a pending deletion. Inline, both are
    present in the content, which is why a half-done renumbering reads as
    "Figure 4Figure 3:". Accepting keeps the insertions and drops the
    deletions; rejecting does the opposite.
    """
    accepted, rejected = [], []
    for piece in _runs(element):
        run = piece.get("textRun")
        if not run:
            continue
        text = run.get("content", "")
        inserted = bool(run.get("suggestedInsertionIds"))
        deleted = bool(run.get("suggestedDeletionIds"))
        if not deleted:
            accepted.append(text)
        if not inserted:
            rejected.append(text)
    return "".join(accepted), "".join(rejected)


def legend_figure(text: str) -> str | None:
    """The figure id this paragraph text is the legend of, or None."""
    match = refresh.LEGEND.match(text)
    if match:
        return match.group(1) if int(match.group(1)) in refresh.FIGURES else None
    match = refresh.SUPP_LEGEND.match(text.strip())
    if match:
        number = int(match.group(1))
        return f"S{number}" if number in refresh.SUPP_FIGURES else None
    return None


def locate(doc: dict) -> tuple[dict[str, dict], list[dict], list[str]]:
    """Map figure id -> its image. Returns (located, unidentified, notes).

    ``unidentified`` is every inline image this could not name. It is returned
    rather than silently dropped: an image nobody can name is a defect, and the
    run fails on it.
    """
    content = refresh.body(doc)
    images = refresh.all_images(doc)
    by_id = {image["objectId"]: image for image in images}
    located: dict[str, dict] = {}
    claimed: set[str] = set()
    notes: list[str] = []

    for i, element in enumerate(content):
        if i == 0:
            continue
        accepted, rejected = paragraph_variants(element)
        figure = legend_figure(accepted)
        signal = "legend (suggestions accepted)"
        if figure is None and accepted.strip():
            figure = legend_figure(rejected)
            signal = "legend (suggestions rejected)"
        # A legend whose whole text is a pending deletion belongs to a figure
        # that is leaving the Doc, and its number may already be another's.
        if figure is None:
            continue
        other = legend_figure(rejected if signal.endswith("accepted)") else accepted)
        if other is not None and other != figure:
            notes.append(
                f"Figure {figure}: its legend is mid-renumbering -- it reads "
                f"'Figure {other}' with the suggestions rejected. Read as "
                f"Figure {figure}, the number the repository has moved to."
            )

        # The image sits above the legend, usually immediately, sometimes with
        # a blank paragraph between. Walk up past empty paragraphs only.
        above, pictures = None, []
        for j in range(i - 1, max(i - 5, -1), -1):
            above = content[j]
            pictures = [p for p in _runs(above) if "inlineObjectElement" in p]
            if pictures or "".join(paragraph_variants(above)).strip():
                break
        if len(pictures) != 1 or "".join(paragraph_variants(above)).strip():
            continue  # not an image-only paragraph; this legend has no picture
        oid = pictures[0]["inlineObjectElement"]["inlineObjectId"]
        if figure in located:
            sys.exit(
                f"Figure {figure} has more than one image-above-legend in the "
                "document; refusing to guess which one is the figure."
            )
        image = dict(by_id[oid])
        image["legend"] = accepted.strip()[:90]
        image["signal"] = signal
        image["order"] = len(located)
        located[figure] = image
        claimed.add(oid)

    # An image that is itself a pending deletion is leaving with its legend.
    leaving = {
        piece["inlineObjectElement"]["inlineObjectId"]
        for element in content for piece in _runs(element)
        if piece.get("inlineObjectElement", {}).get("suggestedDeletionIds")
    }
    unidentified = [image for image in images
                    if image["objectId"] not in claimed | leaving]

    # Document order, as corroboration only: figures must run in increasing
    # order down the page. Never used to name an image.
    seen = sorted(located, key=lambda f: located[f]["order"])
    if seen != sorted(seen, key=refresh.fig_order):
        notes.append(
            "figures do not run in increasing order down the document: "
            + ", ".join(seen)
        )
    return located, unidentified, notes


# --------------------------------------------------------------------------
# Pictures


def render_reference(figure: str, cache: Path) -> Path:
    """Render the repository's assembled PDF for this figure to a PNG."""
    pdf = figure_pdf(figure)
    if not pdf.exists():
        sys.exit(f"the repository has no assembled PDF for Figure {figure} ({pdf})")
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"ref_{figure}.png"
    if out.exists() and out.stat().st_mtime >= pdf.stat().st_mtime:
        return out
    subprocess.run(
        ["pdftoppm", "-r", str(RENDER_DPI), "-png", "-singlefile",
         str(pdf), str(out.with_suffix(""))],
        check=True, capture_output=True, timeout=600,
    )
    return out


def figure_pdf(figure: str) -> Path:
    return (SUPP_PDFS / f"FigureS{figure[1:]}.pdf") if refresh.is_supp(figure) \
        else (MAIN_PDFS / f"Figure{figure}.pdf")


def last_change(figure: str) -> tuple[str, str]:
    """When the repository last rebuilt this figure, and why."""
    done = subprocess.run(
        ["git", "log", "-1", "--format=%cI%x09%s", "--", str(figure_pdf(figure))],
        cwd=ROOT, capture_output=True, text=True, timeout=60,
    )
    line = done.stdout.strip()
    if done.returncode != 0 or "\t" not in line:
        return "", ""
    when, _, subject = line.partition("\t")
    return when, subject


def fetch_doc_image(image: dict, cache: Path) -> Path:
    """Fetch the Google-hosted copy of a Doc image. No Dropbox, no credentials."""
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"doc_{image['objectId']}.png"
    uri = image.get("contentUri")
    if not uri:
        sys.exit(f"{image['objectId']} has no contentUri; re-read the document")
    try:
        with urllib.request.urlopen(uri, timeout=120) as response:
            out.write_bytes(response.read())
    except urllib.error.HTTPError as error:
        sys.exit(
            f"could not fetch {image['objectId']} from Google ({error}).\n"
            "  contentUri is short-lived: re-read the Doc and run this again "
            "straight away."
        )
    return out


# Anything this dark counts as ink when the white border is trimmed off.
# Generous on purpose: a faint grey panel background must hold the crop, and
# the Doc's copy has been resampled, so its outermost ink pixels are lighter
# than the reference's.
INK_BELOW = 250


@functools.lru_cache(maxsize=128)
def artwork(path: str) -> np.ndarray:
    """The picture with its white border removed: greyscale, uint8.

    **Why every comparison starts here.** The two sides are rendered by
    different tools with different conventions. The repository's assembled
    figure is a 612 x 792 pt letter page with the artwork sitting inside its
    margins; the picture in the Doc was rendered by the export chain cropped to
    the artwork, at its own resolution. Measured 26 December 2026: the
    repository's Figure 1 page is 1700 x 2200 px, the picture the Doc shows is
    1638 x 2048 -- 3.5% apart in proportion, and nothing about the figure had
    changed. Comparing them as they stand measures the margin, not the figure,
    and calls all seven main figures stale.

    Cropping both to their ink makes the comparison independent of how either
    side was rendered, which is the whole point of a monitor that does not
    depend on the chain it monitors. With it, the same seven main figures agree
    to better than 0.05% and the only disagreements left are real.
    """
    with Image.open(path) as handle:
        picture = np.asarray(handle.convert("L"))
    ink = picture < INK_BELOW
    rows = np.where(ink.any(axis=1))[0]
    columns = np.where(ink.any(axis=0))[0]
    if not len(rows) or not len(columns):
        return picture  # a blank page: nothing to crop to
    return picture[rows[0]:rows[-1] + 1, columns[0]:columns[-1] + 1]


def grey(path: Path, width: int, height: int) -> np.ndarray:
    """One picture on the common canvas: greyscale, 0..1, float32, softened.

    The softening is what makes cropping to the ink safe. The two crop boxes
    are found independently, at different resolutions, on edges Google has
    already resampled, so they can disagree by a pixel; once both pictures are
    scaled to the same canvas that becomes a sub-pixel offset, and six-point
    type shifted half a pixel wrecks per-tile SSIM even though nothing in the
    figure changed. A Gaussian of 1.8 px on a 768 px canvas absorbs that and
    leaves everything that matters: measured, it lifts the identical-content
    floor from 0.52 to 0.75 and moves the quietest edit that must be caught
    from 0.18 only to 0.30.
    """
    picture = Image.fromarray(artwork(str(path))).resize(
        (width, height), Image.LANCZOS)
    if ALIGNMENT_BLUR:
        picture = picture.filter(ImageFilter.GaussianBlur(ALIGNMENT_BLUR))
    return np.asarray(picture, dtype=np.float32) / 255.0


def canvas_for(path: Path) -> tuple[int, int]:
    pixel_height, pixel_width = artwork(str(path)).shape
    height = max(TILE, int(round(CANVAS_WIDTH * pixel_height / pixel_width)))
    return CANVAS_WIDTH, height


def aspect(path: Path) -> float:
    pixel_height, pixel_width = artwork(str(path)).shape
    return pixel_width / pixel_height


def dhash(path: Path, size: int = 16) -> int:
    """Difference hash: size*size bits of "is this pixel brighter than its right
    neighbour", on an aspect-ignoring thumbnail. Survives any resampling."""
    small = np.asarray(
        Image.fromarray(artwork(str(path))).resize((size + 1, size), Image.LANCZOS),
        dtype=np.int16,
    )
    bits = (small[:, 1:] > small[:, :-1]).ravel()
    value = 0
    for bit in bits:
        value = (value << 1) | int(bit)
    return value


def hamming(left: int, right: int) -> int:
    return bin(left ^ right).count("1")


def ssim_tiles(a: np.ndarray, b: np.ndarray, tile: int = TILE) -> tuple[float, float]:
    """(mean, worst) SSIM over a grid of tiles. The worst tile is the statistic
    that matters: a local edit lives in one tile, resampling noise in all."""
    c1, c2 = 0.01 ** 2, 0.03 ** 2
    rows, cols = a.shape[0] // tile, a.shape[1] // tile
    if rows == 0 or cols == 0:
        rows, cols, tile = 1, 1, min(a.shape)
    scores = []
    for r in range(rows):
        for c in range(cols):
            x = a[r * tile:(r + 1) * tile, c * tile:(c + 1) * tile].ravel()
            y = b[r * tile:(r + 1) * tile, c * tile:(c + 1) * tile].ravel()
            mx, my = x.mean(), y.mean()
            vx, vy = x.var(), y.var()
            cov = ((x - mx) * (y - my)).mean()
            scores.append(
                ((2 * mx * my + c1) * (2 * cov + c2))
                / ((mx * mx + my * my + c1) * (vx + vy + c2))
            )
    scores = np.asarray(scores, dtype=np.float64)
    return float(scores.mean()), float(scores.min())


def compare(doc_png: Path, ref_png: Path) -> dict:
    """Every measure, for one Doc image against one reference."""
    doc_aspect, ref_aspect = aspect(doc_png), aspect(ref_png)
    width, height = canvas_for(ref_png)
    mean, worst = ssim_tiles(grey(doc_png, width, height), grey(ref_png, width, height))
    return {
        "doc_aspect": doc_aspect,
        "ref_aspect": ref_aspect,
        "aspect_pct": (doc_aspect - ref_aspect) / ref_aspect * 100,
        "dhash_bits": hamming(dhash(doc_png), dhash(ref_png)),
        "ssim_mean": mean,
        "ssim_min_tile": worst,
    }


def verdict(measures: dict) -> tuple[str, str]:
    """CURRENT or STALE, and why."""
    if abs(measures["aspect_pct"]) > ASPECT_TOLERANCE_PCT:
        return "STALE", (
            f"shape: the Doc's picture is {measures['aspect_pct']:+.2f}% off the "
            f"repository figure's proportions ({measures['doc_aspect']:.4f} vs "
            f"{measures['ref_aspect']:.4f}), so it is a different or rebuilt figure"
        )
    if measures["dhash_bits"] >= DHASH_DIFFERENT_BITS:
        return "STALE", (
            f"a different picture: {measures['dhash_bits']}/256 difference-hash "
            f"bits apart (worst tile SSIM {measures['ssim_min_tile']:.3f})"
        )
    if measures["ssim_min_tile"] < SSIM_MIN_TILE_THRESHOLD:
        return "STALE", (
            f"a local change: worst tile SSIM {measures['ssim_min_tile']:.3f} "
            f"(mean {measures['ssim_mean']:.3f}, {measures['dhash_bits']}/256 "
            f"hash bits) -- same figure, edited since it was pushed"
        )
    return "CURRENT", (
        f"matches the repository's PDF (worst tile SSIM "
        f"{measures['ssim_min_tile']:.3f}, {measures['dhash_bits']}/256 hash bits)"
    )


# --------------------------------------------------------------------------
# Commands


def load(path: str) -> dict:
    return refresh.load_doc(Path(path))


def gather(doc: dict, cache: Path, figures: list[str]) -> tuple[dict, dict, list, list]:
    located, unidentified, notes = locate(doc)
    doc_pngs = {
        figure: fetch_doc_image(image, cache)
        for figure, image in located.items() if figure in figures
    }
    for image in unidentified:
        image["file"] = fetch_doc_image(image, cache)
    return located, doc_pngs, unidentified, notes


def cmd_check(args) -> int:
    doc = load(args.doc)
    cache = Path(args.cache)
    figures = ALL_FIGURES
    print(f"Doc {DOC_ID}, revision {doc['revisionId'][:28]}...")
    located, doc_pngs, unidentified, notes = gather(doc, cache, figures)
    print(f"{len(refresh.all_images(doc))} inline images; "
          f"{len(located)} named by their legend, {len(unidentified)} unidentified")
    for note in notes:
        print(f"  NOTE: {note}")
    print()

    references = {figure: render_reference(figure, cache) for figure in figures}
    width = max(len(f) for f in figures)
    stale, missing = [], []

    for figure in figures:
        label = f"Figure {figure:<{width}}"
        if figure not in located:
            print(f"{label}  MISSING    no image above a 'Figure {figure}' legend "
                  "in the document")
            missing.append(figure)
            continue
        measures = compare(doc_pngs[figure], references[figure])
        state, why = verdict(measures)
        print(f"{label}  {state:<9}  {why}")
        if state != "CURRENT":
            # Say when the repository last moved this figure. A figure that
            # went stale minutes ago is somebody's push still in flight; one
            # that has been stale for days is a defect. The tool reports the
            # fact and leaves that reading to whoever runs it.
            when, subject = last_change(figure)
            if when:
                print(f"{' ' * len(label)}  repository PDF last changed {when}: "
                      f"{subject}")
            stale.append(figure)

    # Independent corroboration: match every Doc image to the reference it
    # actually looks like, so a right-looking legend over a wrong picture is
    # still caught, and so an unidentified image can at least be named.
    print()
    mismatched = corroborate(doc_pngs, unidentified, references)

    if unidentified:
        print()
        print(f"UNIDENTIFIED: {len(unidentified)} inline image(s) with no figure "
              "legend beneath them. This tool does not guess.")
        for image in unidentified:
            print(f"  {image['objectId']} at index {image['startIndex']}, "
                  f"{image['width']:.1f} x {image['height']:.1f} pt")

    print()
    if not stale and not missing and not unidentified and not mismatched:
        print(f"All {len(figures)} figures in the Doc match the repository's "
              "assembled PDFs.")
        return 0
    if missing:
        print(f"MISSING ({len(missing)}): {', '.join(missing)}")
    if stale:
        print(f"STALE ({len(stale)}): {', '.join(stale)}")
    if mismatched:
        print(f"WRONG PICTURE ({len(mismatched)}): {', '.join(mismatched)}")
    if unidentified:
        print(f"UNIDENTIFIED ({len(unidentified)}) inline images")
    print("\nRefresh with scripts/maintenance/refresh_doc_figures.py.")
    return 1


# A picture only "looks like" a reference when it is in the identical-content
# regime: measured, at most 19 of 256 hash bits for the same figure and at
# least 92 for two different ones. Rounded up to 32 for headroom, and the shape
# must agree too. Without this guard the nearest-neighbour search always names
# something -- the Doc's superseded Figure S13 came out 100 bits from Figure
# S21, which is not a resemblance, only the least unlike of 33 strangers.
RESEMBLANCE_BITS = 32
RESEMBLANCE_ASPECT_PCT = 0.5


def corroborate(doc_pngs, unidentified, references) -> list[str]:
    """Name every Doc image by picture alone and say where that disagrees.

    This is the check the legend cannot do: a figure inserted under the right
    legend but showing the wrong artwork reads perfectly in the document and
    is wrong on the page. It is deliberately independent of the legend.
    """
    candidates = {figure: (aspect(path), dhash(path))
                  for figure, path in references.items()}
    mismatched = []

    def best(path: Path) -> tuple[str, int] | None:
        """The reference this picture actually is, or None if it is none of them."""
        own_aspect, own_hash = aspect(path), dhash(path)
        scored = sorted(
            candidates.items(),
            key=lambda item: (hamming(own_hash, item[1][1]),
                              abs(own_aspect - item[1][0])),
        )
        figure, (ref_aspect, ref_hash) = scored[0]
        bits = hamming(own_hash, ref_hash)
        shape_pct = abs(own_aspect - ref_aspect) / ref_aspect * 100
        if bits > RESEMBLANCE_BITS or shape_pct > RESEMBLANCE_ASPECT_PCT:
            return None
        return figure, bits

    for figure, path in sorted(doc_pngs.items(), key=lambda kv: refresh.fig_order(kv[0])):
        match = best(path)
        if match and match[0] != figure:
            print(f"WRONG PICTURE: the image under the Figure {figure} legend "
                  f"is the repository's Figure {match[0]} "
                  f"({match[1]}/256 hash bits)")
            mismatched.append(figure)
    for image in unidentified:
        match = best(Path(image["file"]))
        if match:
            print(f"unidentified image {image['objectId']} is the repository's "
                  f"Figure {match[0]} ({match[1]}/256 hash bits) -- a lead for "
                  "whoever fixes its legend, not an identification")
        else:
            print(f"unidentified image {image['objectId']} matches none of the "
                  "33 repository figures")
    if not mismatched and not unidentified:
        print("every named image also looks like the figure its legend names")
    return mismatched


def history_renders(figure: str, cache: Path, depth: int) -> list[tuple[str, Path]]:
    """Every distinct rendered version of this figure in the last `depth`
    commits that touched it, newest first.

    Distinct *rendered* versions, not distinct files: a rebuild on a different
    pypdf writes different bytes for the same page, and counting those as
    edits would put identical content in the edited population and destroy the
    calibration. Measured here, 34 of 164 consecutive committed versions were
    byte-different and pixel-identical.
    """
    path = str(figure_pdf(figure).relative_to(ROOT))
    commits = subprocess.run(
        ["git", "log", f"-{depth}", "--format=%h", "--", path],
        cwd=ROOT, capture_output=True, text=True, timeout=120,
    ).stdout.split()
    out, seen_blob, seen_pixels = [], set(), set()
    folder = cache / "history"
    folder.mkdir(parents=True, exist_ok=True)
    for commit in commits:
        found = subprocess.run(
            ["git", "rev-parse", "--verify", "--quiet", f"{commit}:{path}"],
            cwd=ROOT, capture_output=True, text=True, timeout=60,
        )
        blob = found.stdout.strip()
        # A commit that deleted or renamed the figure has no blob at this path
        # -- the renumbering of 25 December 2026 is one. git rev-parse echoes
        # the argument back when it cannot resolve it, so check the shape too.
        if found.returncode != 0 or len(blob) != 40 or blob in seen_blob:
            continue
        seen_blob.add(blob)
        png = folder / f"{figure}_{blob[:10]}.png"
        if not png.exists():
            pdf = folder / f"{figure}_{blob[:10]}.pdf"
            pdf.write_bytes(subprocess.run(
                ["git", "cat-file", "blob", blob],
                cwd=ROOT, capture_output=True, timeout=120).stdout)
            subprocess.run(
                ["pdftoppm", "-r", str(RENDER_DPI), "-png", "-singlefile",
                 str(pdf), str(png.with_suffix(""))],
                check=True, capture_output=True, timeout=600)
            pdf.unlink()
        with Image.open(png) as handle:
            fingerprint = (handle.size,
                           hash(handle.convert("L").tobytes()))
        if fingerprint in seen_pixels:
            continue
        seen_pixels.add(fingerprint)
        out.append((commit, png))
    return out


def cmd_calibrate(args) -> int:
    """Measure the noise floor and the separation rather than assuming them.

    Four populations, all from real material and none of it invented:

    * **the live Doc, figures that are current** -- every Doc image whose
      picture matches the repository's current build better than any earlier
      build. This is the true noise floor: identical content that has been
      through Google's own downscaler, which is not the same filter as any
      local one and is measurably harsher.
    * **round trip** -- each reference against itself after a simulated
      insert (long side capped at 2048 px). Kept because it needs no Doc, but
      it is the optimistic floor; trust the live one.
    * **real small edits** -- consecutive committed versions of the same
      figure, rendered, keeping only the pairs whose pixels differ.
    * **different figures** -- every pair of different figures of similar
      shape, which is where a wrong-figure error would hide.

    A threshold is only usable if the floor and the edited population
    separate. If they do not, this says so rather than printing a number that
    looks reasonable.
    """
    cache = Path(args.cache)
    figures = ALL_FIGURES
    # The Doc's images come down first, before any rendering: contentUri
    # expires in minutes and the history renders take longer than that.
    doc_pngs: dict[str, Path] = {}
    if args.doc:
        _located, doc_pngs, _unidentified, _notes = gather(load(args.doc), cache, figures)
    references = {figure: render_reference(figure, cache) for figure in figures}

    round_trip = cache / "roundtrip"
    round_trip.mkdir(parents=True, exist_ok=True)
    identical = []
    for figure, path in references.items():
        copy = round_trip / f"{figure}.png"
        with Image.open(path) as handle:
            scale = 2048 / max(handle.size)
            if scale < 1:
                size = (max(1, int(round(handle.size[0] * scale))),
                        max(1, int(round(handle.size[1] * scale))))
                handle.resize(size, Image.LANCZOS).save(copy)
            else:
                handle.save(copy)
        identical.append((figure, compare(copy, path)))

    different = []
    for figure, path in references.items():
        for other, other_path in references.items():
            if other >= figure:
                continue
            if abs(aspect(path) - aspect(other_path)) / aspect(other_path) > 0.02:
                continue  # a different shape is decided already; measure the hard cases
            different.append((f"{figure} vs {other}", compare(path, other_path)))

    edited = []
    for figure in figures:
        versions = history_renders(figure, cache, args.depth)
        for (newer, new_png), (older, old_png) in zip(versions, versions[1:]):
            measures = compare(old_png, new_png)
            if abs(measures["aspect_pct"]) > ASPECT_TOLERANCE_PCT:
                continue  # caught on shape alone; not what the SSIM threshold is for
            if measures["dhash_bits"] >= DHASH_DIFFERENT_BITS:
                # Not an edit: a renumbering moved different artwork into this
                # file name. Counting it as an edit would flatter the
                # calibration with a pair that is trivially far apart.
                continue
            edited.append((f"Figure {figure} {older}->{newer}", measures))

    live, live_current = [], []
    if doc_pngs:
        for figure, path in doc_pngs.items():
            measures = compare(path, references[figure])
            live.append((f"Figure {figure}", measures))
            # "Current" is decided independently of any threshold: the Doc's
            # picture must match the current build better than every earlier
            # build of the same figure. Only then is its score noise.
            if abs(measures["aspect_pct"]) > ASPECT_TOLERANCE_PCT:
                continue
            rivals = [compare(path, old)["ssim_min_tile"]
                      for _commit, old in history_renders(figure, cache, args.depth)[1:]]
            if not rivals or measures["ssim_min_tile"] > max(rivals) + 0.2:
                live_current.append((f"Figure {figure}", measures))

    def report(name: str, rows: list, worst_first: bool = True) -> None:
        if not rows:
            print(f"{name}: nothing measured\n")
            return
        worst = np.array([row[1]["ssim_min_tile"] for row in rows])
        bits = np.array([row[1]["dhash_bits"] for row in rows])
        print(f"{name} (n = {len(rows)})")
        print(f"  worst-tile SSIM: min {worst.min():.4f}  median "
              f"{np.median(worst):.4f}  max {worst.max():.4f}")
        print(f"  dhash bits/256 : min {bits.min()}  median "
              f"{np.median(bits):.0f}  max {bits.max()}")
        order = np.argsort(worst if worst_first else -worst)
        for index in order[:6]:
            print(f"    {rows[index][0]}: SSIM {worst[index]:.4f}, "
                  f"{bits[index]}/256 bits")
        print()

    print("CALIBRATION\n")
    report("the live Doc, figures independently confirmed current", live_current)
    report("identical content, simulated insert (optimistic floor)", identical)
    report("same figure, consecutive builds, real edits", edited, worst_first=False)
    report("different figures of similar shape", different, worst_first=False)
    if live:
        report("the live Doc, every located figure", live)

    floor_rows = live_current or identical
    floor_name = ("the live Doc's current figures" if live_current
                  else "the simulated insert (no --doc given)")
    floor = min(row[1]["ssim_min_tile"] for row in floor_rows)
    print(f"noise floor, from {floor_name}: {floor:.4f}")
    if not edited:
        print("no real edits found in the history searched; raise --depth.")
        return 0
    ceiling = max(row[1]["ssim_min_tile"] for row in edited)
    print(f"loudest real edit                 : {ceiling:.4f}")
    if ceiling >= floor:
        over = [row for row in edited if row[1]["ssim_min_tile"] >= floor]
        print(f"\nTHE TWO POPULATIONS OVERLAP: {len(over)} of {len(edited)} real "
              "edits score at or above the noise floor, so no worst-tile SSIM "
              "threshold separates them cleanly on this material. The "
              f"threshold in force ({SSIM_MIN_TILE_THRESHOLD}) still catches "
              f"{sum(1 for row in edited if row[1]['ssim_min_tile'] < SSIM_MIN_TILE_THRESHOLD)}"
              f" of {len(edited)}; the rest are below what this measurement can "
              "see. Do not read a clean separation into it.")
        print("  loudest edits that would be missed:")
        for row in sorted(over, key=lambda r: -r[1]["ssim_min_tile"])[:6]:
            print(f"    {row[0]}: SSIM {row[1]['ssim_min_tile']:.4f}")
        return 0
    print(f"separation                        : {floor - ceiling:.4f}; any "
          f"threshold in ({ceiling:.4f}, {floor:.4f}) works. "
          f"In force: {SSIM_MIN_TILE_THRESHOLD}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    sub = parser.add_subparsers(dest="command", required=True)
    cache_default = str(Path.home() / ".cache" / "fcgl_doc_figure_check")

    p = sub.add_parser("check", help="compare the Doc's figures with the "
                                     "repository's; writes nothing")
    p.add_argument("--doc", required=True,
                   help="read_doc JSON, SUGGESTIONS_INLINE, read in this session: "
                        "contentUri is short-lived")
    p.add_argument("--cache", default=cache_default)
    p.set_defaults(func=cmd_check)

    p = sub.add_parser("calibrate", help="measure the noise floor and the "
                                         "separation the thresholds rest on")
    p.add_argument("--doc", help="optional read_doc JSON. Without it the noise "
                                 "floor is the simulated one, which is "
                                 "optimistic; with it, the floor is measured "
                                 "on Google's own downscaler")
    p.add_argument("--depth", type=int, default=12,
                   help="how many commits of each figure's history to render "
                        "for the real-edit population")
    p.add_argument("--cache", default=cache_default)
    p.set_defaults(func=cmd_calibrate)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
