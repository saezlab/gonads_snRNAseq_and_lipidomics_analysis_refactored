#!/usr/bin/env python3
"""The Doc-figure monitor must name a figure from the document, not from a file
name, and must tell a real edit from Google's re-encoding.

No network, no Google Doc, no Dropbox and no repository PDFs: every test builds
its own document and its own pictures. Run:
    python3 tests/test_check_doc_figures.py
"""
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/maintenance"))
import check_doc_figures as monitor  # noqa: E402
import refresh_doc_figures as refresh  # noqa: E402


# --------------------------------------------------------------------------
# A document, with the suggestion machinery the live manuscript actually uses.


def run(text: str, start: int, inserted: bool = False, deleted: bool = False) -> dict:
    piece = {"startIndex": start, "endIndex": start + len(text),
             "textRun": {"content": text}}
    if inserted:
        piece["textRun"]["suggestedInsertionIds"] = ["sug.1"]
    if deleted:
        piece["textRun"]["suggestedDeletionIds"] = ["sug.1"]
    return piece


def paragraph(pieces: list[dict]) -> dict:
    return {"startIndex": pieces[0]["startIndex"],
            "endIndex": pieces[-1]["endIndex"],
            "paragraph": {"elements": pieces}}


def image_paragraph(object_id: str, start: int) -> dict:
    return {"startIndex": start, "endIndex": start + 1,
            "paragraph": {"elements": [
                {"startIndex": start, "endIndex": start + 1,
                 "inlineObjectElement": {"inlineObjectId": object_id}}]}}


def document(entries: list[tuple]) -> dict:
    """entries: (object id or None, [legend text runs]) in document order."""
    content, objects, index = [{"endIndex": 1, "sectionBreak": {}}], {}, 1
    for object_id, runs in entries:
        if object_id is not None:
            content.append(image_paragraph(object_id, index))
            index += 1
            objects[object_id] = {"inlineObjectProperties": {"embeddedObject": {
                "size": {"width": {"magnitude": 450.0, "unit": "PT"},
                         "height": {"magnitude": 500.0, "unit": "PT"}},
                "imageProperties": {
                    "contentUri": f"https://lh7.googleusercontent.com/{object_id}",
                    "cropProperties": {}},
            }}}
        pieces = []
        for text, inserted, deleted in runs:
            pieces.append(run(text, index, inserted, deleted))
            index += len(text)
        content.append(paragraph(pieces))
    return {"documentId": refresh.DOC_ID, "revisionId": "REV1",
            "suggestionsViewMode": "SUGGESTIONS_INLINE",
            "tabs": [{"documentTab": {"body": {"content": content},
                                      "inlineObjects": objects}}]}


def plain(text: str) -> list[tuple]:
    return [(text, False, False)]


# A renumbering half accepted, exactly as the manuscript read it on
# 26 December 2026: the new number is a pending insertion and the old one a
# pending deletion, so inline the paragraph reads "Figure 4Figure 3: ...".
RENUMBERED = [("Figure 4", True, False),
              ("Figure 3", False, True),
              (": Gonadal sex couples hepatocyte gene expression to lipid content\n",
               False, False)]


class Identification(unittest.TestCase):
    def test_both_legend_styles_name_their_image(self):
        doc = document([("kix.a", plain("Figure 1: a main legend\n")),
                        ("kix.b", plain("Figure S14\n"))])
        located, unidentified, _notes = monitor.locate(doc)
        self.assertEqual(sorted(located, key=refresh.fig_order), ["1", "S14"])
        self.assertEqual(located["1"]["objectId"], "kix.a")
        self.assertEqual(unidentified, [])

    def test_a_half_accepted_renumbering_reads_as_the_new_number(self):
        # Inline, this paragraph is "Figure 4Figure 3: ...". Both tools read it
        # with the suggestions accepted (refresh_doc_figures since 1 January
        # 2027); only this one also reports the renumbering.
        doc = document([("kix.a", RENUMBERED)])
        self.assertEqual(refresh.legend_figure(refresh.body(doc)[2]), "4")
        located, unidentified, notes = monitor.locate(doc)
        self.assertEqual(list(located), ["4"])
        self.assertEqual(located["4"]["objectId"], "kix.a")
        self.assertEqual(unidentified, [])
        self.assertEqual(located["4"]["signal"], "legend (suggestions accepted)")
        self.assertTrue(any("mid-renumbering" in note for note in notes))
        self.assertTrue(any("'Figure 3'" in note for note in notes))

    def test_an_image_with_no_legend_is_reported_not_guessed(self):
        doc = document([("kix.a", plain("Figure 1: a main legend\n")),
                        ("kix.orphan", plain("some prose about Figure 2.\n"))])
        located, unidentified, _notes = monitor.locate(doc)
        self.assertEqual(list(located), ["1"])
        self.assertEqual([image["objectId"] for image in unidentified],
                         ["kix.orphan"])

    def test_a_reference_in_prose_is_not_a_legend(self):
        doc = document([("kix.a", plain("Figure S1\n")),
                        (None, plain("plotted as in Figure S2B-D.\n"))])
        located, _unidentified, _notes = monitor.locate(doc)
        self.assertEqual(list(located), ["S1"])

    def test_figures_out_of_order_are_reported(self):
        doc = document([("kix.a", plain("Figure S4\n")),
                        ("kix.b", plain("Figure S2\n"))])
        _located, _unidentified, notes = monitor.locate(doc)
        self.assertTrue(any("increasing order" in note for note in notes))

    def test_two_images_for_one_figure_stop_the_run(self):
        doc = document([("kix.a", plain("Figure S4\n")),
                        ("kix.b", plain("Figure S4\n"))])
        with self.assertRaises(SystemExit):
            monitor.locate(doc)


# --------------------------------------------------------------------------
# Pictures. A figure-like page, and the kinds of change that must or must not
# register: Google's downscale must not, a dropped label must.


def page(width: int = 1700, height: int = 2200, label: bool = True,
         offset: int = 0, rows: int = 14) -> Image.Image:
    """A figure-like page: a letter sheet with the artwork inside its margins.

    The margins matter. The repository's figures are letter pages and the
    pictures in the Doc are cropped renders of them, so a test on a page with
    no margin would not exercise the crop at all.
    """
    picture = Image.new("L", (width, height), 255)
    draw = ImageDraw.Draw(picture)
    rng = np.random.default_rng(7)
    for i in range(rows):  # bars, so the page has real structure to compare
        top = 300 + i * 90
        draw.rectangle([260 + offset, top,
                        260 + offset + int(rng.integers(180, 1150)), top + 56],
                       fill=40)
    draw.line([260, 280, 260, 300 + rows * 90], fill=0, width=3)
    if label:  # the "(n = ...)" axis counts: small, local, and must be seen
        for i in range(rows):
            draw.text((90, 310 + i * 90), "(n = 12)", fill=0)
    return picture


class Comparison(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory(prefix="check_doc_figures_")
        self.cache = Path(self.folder.name)
        self.addCleanup(self.folder.cleanup)

    def save(self, name: str, picture: Image.Image) -> Path:
        path = self.cache / name
        picture.save(path)
        return path

    def google(self, name: str, picture: Image.Image) -> Path:
        """What Google does to an image on insert: cap the long side at 2048
        px and resample. Measured on the live Doc, that is the only thing
        standing between the two sides of this comparison."""
        scale = 2048 / max(picture.size)
        if scale < 1:
            picture = picture.resize(
                (round(picture.size[0] * scale), round(picture.size[1] * scale)),
                Image.BOX)
        return self.save(name, picture)

    def test_a_reencoded_copy_of_the_same_figure_is_current(self):
        reference = self.save("ref.png", page(1700, 2200))
        shown = self.google("doc.png", page(1700, 2200))
        measures = monitor.compare(shown, reference)
        state, why = monitor.verdict(measures)
        self.assertEqual(state, "CURRENT", why)
        self.assertGreater(measures["ssim_min_tile"],
                           monitor.SSIM_MIN_TILE_THRESHOLD)

    def test_dropped_axis_labels_are_seen_through_the_reencoding(self):
        # The change this tool was built for: Figure 3B losing its "(n = ...)"
        # counts. Small, local, and invisible to any byte or hash comparison.
        reference = self.save("ref.png", page(1700, 2200, label=False))
        shown = self.google("doc.png", page(1700, 2200, label=True))
        measures = monitor.compare(shown, reference)
        state, why = monitor.verdict(measures)
        self.assertEqual(state, "STALE", why)
        self.assertLess(measures["ssim_min_tile"],
                        monitor.SSIM_MIN_TILE_THRESHOLD)

    def test_a_panel_nudged_sideways_is_seen(self):
        # Figure 3D's read-out moved 8.584 pt, which at 200 dpi is 24 px.
        reference = self.save("ref.png", page(1700, 2200))
        shown = self.google("doc.png", page(1700, 2200, offset=24))
        state, why = monitor.verdict(monitor.compare(shown, reference))
        self.assertEqual(state, "STALE", why)

    def test_a_rebuilt_taller_figure_is_caught_on_shape_alone(self):
        # Taller *artwork*, not merely a taller page: the shape that is
        # compared is the artwork's, so a figure that grew six more rows is
        # the case this catches, and a bigger sheet around the same figure
        # rightly is not.
        reference = self.save("ref.png", page(rows=20))
        shown = self.google("doc.png", page(rows=14))
        state, why = monitor.verdict(monitor.compare(shown, reference))
        self.assertEqual(state, "STALE", why)
        self.assertIn("shape", why)

    def test_the_same_figure_on_a_bigger_sheet_is_not_stale(self):
        # The defect this guards against: the repository's figures are letter
        # pages and the Doc's pictures are cropped renders of them, so
        # comparing the sheets rather than the artwork called all seven main
        # figures stale with nothing changed.
        reference = self.save("ref.png", page(1700, 2700))
        shown = self.google("doc.png", page(1700, 2200))
        state, why = monitor.verdict(monitor.compare(shown, reference))
        self.assertEqual(state, "CURRENT", why)

    def test_the_thresholds_separate_the_two_regimes(self):
        # The guard on the calibration itself: whatever the numbers are moved
        # to, the floor must stay above the threshold and a real edit below it.
        reference = self.save("ref.png", page(1700, 2200))
        floor = monitor.compare(self.google("same.png", page(1700, 2200)),
                                reference)["ssim_min_tile"]
        edit = monitor.compare(self.google("edit.png", page(1700, 2200, label=False)),
                               reference)["ssim_min_tile"]
        self.assertGreater(floor, monitor.SSIM_MIN_TILE_THRESHOLD)
        self.assertLess(edit, monitor.SSIM_MIN_TILE_THRESHOLD)
        self.assertGreater(floor - edit, 0.3)

    def test_two_different_figures_are_far_apart_on_every_measure(self):
        reference = self.save("ref.png", page(1700, 2200))
        other = Image.new("L", (1700, 2200), 255)
        ImageDraw.Draw(other).ellipse([200, 400, 1500, 1800], outline=0, width=9)
        measures = monitor.compare(self.save("other.png", other), reference)
        self.assertGreaterEqual(measures["dhash_bits"],
                                monitor.DHASH_DIFFERENT_BITS)
        self.assertEqual(monitor.verdict(measures)[0], "STALE")


class Corroboration(unittest.TestCase):
    """A right legend over the wrong artwork reads perfectly and is still wrong."""

    def corroborate(self, *args):
        """corroborate() reports to the operator on stdout. These tests build a
        swapped pair and a stranger on purpose, so letting that through would
        print WRONG PICTURE and "unidentified image kix.x" in the middle of a
        passing run; it has twice been read as a live defect. Keep it, assert
        on it, and keep it off the terminal."""
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured):
            result = monitor.corroborate(*args)
        return result, captured.getvalue()

    def setUp(self):
        self.folder = tempfile.TemporaryDirectory(prefix="check_doc_corrob_")
        self.cache = Path(self.folder.name)
        self.addCleanup(self.folder.cleanup)
        self.references = {}
        for name, offset in (("1", 0), ("2", 300)):
            path = self.cache / f"ref{name}.png"
            page(1700, 2200, offset=offset).save(path)
            self.references[name] = path

    def test_the_wrong_figure_under_a_right_legend_is_caught(self):
        swapped = {"1": self.references["2"], "2": self.references["1"]}
        mismatched, said = self.corroborate(swapped, [], self.references)
        self.assertEqual(sorted(mismatched), ["1", "2"])
        self.assertEqual(said.count("WRONG PICTURE"), 2)

    def test_a_picture_that_is_none_of_them_is_not_named(self):
        # The nearest neighbour of 33 strangers is still a stranger. Without
        # this guard the Doc's superseded Figure S13 was announced as Figure
        # S21, 100 hash bits away.
        stranger = self.cache / "stranger.png"
        blank = Image.new("L", (1700, 2200), 255)
        ImageDraw.Draw(blank).ellipse([100, 100, 1600, 2100], fill=0)
        blank.save(stranger)
        mismatched, said = self.corroborate(
            {}, [{"objectId": "kix.x", "file": str(stranger)}], self.references)
        self.assertEqual(mismatched, [])
        self.assertIn("matches none of the", said)


class Dependencies(unittest.TestCase):
    def test_nothing_in_this_tool_reaches_for_dropbox(self):
        source = Path(monitor.__file__).read_text()
        body = source.split('"""', 2)[2]  # past the module docstring
        for forbidden in ("rclone", "dropbox:", "share_link", "sourceUri"):
            self.assertNotIn(forbidden, body,
                             f"{forbidden} is a Dropbox dependency and this "
                             "monitor must not have one")

    def test_the_reference_is_the_repository_pdf(self):
        self.assertTrue(str(monitor.MAIN_PDFS).endswith("full_main_figures"))
        self.assertTrue(str(monitor.SUPP_PDFS).endswith("full_supp_figures"))
        self.assertEqual(len(monitor.ALL_FIGURES), 26)
        self.assertEqual(monitor.figure_pdf("3").name, "Figure3.pdf")
        self.assertEqual(monitor.figure_pdf("S14").name, "FigureS14.pdf")

    def test_the_shape_rule_is_the_one_the_pusher_uses(self):
        # Two tools must never disagree about the same figure.
        self.assertAlmostEqual(monitor.ASPECT_TOLERANCE_PCT,
                               refresh.RATIO_TOLERANCE * 100)

    def test_the_age_of_a_stale_figure_is_read_from_git_and_nowhere_else(self):
        with mock.patch.object(monitor, "subprocess") as shell:
            monitor.last_change("3")
        command = shell.run.call_args[0][0]
        self.assertEqual(command[0], "git")
        self.assertIn("log", command)
        self.assertIn("-1", command)


if __name__ == "__main__":
    unittest.main()
