#!/usr/bin/env python3
"""The figure-refresh tools must not crop artwork or confuse one figure with another.

No network, no Google Doc and no Dropbox: every test builds its own document
and its own PNGs. Run: python3 tests/test_refresh_doc_figures.py
"""
import contextlib
import io
import json
import struct
import sys
import tempfile
import unittest
import zlib
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/maintenance"))
import refresh_doc_figures as refresh  # noqa: E402
import publish_supp_figure_pngs as publish  # noqa: E402


def png_bytes(width: int, height: int, filler: bytes = b"\x00") -> bytes:
    """The smallest honest PNG of a given size: header, one IDAT, IEND."""
    def chunk(kind: bytes, body: bytes) -> bytes:
        return (struct.pack(">I", len(body)) + kind + body
                + struct.pack(">I", zlib.crc32(kind + body) & 0xFFFFFFFF))
    raw = b"".join(b"\x00" + filler * (3 * width) for _ in range(height))
    return (b"\x89PNG\r\n\x1a\n"
            + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw))
            + chunk(b"IEND", b""))


def paragraph(text: str, start: int) -> dict:
    return {"startIndex": start, "endIndex": start + len(text),
            "paragraph": {"elements": [{"startIndex": start, "endIndex": start + len(text),
                                        "textRun": {"content": text}}]}}


def image_paragraph(object_id: str, start: int) -> dict:
    return {"startIndex": start, "endIndex": start + 1,
            "paragraph": {"elements": [{"startIndex": start, "endIndex": start + 1,
                                        "inlineObjectElement": {"inlineObjectId": object_id}}]}}


def document(entries) -> dict:
    """entries: (figure id, objectId, frame w, frame h, source png name)."""
    content, objects, index = [{"endIndex": 1, "sectionBreak": {}}], {}, 1
    for fig, oid, width, height, source in entries:
        content.append(image_paragraph(oid, index))
        index += 1
        legend = f"Figure {fig}\n" if fig.startswith("S") else f"Figure {fig}: a legend\n"
        content.append(paragraph(legend, index))
        index += len(legend)
        objects[oid] = {"inlineObjectProperties": {"embeddedObject": {
            "size": {"width": {"magnitude": width, "unit": "PT"},
                     "height": {"magnitude": height, "unit": "PT"}},
            "imageProperties": {
                "sourceUri": f"https://www.dropbox.com/scl/fi/abc/{source}?rlkey=k&raw=1",
                "contentUri": f"https://docs.google.com/{oid}",
                "cropProperties": {}},
        }}}
    return {"documentId": refresh.DOC_ID, "revisionId": "REV1",
            "suggestionsViewMode": "SUGGESTIONS_INLINE",
            "tabs": [{"documentTab": {"body": {"content": content},
                                      "inlineObjects": objects}}]}


SAMPLE = [
    ("3", "kix.main3", 451.2756, 531.0, "FCGL_Fig3.png"),
    ("S13", "kix.supp13", 450.8985, 480.87, "FigureS13.png"),
    ("S14", "kix.supp14", 450.9468, 413.81, "FigureS14.png"),
    ("S19", "kix.supp19", 450.8994, 524.9, "FigureS20.png"),  # the 25 Dec mis-stamp
]


class FigureNames(unittest.TestCase):
    def test_all_still_means_the_seven_main_figures(self):
        # Widening "all" would silently change every command already in use.
        self.assertEqual(refresh.chosen(mock.Mock(figure="all")), ["1", "2", "3", "4", "5", "6", "7"])
        self.assertEqual(refresh.chosen(mock.Mock(figure=None)), ["1", "2", "3", "4", "5", "6", "7"])

    def test_supplement_has_its_own_words(self):
        self.assertEqual(len(refresh.chosen(mock.Mock(figure="allsupp"))), 26)
        self.assertEqual(len(refresh.chosen(mock.Mock(figure="everything"))), 33)

    def test_lists_ranges_and_case(self):
        self.assertEqual(refresh.chosen(mock.Mock(figure="S4-S9")),
                         ["S4", "S5", "S6", "S7", "S8", "S9"])
        self.assertEqual(refresh.chosen(mock.Mock(figure="s14")), ["S14"])
        self.assertEqual(refresh.chosen(mock.Mock(figure="S20,3,S20")), ["3", "S20"])

    def test_nonsense_is_refused(self):
        for bad in ("S99", "0", "8", "fig3", "S9-S4", "3-S9"):
            with self.subTest(bad=bad), self.assertRaises(SystemExit):
                refresh.chosen(mock.Mock(figure=bad))

    def test_each_figure_knows_its_own_file_and_folder(self):
        self.assertEqual(refresh.png_name("3"), "FCGL_Fig3.png")
        self.assertEqual(refresh.png_name("S14"), "FigureS14.png")
        # A main figure comes from the repository's own assembly by default. James emptied the
        # top of the Figures folder on 25 December 2026, so DROPBOX_DIR itself is never a source.
        self.assertEqual(refresh.dropbox_dir("3"), f"{refresh.DROPBOX_DIR}/script_png")
        # And a supplementary figure comes out of the same folder: James folded supp_png into
        # script_png later that day, so all 32 PNGs sit together under names of their own.
        self.assertEqual(refresh.dropbox_dir("S14"), f"{refresh.DROPBOX_DIR}/script_png")

    def test_the_main_source_is_switchable_and_the_old_top_level_is_refused(self):
        for source in ("script_png", "graveyard/illustrator_png"):
            with self.subTest(source=source):
                with mock.patch.object(refresh, "_MAIN_SOURCE", source):
                    self.assertEqual(refresh.dropbox_dir("3"), f"{refresh.DROPBOX_DIR}/{source}")
                    # A supplementary figure ignores it entirely and stays in script_png,
                    # even when a main figure is being read from the archived hand exports.
                    self.assertEqual(refresh.dropbox_dir("S14"),
                                     f"{refresh.DROPBOX_DIR}/script_png")
        with mock.patch.object(refresh, "_MAIN_SOURCE", ""), self.assertRaises(SystemExit):
            refresh.dropbox_dir("3")


class Locating(unittest.TestCase):
    def test_both_legend_styles_are_found(self):
        located = refresh.locate_figures(document(SAMPLE))
        self.assertEqual(sorted(located, key=refresh.fig_order), ["3", "S13", "S14", "S19"])

    def test_a_reference_in_prose_is_not_a_legend(self):
        doc = document(SAMPLE)
        content = doc["tabs"][0]["documentTab"]["body"]["content"]
        content.append(paragraph("plotted as in Figure S1F-H.\n", 9000))
        content.append(paragraph("Figure S13\n", 9100))  # no image above it
        self.assertEqual(sorted(refresh.locate_figures(doc), key=refresh.fig_order),
                         ["3", "S13", "S14", "S19"])

    def test_a_legend_outside_the_known_range_is_reported_not_ignored(self):
        doc = document(SAMPLE)
        doc["tabs"][0]["documentTab"]["body"]["content"].append(paragraph("Figure S99\n", 9000))
        self.assertEqual(refresh.unnumbered_legends(doc), ["S99"])


class TheAspectRatioRule(unittest.TestCase):
    """replaceImage cannot rescale; a mismatched frame silently centre-crops."""

    def setUp(self):
        self.doc = document(SAMPLE)
        self.located = refresh.locate_figures(self.doc)
        self.folder = tempfile.TemporaryDirectory(prefix="refresh_doc_figures_")
        self.cache = Path(self.folder.name)
        self.addCleanup(self.folder.cleanup)

    def png(self, name, width, height):
        path = self.cache / name
        path.write_bytes(png_bytes(width, height))
        return path

    def test_a_matching_frame_is_geometry_ok(self):
        png = self.png("FigureS13.png", 1700, 1813)
        result = refresh.assess("S13", self.located["S13"], png, {"figures": {}})
        self.assertTrue(result["geometry_ok"])

    def test_a_supplementary_figure_that_grew_is_refused(self):
        # Measured 25 Dec 2026: S14 went from 1700x1560 to 1700x2121.
        png = self.png("FigureS14.png", 1700, 2121)
        result = refresh.assess("S14", self.located["S14"], png, {"figures": {}})
        self.assertFalse(result["geometry_ok"])
        self.assertLess(result["ratio_diff_pct"], -26)
        self.assertAlmostEqual(result["correct_height_pt"], 562.6224, places=3)

    def test_plan_refuses_a_mismatch_and_plans_nothing(self):
        self.png("FigureS14.png", 1700, 2121)
        args = mock.Mock(figure="S14", doc="ignored", cache=str(self.cache),
                         force=False, resize=False, out=str(self.cache / "plan.json"))
        with mock.patch.object(refresh, "load_doc", return_value=self.doc), \
             mock.patch.object(refresh, "prefetch"), \
             mock.patch.object(refresh, "read_record", return_value={"figures": {}}), \
             mock.patch.object(refresh, "dropbox_png",
                               side_effect=lambda fig, cache: cache / refresh.png_name(fig)), \
             mock.patch.object(refresh, "share_link", return_value="https://example.invalid/x"), \
             contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(refresh.cmd_plan(args), 1)
        self.assertFalse((self.cache / "plan.json").exists())

    def test_resize_never_crops_and_keeps_later_indices_true(self):
        self.png("FigureS14.png", 1700, 2121)
        self.png("FigureS13.png", 1700, 1813)
        args = mock.Mock(figure="S13,S14", doc="ignored", cache=str(self.cache),
                         force=False, resize=True, out=str(self.cache / "plan.json"))
        with mock.patch.object(refresh, "load_doc", return_value=self.doc), \
             mock.patch.object(refresh, "prefetch"), \
             mock.patch.object(refresh, "read_record", return_value={"figures": {}}), \
             mock.patch.object(refresh, "dropbox_png",
                               side_effect=lambda fig, cache: cache / refresh.png_name(fig)), \
             mock.patch.object(refresh, "share_link", return_value="https://example.invalid/x"), \
             contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(refresh.cmd_plan(args), 0)
        requests = json.loads((self.cache / "plan.json").read_text())["requests"]
        kinds = [key for request in requests for key in request]
        self.assertEqual(kinds, ["replaceImage", "deleteContentRange", "insertInlineImage"])
        delete = requests[1]["deleteContentRange"]["range"]
        insert = requests[2]["insertInlineImage"]
        # One character out, one character in: every later index still holds.
        self.assertEqual(delete["endIndex"] - delete["startIndex"], 1)
        self.assertEqual(insert["location"]["index"], delete["startIndex"])
        self.assertAlmostEqual(
            insert["objectSize"]["height"]["magnitude"], 562.6224, places=3)
        self.assertNotIn("imageReplaceMethod", json.dumps(insert))

    def test_a_wrong_source_stamp_is_caught(self):
        png = self.png("FigureS19.png", 1700, 1979)
        result = refresh.assess("S19", self.located["S19"], png, {"figures": {}})
        self.assertEqual(result["state"], "UNKNOWN")
        self.assertIn("FigureS20.png", result["detail"])
        # Found 25 Dec 2026 in the live manuscript: the frame fits S19's artwork,
        # so only the provenance stamp was wrong -- but the tool must still say so.
        self.assertTrue(result["geometry_ok"])

    def test_a_right_source_stamp_is_not_flagged(self):
        png = self.png("FCGL_Fig3.png", 2455, 2888)
        result = refresh.assess("3", self.located["3"], png, {"figures": {}})
        self.assertNotIn("inserted from", result["detail"])


class TheRecords(unittest.TestCase):
    def test_main_and_supplementary_are_kept_apart(self):
        self.assertNotEqual(refresh.RECORD, refresh.SUPP_RECORD)
        self.assertEqual(refresh.read_record(supp=True)["dropbox"], refresh.SUPP_DROPBOX_DIR)

    def test_the_supplementary_record_is_one_readable_line_per_figure(self):
        record = {"document": refresh.DOC_ID, "dropbox": refresh.SUPP_DROPBOX_DIR,
                  "figures": {f"S{n}": {"objectId": f"kix.{n}", "png": f"FigureS{n}.png"}
                              for n in range(1, 27)}}
        with tempfile.TemporaryDirectory(prefix="refresh_doc_records_") as folder:
            path = Path(folder) / "supp.json"
            with mock.patch.object(refresh, "SUPP_RECORD", path):
                refresh.write_record(record, supp=True)
                written = path.read_text()
                self.assertEqual(json.loads(written), record)
            lines = written.splitlines()
            self.assertEqual(len(lines), 26 + 6)  # 26 figures, braces and two fields
            # Figure order, not lexicographic: S9 comes before S10.
            keys = [line.strip().split('"')[1] for line in lines
                    if line.startswith('  "S')]
            self.assertEqual(keys, [f"S{n}" for n in range(1, 27)])


class TheSupplementaryExport(unittest.TestCase):
    def test_the_settings_are_the_ones_measured_from_the_hand_made_exports(self):
        # 1700 px at 200 dpi is the 612 pt page the assembler builds. Changing
        # either stops the renders matching the 26 PNGs already in Dropbox.
        self.assertEqual(publish.RENDER_DPI, 200)
        self.assertEqual(publish.RENDERER, "pdftoppm")
        self.assertEqual(612 * publish.RENDER_DPI / 72, 1700)

    def test_it_can_only_write_to_script_png(self):
        # supp_png until 25 December 2026, when James folded it into script_png. The guard in
        # cmd_publish matches this, so a mistyped constant stops the tool rather than scattering
        # PNGs through the Figures folder - or into graveyard/, where the archived artwork is.
        self.assertTrue(publish.SUPP_DROPBOX_DIR.endswith("/script_png"))
        self.assertNotIn("/panels", publish.SUPP_DROPBOX_DIR)
        self.assertNotIn("graveyard", publish.SUPP_DROPBOX_DIR)
        # The seven main figures live in that folder too now, so the names are what keeps them
        # apart: nothing here reads or writes anything but FigureS<N>.png.
        self.assertIsNone(publish.FIGURE_PNG.match("FCGL_Fig3.png"))
        self.assertEqual(publish.PNG_NAME.format(n=14), "FigureS14.png")

    def test_publish_without_yes_writes_nothing(self):
        with tempfile.TemporaryDirectory(prefix="publish_supp_") as folder:
            cache = Path(folder)
            (cache / "FigureS1.png").write_bytes(png_bytes(4, 3))
            args = mock.Mock(figure="1", cache=str(cache), force=False, yes=False)
            with mock.patch.object(publish, "figures_on_disk", return_value=[1]), \
                 mock.patch.object(publish, "render"), \
                 mock.patch.object(publish, "remote_hashes", return_value={}), \
                 mock.patch.object(publish, "local_hashes",
                                   return_value={"FigureS1.png": "deadbeef"}), \
                 mock.patch.object(publish, "subprocess") as shell, \
                 contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(publish.cmd_publish(args), 0)
            shell.run.assert_not_called()


if __name__ == "__main__":
    unittest.main()
