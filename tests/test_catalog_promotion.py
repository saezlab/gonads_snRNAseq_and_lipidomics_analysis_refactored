"""Selective promotion must preserve an existing canon and its integrity checks."""

import hashlib
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/reports"))
import refresh_manuscript_catalog as catalog


class PromotionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        shelf = root / "results/figure_panels"
        (shelf / "Figure6").mkdir(parents=True)
        self.path = shelf / "Figure6/Figure6E.pdf"
        self.path.write_bytes(b"reviewed")
        self.digest = hashlib.sha256(b"reviewed").hexdigest()
        (shelf / "panel_manifest.csv").write_text(
            "reference,format,file,sha256\nFig6E,pdf,Figure6/Figure6E.pdf," + self.digest + "\n")
        mock = patch.multiple(catalog, ROOT=root, PANEL_ROOT=shelf)
        mock.start()
        self.addCleanup(mock.stop)
        self.panels = {ref: {"files": {"pdf": {"sha256": "candidate",
                       "path": f"results/figure_panels/{folder}/Figure{ref[3:]}.pdf"}}}
                       for ref, folder in [("Fig6E", "Figure6"), ("FigS10A", "FigureS10")]}

    def check(self):
        catalog.retain_reviewed_artwork(self.panels, {"FigS10A"})
        data = {"panels": self.panels}
        catalog.check_existing_shelf(data, catalog.current_shelf_files(data))

    def test_only_selected_graphics_change(self):
        self.check()
        retained = self.panels["Fig6E"]["files"]["pdf"]
        self.assertEqual(retained["sha256"], self.digest)
        self.assertEqual(retained["replay_sha256"], "candidate")
        self.assertTrue(retained["retained"])
        self.assertEqual(self.panels["FigS10A"]["files"]["pdf"]["sha256"], "candidate")

    def test_rejects_unselected_addition_and_unknown_selection(self):
        for refs in ({"Fig6E"}, {"Fig99Z"}, set()):
            with self.assertRaises(ValueError):
                catalog.retain_reviewed_artwork(self.panels, refs)

    def test_rejects_tampering(self):
        self.path.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "differs from its manifest"):
            self.check()

    def test_rejects_incomplete_replay(self):
        self.panels["Fig6E"]["files"] = {}
        with self.assertRaisesRegex(ValueError, "missing an existing"):
            self.check()


if __name__ == "__main__":
    unittest.main()
