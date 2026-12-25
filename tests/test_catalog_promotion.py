"""Selective promotion must preserve an existing canon and its integrity checks."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/reports"))
import refresh_manuscript_catalog as catalog


class PanelGapTest(unittest.TestCase):
    def test_tracked_panel_metadata(self):
        spec = json.loads(catalog.MANUSCRIPT_SPEC.read_text())
        entries = catalog.replay_entries(spec)
        paths = catalog.panel_paths(spec["figures"])
        panels, _, _ = catalog.catalog_entries(spec, entries, {}, paths)
        groups = catalog.classify_panel_gaps(panels, entries)
        grouped = [ref for refs in groups.values() for ref in refs]
        self.assertCountEqual(grouped, [r for r, p in panels.items() if p["status"] != "schematic"])

    def test_partial_and_external_are_independent_of_reason(self):
        entries = {
            "Fig1A": {"state": "output"}, "Fig1B": {"state": "schematic"},
            "Fig1C": {"state": "external", "gap_category": "external_artwork", "next_action": "Use crop"},
            "Fig1D": {"state": "external", "gap_category": "pending_experimental_data", "next_action": "Get data"},
            "Fig1E": {"state": "partial", "gap_category": "pending_experimental_data", "next_action": "Get key"},
            "Fig1F": {"state": "output"},
        }
        statuses = ["missing", "schematic", "external_handoff", "external_handoff", "missing", "ready"]
        panels = {r: {"status": status} for r, status in zip(entries, statuses)}
        self.assertEqual(catalog.classify_panel_gaps(panels, entries), {
            "missing_computational_results": ["Fig1A"], "external_artwork": ["Fig1C"],
            "pending_experimental_data": ["Fig1D", "Fig1E"]})
        self.assertEqual(panels["Fig1C"]["next_action"], "Use crop")
        for ref in ("Fig1B", "Fig1F"):
            self.assertNotIn("gap_category", panels[ref])

    def test_rejects_unclassified_or_stale_metadata(self):
        for entry in ({"state": "external"}, {"state": "partial", "gap_category": "typo", "next_action": "Check"},
                      {"state": "output", "gap_category": "external_artwork"}):
            with self.assertRaisesRegex(ValueError, "Fig1A"):
                catalog.classify_panel_gaps({"Fig1A": {"status": "missing"}}, {"Fig1A": entry})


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
                       for ref, folder in [("Fig6E", "Figure6"), ("FigS11A", "FigureS11")]}

    def check(self):
        catalog.retain_reviewed_artwork(self.panels, {"FigS11A"})
        data = {"panels": self.panels}
        catalog.check_existing_shelf(data, catalog.current_shelf_files(data))

    def test_only_selected_graphics_change(self):
        self.check()
        retained = self.panels["Fig6E"]["files"]["pdf"]
        self.assertEqual(retained["sha256"], self.digest)
        self.assertEqual(retained["replay_sha256"], "candidate")
        self.assertTrue(retained["retained"])
        self.assertEqual(self.panels["FigS11A"]["files"]["pdf"]["sha256"], "candidate")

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
