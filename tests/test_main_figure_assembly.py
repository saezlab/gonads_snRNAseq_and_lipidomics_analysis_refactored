"""The measured main-figure layout must still describe the panels the repository draws.

The six assembled pages in results/figure_panels/full_main_figures/ borrow their geometry from
FCGL_Fig1.ai ... FCGL_Fig6.ai (measured 25 December 2026) and take their content from the
repository. That only stays true while every panel keeps the page size the measurement was made
against, so these checks fail loudly when one changes instead of letting a figure drift.

No pypdf here: the page size is read from the panel's own MediaBox so the test runs anywhere.
"""

import csv
import hashlib
import json
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]
PANELS = ROOT / "results/figure_panels"
LAYOUT = PANELS / "main_figure_layout.csv"
ASSEMBLED = PANELS / "full_main_figures"
ARTBOARD = (612.0, 792.0)
PAGE_HEIGHTS = {"6": 661.0}  # Figure 6 has three rows and ends before the artboard does
TOLERANCE = 0.02
BOX = re.compile(rb"/MediaBox\s*\[\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\]")


def media_box(path):
    found = BOX.findall(path.read_bytes())
    assert found, path
    first = [float(value) for value in found[0]]
    return round(first[2] - first[0], 4), round(first[3] - first[1], 4)


@unittest.skipUnless(LAYOUT.is_file(), "the main-figure layout is not in this checkout")
class MainFigureLayoutTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with LAYOUT.open(encoding="utf-8", newline="") as stream:
            cls.rows = list(csv.DictReader(stream))
        spec = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
        cls.figures = {key: value for key, value in spec["figures"].items() if not key.startswith("S")}

    def test_covers_every_main_panel_and_connector_page_once(self):
        """One row per panel letter, plus the connector pages and any continuation page.

        A continuation row is the second page of a panel that carries one letter between two pages.
        It has no letter of its own. It is named for the row it continues, so it cannot be a panel the
        index forgot.
        """
        expected = {f"Fig{figure}{letter}" for figure, letters in self.figures.items() for letter in letters}
        expected |= {f"Fig{figure}_connectors" for figure in "134"}
        lettered = [row["reference"] for row in self.rows if row["kind"] != "panel_continuation"]
        self.assertCountEqual(lettered, expected)
        seen = [row["reference"] for row in self.rows]
        self.assertEqual(len(seen), len(set(seen)))
        for row in self.rows:
            if row["kind"] == "panel_continuation":
                with self.subTest(row["reference"]):
                    self.assertIn("_", row["reference"])
                    self.assertIn(row["reference"].split("_")[0], expected)

    def test_every_panel_goes_in_at_full_size(self):
        """Every panel goes in at 100%: the script draws it at the size it needs."""
        for row in self.rows:
            self.assertEqual(float(row["scale"]), 1.0, row["reference"])

    def test_geometry_matches_the_panel_the_repository_draws(self):
        for row in self.rows:
            with self.subTest(row["reference"]):
                width, height = media_box(PANELS / row["file"])
                self.assertAlmostEqual(width, float(row["width_pt"]), delta=TOLERANCE)
                self.assertAlmostEqual(height, float(row["height_pt"]), delta=TOLERANCE)

    def test_nothing_runs_off_the_artboard(self):
        for row in self.rows:
            with self.subTest(row["reference"]):
                left, top = float(row["left_pt"]), float(row["top_pt"])
                self.assertGreaterEqual(left, -TOLERANCE)
                self.assertGreaterEqual(top, -TOLERANCE)
                self.assertLessEqual(left + float(row["width_pt"]), ARTBOARD[0] + TOLERANCE)
                self.assertLessEqual(top + float(row["height_pt"]), PAGE_HEIGHTS.get(row["figure"], ARTBOARD[1]) + TOLERANCE)

    def test_files_are_the_checksummed_panels_and_connector_pages(self):
        digests = {}
        for ledger in ("panel_manifest.csv", "connector_manifest.csv"):
            with (PANELS / ledger).open(encoding="utf-8", newline="") as stream:
                digests.update({row["file"]: row["sha256"] for row in csv.DictReader(stream)})
        for row in self.rows:
            with self.subTest(row["reference"]):
                self.assertIn(row["file"], digests)
                self.assertEqual(hashlib.sha256((PANELS / row["file"]).read_bytes()).hexdigest(),
                                 digests[row["file"]])

    def test_letters_are_arial_bold_12_pt_at_the_measured_place(self):
        for row in self.rows:
            if row["kind"] in ("connectors", "panel_continuation"):
                self.assertEqual(row["letter"], "")
                continue
            with self.subTest(row["reference"]):
                self.assertEqual(row["letter"], row["reference"][4:])
                self.assertEqual(row["letter_font"], "Arial Bold")
                self.assertEqual(float(row["letter_size_pt"]), 12.0)
                self.assertTrue(0 <= float(row["letter_x_pt"]) <= ARTBOARD[0])
                self.assertTrue(0 <= float(row["letter_baseline_pt"]) <= ARTBOARD[1])


@unittest.skipUnless(ASSEMBLED.is_dir(), "the assembled main figures are not in this checkout")
class AssembledMainFigureTest(unittest.TestCase):
    def test_one_artboard_sized_page_per_figure(self):
        for figure in "123456":
            path = ASSEMBLED / f"Figure{figure}.pdf"
            with self.subTest(figure):
                self.assertTrue(path.is_file())
                self.assertEqual(media_box(path), (ARTBOARD[0], PAGE_HEIGHTS.get(figure, ARTBOARD[1])))

    def test_assembly_record_agrees_with_the_layout(self):
        with (ASSEMBLED / "assembly.csv").open(encoding="utf-8", newline="") as stream:
            built = {row["reference"]: row for row in csv.DictReader(stream)}
        with LAYOUT.open(encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream):
                with self.subTest(row["reference"]):
                    self.assertIn(row["reference"], built)
                    record = built[row["reference"]]
                    self.assertEqual(record["source_file"], row["file"])
                    for key in ("left_pt", "top_pt", "width_pt", "height_pt", "scale"):
                        self.assertAlmostEqual(float(record[key]), float(row[key]), delta=TOLERANCE)

    def test_both_assemblies_were_built_from_today_s_panels(self):
        """A panel promoted without rebuilding its figure leaves an old hash in assembly.csv."""
        with (PANELS / "panel_manifest.csv").open(encoding="utf-8", newline="") as stream:
            panels = {row["reference"]: row["sha256"] for row in csv.DictReader(stream)}
        built = {}
        for folder, key in (("full_main_figures", "reference"), ("full_supp_figures", "manuscript_reference")):
            with (PANELS / folder / "assembly.csv").open(encoding="utf-8", newline="") as stream:
                for row in csv.DictReader(stream):
                    if row["kind"] != "connectors":
                        self.assertNotIn(row[key], built)
                        built[row[key]] = row["source_sha256"]
        stale = sorted(key for key in set(panels) | set(built) if panels.get(key) != built.get(key))
        self.assertEqual(stale, [], "Rerun assemble_main_figures.py or assemble_supplementary_figures.py")


if __name__ == "__main__":
    unittest.main()
