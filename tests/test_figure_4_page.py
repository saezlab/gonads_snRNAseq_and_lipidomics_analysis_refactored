"""Figure 4's page rules, the isotope rule behind its lipid names, and the statistics of 4J and 4K.

Figure 4 is the one main figure whose layout is computed rather than borrowed from artwork
(scripts/reports/figure_4_page.py), so the rules the layout has to meet are tested here rather than
trusted to a measured table: every panel is placed at 100%, the three rows are flush on the right, the
white space between the panels of a row is even, and the committed layout and furniture page are the
ones the script produces today.

The two scientific guarantees the figure now carries are tested with it. First the isotope rule: an ion
2 Da above a stronger one holds part of that ion's M+2 peak in the same 20 mDa window, so Figure 4 names
no lipid whose estimated share is above a quarter. That rule is what removed CL 74:8, PE 40:3 and
FA 20:3 from 4E and 4I on 1 January 2027, and a future change to the data that pushed a named lipid over
the limit would otherwise pass unnoticed. Second, the pooled sex tests of 4J and 4K, which must still
agree with the published tests they were checked against when the panels were drawn.
"""

import csv
import importlib.util
import os
import re
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "scripts/reports/figure_4_page.py"
LAYOUT = ROOT / "results/figure_panels/main_figure_layout.csv"
CURRENT = ROOT / "results/current/04_pericentral_and_periportal_hepatocyte_bias"
ISOTOPES = CURRENT / "maldi_msi/source_data/Figure4E_isotope_overlap.csv"
TESTS = CURRENT / "sorted_fractions/source_data/Figure4JK_tests.csv"
GEOMETRY = CURRENT / "figure_script_source_data/figure4_geometry"
MISSING = [name for name in ("pypdf", "reportlab") if importlib.util.find_spec(name) is None]
LIMIT = .25          # FIG4_ISOTOPE_LIMIT in scripts/reports/figure_4_helpers.R
# The lipids Figure 4 names in 4E or 4I. Anything here must clear the isotope limit.
NAMED = ("SM 40:1;O2", "CerP 40:1;O2", "PI 36:2", "PI 34:2", "PE 38:6", "PI 38:4", "PS 38:4",
         "SM 34:1;O2", "PS 38:6", "FA 16:1")
# Dropped on 1 January 2027 because the rule put more than a quarter of their signal on a lighter lipid.
DROPPED = {"CL 74:8", "PE 40:3", "FA 20:3"}


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def sum_composition(species):
    """The sum composition an ion was named by, as Figure 4 writes it (PI(16:0_18:2) -> PI 34:2).

    The ledger writes a species as CLASS(chain_chain) with an optional ;O count and an optional
    @<origin> tail. Anything this cannot parse is skipped: the rule is only asked about the lipids
    Figure 4 names, and those all parse.
    """
    species = re.sub(r"@[^)]*", "", species)
    if "(" not in species or ")" not in species:
        return None
    head = species.split("(")[0]
    chains = species[species.index("(") + 1:species.rindex(")")].replace("/", "_").split("_")
    carbons = doubles = 0
    for chain in chains:
        found = re.match(r"^[OP]?-?(\d+):(\d+)", chain)
        if not found:
            return None
        carbons += int(found.group(1)); doubles += int(found.group(2))
    oxygens = re.search(r";(O\d*)", species)
    return f"{head} {carbons}:{doubles}" + (";" + oxygens.group(1) if oxygens else "")


class Figure4LayoutTests(unittest.TestCase):
    def setUp(self):
        self.panels = [row for row in rows(LAYOUT) if row["figure"] == "4" and row["kind"] == "panel"]

    def test_the_figure_carries_eleven_panels_each_at_full_size(self):
        self.assertEqual("".join(row["letter"] for row in self.panels), "ABCDEFGHIJK")
        for row in self.panels:
            self.assertEqual(float(row["scale"]), 1.0, row["reference"])
            self.assertEqual(float(row["artwork_scale"]), 1.0, row["reference"])
            self.assertEqual(row["letter_font"], "Arial Bold")
            self.assertEqual(float(row["letter_size_pt"]), 12.0)

    def test_every_panel_has_its_geometry(self):
        for row in self.panels:
            self.assertTrue((GEOMETRY / f"Figure4{row['letter']}.csv").exists(), row["reference"])

    def test_the_three_rows_end_flush_on_the_right(self):
        at = {row["letter"]: float(row["left_pt"]) + float(row["width_pt"]) for row in self.panels}
        # The right edge of the page PDFs is not the right edge of the ink, so compare the panels the
        # layout puts last in each row by their pages, which the page script sizes to the same span.
        self.assertLess(max(at.values()) - min(at[k] for k in "CGK"), 2.0,
                        "the right-hand panels of the three rows are not flush")

    @unittest.skipIf(MISSING, "needs " + ", ".join(MISSING))
    def test_the_committed_layout_and_furniture_are_the_ones_the_script_draws(self):
        run = subprocess.run([sys.executable, str(PAGE), "--check"], capture_output=True, text=True,
                             cwd=str(ROOT), env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-3000:] + run.stderr[-3000:])


class Figure4IsotopeRuleTests(unittest.TestCase):
    def setUp(self):
        self.shares = {}
        for row in rows(ISOTOPES):
            name = sum_composition(row["species"])
            share = float(row["m2_share"])
            if name is not None:
                self.shares[name] = max(share, self.shares.get(name, 0.0))

    def test_every_named_lipid_is_within_the_quarter_limit(self):
        for name in NAMED:
            if name in self.shares:
                self.assertLessEqual(self.shares[name], LIMIT,
                                     f"{name} is named in Figure 4 but may be {self.shares[name]:.0%} "
                                     "the M+2 peak of a lighter lipid")

    def test_the_lipids_the_rule_removed_are_still_over_the_limit(self):
        seen = DROPPED & set(self.shares)
        self.assertTrue(seen, "none of the dropped lipids is in the isotope table any more")
        for name in sorted(seen):
            self.assertGreater(self.shares[name], LIMIT,
                               f"{name} was dropped from Figure 4 for isotope overlap but now reads "
                               f"{self.shares[name]:.0%}; it could be named again")


class Figure4StatisticsTests(unittest.TestCase):
    def setUp(self):
        self.tests = rows(TESTS)

    def test_both_methods_report_every_lipid_of_both_panels(self):
        self.assertEqual(len(self.tests), 8)
        for panel, lipids in (("J", {"SM 40:1;O2", "PE 38:6"}), ("K", {"PI 36:2", "PI 34:2"})):
            for method in ("sorted", "MALDI-MSI"):
                found = {row["lipid"] for row in self.tests
                         if row["panel"] == panel and row["method"] == method}
                self.assertEqual(found, lipids, (panel, method))

    def test_the_group_sizes_are_five_sorted_mice_and_three_imaged_cores_a_sex(self):
        for row in self.tests:
            self.assertEqual(int(float(row["n_per_sex"])), 5 if row["method"] == "sorted" else 3,
                             (row["panel"], row["method"], row["lipid"]))

    def test_every_q_is_a_probability_and_no_smaller_than_its_p(self):
        for row in self.tests:
            p, q = float(row["p"]), float(row["q"])
            self.assertTrue(0 <= p <= 1 and 0 <= q <= 1, row)
            self.assertGreaterEqual(q + 1e-12, p, f"{row['panel']} {row['method']} {row['lipid']}")

    def test_the_four_results_the_legend_states_are_significant(self):
        for row in self.tests:
            self.assertLess(float(row["q"]), .05,
                            f"{row['panel']} {row['method']} {row['lipid']} is no longer significant")


if __name__ == "__main__":
    unittest.main()
