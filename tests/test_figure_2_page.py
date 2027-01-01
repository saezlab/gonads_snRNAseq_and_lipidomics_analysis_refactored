"""Figure 2's page: one stroke for its connectors, the type sizes it uses, and the tint rule of 2H.

The connector rule and check are those of tests/test_figure_1_connectors.py. Only the regions of 2A and 2C are read,
because the lines from the genes to the pathways of 2D and the whiskers of 2H are of a similar weight and the rule does
not cover them. The two 2 pt stubs inside the arrowheads of 2A are below the length the check reads. 2H shades a length only where the knockdown itself changes it and the change runs against the sex bias
of the liver (1K), so the 36 tests behind the shading are recomputed here from the committed wells.
"""

import csv
import importlib.util
import os
import subprocess
import sys
import unittest
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE = ROOT / "results/figure_panels/full_main_figures/Figure2.pdf"
WELLS = ROOT / ("results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/"
                "enzyme_knockdown/source_data")
REGIONS = ("19,44,145,160", "327,39,372,175")  # the arrows of 2A and of 2C, in points from the top left corner
SIZES = {5.3, 7.0, 8.0, 12.0}                  # superscripts of 2A, text, axis titles, panel letters
FEMALE_BIASED = {"Cers6", "Sgms1"}             # the other two knockdowns, Elovl1 and Scd1, are of male-biased genes
missing = lambda *names: [name for name in names if importlib.util.find_spec(name) is None]


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class Figure2PageTests(unittest.TestCase):
    @unittest.skipIf(missing("pypdf", "numpy", "PIL"), "needs pypdf, numpy and PIL")
    def test_connectors_have_one_width_one_grid_one_rendered_thickness(self):
        command = [sys.executable, str(ROOT / "scripts/maintenance/check_connector_lines.py"), str(FIGURE)]
        for region in REGIONS:
            command += ["--region", region]
        run = subprocess.run(command, capture_output=True, text=True, env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-2000:] + run.stderr[-2000:])
        self.assertIn("5 connector paths", run.stdout)

    @unittest.skipIf(missing("pypdf"), "needs pypdf")
    def test_type_sizes(self):
        from pypdf import PdfReader
        found = Counter()

        def visit(text, cm, tm, font, size):
            if text.strip():
                x, y = tm[0] * cm[0] + tm[1] * cm[2], tm[0] * cm[1] + tm[1] * cm[3]
                found[round(size * (x * x + y * y) ** .5, 1)] += 1

        PdfReader(str(FIGURE)).pages[0].extract_text(visitor_text=visit)
        self.assertEqual(set(found), SIZES, dict(found))

    @unittest.skipIf(missing("scipy"), "needs scipy")
    def test_tint_of_2h_follows_from_the_wells(self):
        from scipy.stats import ttest_1samp
        wells = rows(WELLS / "Figure2H_points.csv")
        control = {(w["replicate_block"], w["n_acyl_carbons"]): float(w["mean_log2_abundance"])
                   for w in wells if w["depleted_gene"] == "none"}
        change = defaultdict(list)
        for w in wells:
            if w["depleted_gene"] != "none":
                change[w["depleted_gene"], int(w["n_acyl_carbons"])].append(
                    float(w["mean_log2_abundance"]) - control[w["replicate_block"], w["n_acyl_carbons"]])
        table = {(r["gene"], int(r["carbons"])): r for r in rows(WELLS / "Figure2H_tint_tests.csv")}
        self.assertEqual(len(table), 36)
        tinted = 0
        for gene in sorted({gene for gene, _ in table}):
            lengths = sorted(n for g, n in table if g == gene)
            self.assertEqual({len(change[gene, n]) for n in lengths}, {4})
            p = {n: float(ttest_1samp(change[gene, n], 0).pvalue) for n in lengths}
            q, smallest = {}, 1.0                     # Benjamini-Hochberg over the nine lengths of one knockdown
            for rank, n in reversed(list(enumerate(sorted(lengths, key=p.get), 1))):
                smallest = min(smallest, p[n] * len(lengths) / rank)
                q[n] = smallest
            for n in lengths:
                row, mean = table[gene, n], sum(change[gene, n]) / 4
                self.assertAlmostEqual(float(row["change"]), mean, places=9)
                self.assertAlmostEqual(float(row["q"]), q[n], places=9)
                liver = float(row["liver_log2FC"])    # male over female: below zero is higher in females
                against = (mean < 0) == ((liver < 0) == (gene in FEMALE_BIASED))
                shaded = q[n] < .01 and abs(liver) >= .5 and against
                self.assertEqual(shaded, row["tinted"] == "TRUE", (gene, n))
                tinted += shaded
        self.assertEqual(tinted, 8)


if __name__ == "__main__":
    unittest.main()
