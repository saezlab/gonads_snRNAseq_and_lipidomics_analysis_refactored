"""The two arrows of Figure S19, from K to L and from N to O, have one stroke, 0.4 pt, on one page grid.

The rule and the check are those of tests/test_figure_1_connectors.py. The page stands at a scale below 100%, for which the panels
are drawn (CFP_SCALE in scripts/reports/cf453_fcg_networks_panels.R), so this fails when the scale or a place in
results/figure_panels/supp_figure_layout.csv changes without a redraw.
"""

import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE = ROOT / "results/figure_panels/full_supp_figures/FigureS19.pdf"
REGIONS = ("227,650,244,658", "227,815,244,823")  # the two gaps, in points from the top left corner
MISSING = [name for name in ("pypdf", "numpy", "PIL") if importlib.util.find_spec(name) is None]


class FigureS19ConnectorTests(unittest.TestCase):
    @unittest.skipIf(MISSING, "needs " + ", ".join(MISSING))
    def test_one_width_one_grid_one_rendered_thickness(self):
        command = [sys.executable, str(ROOT / "scripts/maintenance/check_connector_lines.py"), str(FIGURE)]
        for region in REGIONS:
            command += ["--region", region]
        run = subprocess.run(command, capture_output=True, text=True, env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-2000:] + run.stderr[-2000:])
        self.assertIn("2 connector paths", run.stdout)


if __name__ == "__main__":
    unittest.main()
