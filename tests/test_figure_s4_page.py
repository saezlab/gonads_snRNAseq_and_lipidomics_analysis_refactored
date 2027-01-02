"""The bracket of Figure S4F, from the row of the hepatocytes to the frame of the volcano, has one stroke, 0.4 pt, on one page grid.

The rule and the check are those of tests/test_figure_1_connectors.py. The panel is drawn for the place it has on the assembled
page (MSP_S4F_PLACE in scripts/reports/saved_panels_expression.R), so this fails when a change of the page moves it.
"""

import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE = ROOT / "results/figure_panels/full_supp_figures/FigureS4.pdf"
REGION = "570,24,606,190"  # the right edge of S4F, in points from the top left corner
MISSING = [name for name in ("pypdf", "numpy", "PIL") if importlib.util.find_spec(name) is None]


class FigureS4ConnectorTests(unittest.TestCase):
    @unittest.skipIf(MISSING, "needs " + ", ".join(MISSING))
    def test_one_width_one_grid_one_rendered_thickness(self):
        run = subprocess.run([sys.executable, str(ROOT / "scripts/maintenance/check_connector_lines.py"), str(FIGURE),
                              "--region", REGION], capture_output=True, text=True, env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-2000:] + run.stderr[-2000:])
        self.assertIn("2 connector paths", run.stdout)


if __name__ == "__main__":
    unittest.main()
