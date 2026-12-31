"""The eight arrows of Figure 5B, from the gene counts to the bars of 5C, have one stroke, 0.4 pt, on one page grid.

The rule and the check are those of tests/test_figure_1_connectors.py. Only the region of 5B is read, because the network
edges of 5D and the brackets of 5E are lines of a similar weight that the rule does not cover.
"""

import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE = ROOT / "results/figure_panels/full_main_figures/Figure5.pdf"
REGION = "211,28,383,183"  # the page of 5B on the assembled figure, in points from the top left corner
MISSING = [name for name in ("pypdf", "numpy", "PIL") if importlib.util.find_spec(name) is None]


class Figure5ConnectorTests(unittest.TestCase):
    @unittest.skipIf(MISSING, "needs " + ", ".join(MISSING))
    def test_one_width_one_grid_one_rendered_thickness(self):
        run = subprocess.run([sys.executable, str(ROOT / "scripts/maintenance/check_connector_lines.py"), str(FIGURE),
                              "--region", REGION], capture_output=True, text=True, env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-2000:] + run.stderr[-2000:])
        self.assertIn("8 connector paths", run.stdout)


if __name__ == "__main__":
    unittest.main()
