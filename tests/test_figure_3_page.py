"""The connector lines of Figure 3 have one stroke, 0.4 pt, on one page grid: A to B to C and its frame side, and the arrows of D and H.

The rule and the check are those of tests/test_figure_1_connectors.py. Only these regions are read, because the brackets of 3E,
3I and 3J and the leaders of 3F and 3G are lines of a similar weight that the rule does not cover.
"""

import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE = ROOT / "results/figure_panels/full_main_figures/Figure3.pdf"
# the connectors of row 1, the arrows of 3D, and the two arrow sets of 3H, in points from the top left corner
REGIONS = ["262,45,600,222", "30,355,85,385", "50,555,62,570", "38.5,598,75,620"]
MISSING = [name for name in ("pypdf", "numpy", "PIL") if importlib.util.find_spec(name) is None]


class Figure3ConnectorTests(unittest.TestCase):
    @unittest.skipIf(MISSING, "needs " + ", ".join(MISSING))
    def test_one_width_one_grid_one_rendered_thickness(self):
        run = subprocess.run([sys.executable, str(ROOT / "scripts/maintenance/check_connector_lines.py"), str(FIGURE),
                              *[word for region in REGIONS for word in ("--region", region)]], capture_output=True, text=True, env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-2000:] + run.stderr[-2000:])
        self.assertIn("13 connector paths", run.stdout)


if __name__ == "__main__":
    unittest.main()
