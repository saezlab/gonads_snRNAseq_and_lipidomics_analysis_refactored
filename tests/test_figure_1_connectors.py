"""Every connector line and bracket of Figure 1 has one stroke, 0.4 pt, on one page grid.

A thin line looks thicker or thinner depending on where it falls on the pixel grid, so equal widths in the PDF are not
enough: each horizontal or vertical piece stands on a multiple of 0.72 pt plus 0.24 pt from the top left page corner and
is the same number of pixels wide at 200 and 300 dpi. scripts/maintenance/check_connector_lines.py measures both on the
assembled page; arrows drawn through msp_arrow_pt() come out at 0.3985 pt and count as 0.4.
"""

import importlib.util
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE = ROOT / "results/figure_panels/full_main_figures/Figure1.pdf"
MISSING = [name for name in ("pypdf", "numpy", "PIL") if importlib.util.find_spec(name) is None]


class Figure1ConnectorTests(unittest.TestCase):
    @unittest.skipIf(MISSING, "needs " + ", ".join(MISSING))
    def test_one_width_one_grid_one_rendered_thickness(self):
        run = subprocess.run([sys.executable, str(ROOT / "scripts/maintenance/check_connector_lines.py"), str(FIGURE)],
                             capture_output=True, text=True, env=dict(os.environ))
        self.assertEqual(run.returncode, 0, run.stdout[-2000:] + run.stderr[-2000:])
        self.assertIn("18 connector paths", run.stdout)


if __name__ == "__main__":
    unittest.main()
