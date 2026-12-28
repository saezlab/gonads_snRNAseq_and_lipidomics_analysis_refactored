"""Every assembled supplementary figure must fit one page of the manuscript Google Doc.

James, 28 December 2026, of Figure S2: "no supp figure should exceed one page. drop panels or
merge figures if possible."

The Doc is A4 (595.2756 x 841.8898 pt) with 72 pt margins, so its text block is
451.2756 x 697.8898 pt, and a figure is placed at the full text width. The assembled
supplementary pages are 612 pt wide, so a page fits only while

    height <= 612 * 697.8898 / 451.2756 = 946.45 pt

This is not a style preference: a figure over the budget spills onto a second page in the Doc,
where the reader meets half a figure and then its legend. It was broken the same day the rule
was written, by adding one panel each to Figures S2 and S16, which is exactly the failure this
test exists to catch - adding a panel to a supplementary figure means re-measuring its page.

Build to BUILD_BUDGET rather than to the hard limit, so a later tweak of a few points does not
quietly put a figure over.

No pypdf here: the page size is read from the page's own MediaBox so the test runs anywhere.
"""

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ASSEMBLED = ROOT / "results/figure_panels/full_supp_figures"

DOC_PAGE = (595.2755905511812, 841.8897637795277)
DOC_MARGIN = 72.0
PAGE_WIDTH = 612.0

TEXT_WIDTH = DOC_PAGE[0] - 2 * DOC_MARGIN
TEXT_HEIGHT = DOC_PAGE[1] - 2 * DOC_MARGIN
PAGE_BUDGET = PAGE_WIDTH * TEXT_HEIGHT / TEXT_WIDTH   # 946.45 pt
BUILD_BUDGET = 930.0

BOX = re.compile(rb"/MediaBox\s*\[\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\]")


def media_box(path):
    found = BOX.findall(path.read_bytes())
    assert found, path
    left, bottom, right, top = (float(value) for value in found[0])
    return abs(right - left), abs(top - bottom)


@unittest.skipUnless(ASSEMBLED.is_dir(), "the assembled supplementary figures are not in this checkout")
class SupplementaryFigurePageTest(unittest.TestCase):
    def setUp(self):
        self.pages = sorted(ASSEMBLED.glob("FigureS*.pdf"),
                            key=lambda path: int(path.stem.removeprefix("FigureS")))
        self.assertTrue(self.pages, "no assembled supplementary figures were found")

    def test_every_supplementary_figure_is_the_assembler_s_width(self):
        """A page of another width would make the height budget meaningless."""
        for path in self.pages:
            with self.subTest(path.stem):
                self.assertAlmostEqual(media_box(path)[0], PAGE_WIDTH, delta=0.02)

    def test_no_supplementary_figure_runs_over_one_page_of_the_doc(self):
        over = []
        for path in self.pages:
            height = media_box(path)[1]
            if height > PAGE_BUDGET:
                over.append(f"{path.stem} is {height:.1f} pt, "
                            f"{height - PAGE_BUDGET:.1f} pt over the {PAGE_BUDGET:.1f} pt page")
        self.assertEqual(over, [], "\n".join(
            ["These supplementary figures spill onto a second page of the manuscript Doc.",
             "Remove a row (two panels share a row when their widths plus the 17.01 pt COLUMN_GAP",
             "come to <= 577.98 pt, so redraw one narrower - never scale), shorten the tallest",
             "panels, or move a panel to a figure with room. Dropping a panel is James's call."] + over))

    def test_every_supplementary_figure_keeps_headroom_under_the_budget(self):
        """Softer than the page limit: a figure built to the millimetre has nowhere left to go."""
        tight = [f"{path.stem} is {media_box(path)[1]:.1f} pt"
                 for path in self.pages if media_box(path)[1] > BUILD_BUDGET]
        self.assertEqual(tight, [], "\n".join(
            [f"These supplementary figures are over the {BUILD_BUDGET:.0f} pt build budget, so the next",
             "small change to a panel will push them onto a second page in the Doc."] + tight))


if __name__ == "__main__":
    unittest.main()
