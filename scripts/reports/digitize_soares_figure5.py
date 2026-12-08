#!/usr/bin/env python3
"""Extract the plotted means from the Soares 2017 Figure 5 vector artwork."""

import argparse
import csv
from pathlib import Path
import re

import pdfplumber


# PDF points from the top-left on page 9 of the publisher PDF in EPFL Infoscience.
# The graph labels are outlines in this PDF. The ordered labels and ticks were transcribed from Figure 5.
PANELS = (
    ("A", "class", (164.447, 69.036, 291.209, 153.589), (1, .5, 0, -.5, -1),
     "DAG TG PG LBPA SLBPA PtdCho PtdEt PtdSer PtdIns SM Cer GlcCer"),
    ("B", "TG", (340.619, 70.764, 467.308, 155.245), (20, 15, 10, 5, 0),
     "50:2 50:3 52:2 52:3 52:4 52:5 54:3 54:4 54:5 54:6 54:7 56:5 56:6 56:7 56:8 58:7 58:8 58:9 58:10"),
    ("C", "PtdCho", (165.455, 207.737, 292.145, 292.290), (25, 20, 15, 10, 5, 0),
     "32:0 32:1 34:1 34:2 34:3 36:2 36:3 36:4 36:5 38:4 38:5 38:6 40:6 40:7"),
    ("D", "PtdEt", (340.619, 206.657, 467.308, 291.138), (25, 20, 15, 10, 5, 0),
     "monoacyl_19:0 monoacyl_21:0 monoacyl_21:2 diacyl_34:2 diacyl_36:2 diacyl_36:3 diacyl_36:4 "
     "1-alkyl,2-acyl_36:5 diacyl_38:4 diacyl_38:5 1-alkyl,2-acyl_38:5 diacyl_38:6 diacyl_40:6 diacyl_40:7"),
    ("E", "SM", (164.447, 376.589, 291.138, 461.072), (30, 20, 10, 0),
     "34:1 36:1 38:1 40:1 40:2 41:1 41:2 42:1 42:2 42:3 44:4"),
    ("F", "PtdIns", (340.044, 376.518, 466.732, 461.072), (80, 60, 40, 20, 0),
     "36:2 36:4 38:4 38:5 40:4 40:5 40:6"),
)

CMYK_BLACK = (0, 0, 0, 1)
CMYK_WHITE = (0, 0, 0, 0)
TOLERANCE_PT = .015


def panel_bars(rects, panel, lipid_class, bounds, ticks, labels):
    left, top, right, bottom = bounds
    labels = labels.split()
    tick_positions = sorted({
        round((rect["top"] + rect["bottom"]) / 2, 3)
        for rect in rects
        if abs(rect["x1"] - left) < TOLERANCE_PT and 2 < rect["width"] < 3
        and .34 < rect["height"] < .38 and top - TOLERANCE_PT <= rect["top"] + .18 <= bottom + TOLERANCE_PT
    })
    if len(tick_positions) != len(ticks):
        raise ValueError(f"Soares Figure 5{panel} y ticks differ from the published PDF")
    points_per_unit = (tick_positions[-1] - tick_positions[0]) / (ticks[0] - ticks[-1])
    zero_y = tick_positions[ticks.index(0)]
    if any(abs((zero_y - y) / points_per_unit - value) > .001 * (ticks[0] - ticks[-1])
           for y, value in zip(tick_positions, ticks)):
        raise ValueError(f"Soares Figure 5{panel} tick positions do not define the expected linear scale")

    bars = sorted(
        (rect for rect in rects if left + 1 < (rect["x0"] + rect["x1"]) / 2 < right
         and 1 < rect["width"] < 8 and rect["height"] > .2
         and top < rect["top"] < rect["bottom"] < bottom + TOLERANCE_PT
         and min(abs(rect["top"] - zero_y), abs(rect["bottom"] - zero_y)) < TOLERANCE_PT),
        key=lambda rect: rect["x0"],
    )
    expected_colors = [CMYK_WHITE] * len(labels) if panel == "A" else [CMYK_BLACK, CMYK_WHITE] * len(labels)
    if [tuple(rect["non_stroking_color"]) for rect in bars] != expected_colors:
        raise ValueError(f"Soares Figure 5{panel} bar count or sex order differs from the published PDF "
                         f"({len(bars)} extracted, {len(expected_colors)} expected)")
    keys = [(label, "") for label in labels] if panel == "A" else [(label, sex) for label in labels for sex in ("M", "F")]
    for rect, (label, sex) in zip(bars, keys):
        # Use the end opposite zero. Panel A also contains negative bars.
        end_y = max((rect["top"], rect["bottom"]), key=lambda y: abs(y - zero_y))
        yield {"panel": panel, "class": label if panel == "A" else lipid_class, "label": label, "sex": sex,
               "value": (zero_y - end_y) / points_per_unit, "x_pt": (rect["x0"] + rect["x1"]) / 2,
               "baseline_y_pt": zero_y, "bar_end_y_pt": end_y, "points_per_unit": points_per_unit}


def digitize(pdf):
    with pdfplumber.open(pdf) as source:
        page = source.pages[8]
        text = re.sub(r"\s+", "", page.extract_text())
        if "FIGURE5Sexualdimorphisminliverlipidclasses" not in text:
            raise ValueError("Page 9 does not contain Figure 5 from Soares et al. 2017")
        return [row for panel in PANELS for row in panel_bars(page.rects, *panel)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = digitize(args.pdf)
    with args.output.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
