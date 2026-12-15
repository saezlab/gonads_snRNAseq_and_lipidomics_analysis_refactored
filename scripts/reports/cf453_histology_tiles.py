#!/usr/bin/env python3
"""Cut the four H&E tiles for Figure 6A from the tracked CF453 histology panel.

The panel (data/cohorts/cf453/histology/cf453_histology_panel.png, 600 dpi) is a 3 x 4 grid: rows Live,
H&E and Sirius Red; columns F-SD, F-WD, M-SD and M-WD. The tiles are found as the non-white runs of the
grid, so no coordinate is hard-coded, and the H&E row is written unchanged (no resampling) with its
burned-in 100 um scale bars. A crops.csv records each box and SHA-256.

    python3 -I scripts/reports/cf453_histology_tiles.py --output=results/runs/cf453_histology_tiles
"""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from PIL import Image

PANEL = Path("data/cohorts/cf453/histology/cf453_histology_panel.png")
ROWS = ("live", "he", "sirius_red")
GROUPS = ("F-SD", "F-WD", "M-SD", "M-WD")


def runs(fraction, threshold=0.8, minimum=300):
    found, start = [], None
    for index, value in enumerate(np.append(fraction > threshold, False)):
        if value and start is None:
            start = index
        elif not value and start is not None:
            if index - start >= minimum:
                found.append((start, index))
            start = None
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--panel", type=Path, default=PANEL)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit(f"Choose a fresh output directory: {args.output}")
    image = Image.open(args.panel).convert("RGB")
    tissue = np.asarray(image).astype(int).sum(axis=2) < 720
    rows = runs(tissue[:, 200:].mean(axis=1))
    if len(rows) != len(ROWS):
        raise SystemExit(f"Expected {len(ROWS)} tile rows, found {rows}")
    top, bottom = rows[ROWS.index("he")]
    columns = runs(tissue[top:bottom].mean(axis=0))
    if len(columns) != len(GROUPS):
        raise SystemExit(f"Expected {len(GROUPS)} tile columns, found {columns}")
    args.output.mkdir(parents=True)
    records = []
    for group, (left, right) in zip(GROUPS, columns):
        name = f"Figure6A_HE_{group}.png"
        image.crop((left, top, right, bottom)).save(args.output / name, dpi=(600, 600))
        digest = hashlib.sha256((args.output / name).read_bytes()).hexdigest()
        records.append(dict(file=name, group=group, left=left, top=top, right=right, bottom=bottom,
                            width_mm=round((right - left) / 600 * 25.4, 2), sha256=digest))
    with (args.output / "crops.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print(f"Wrote {len(records)} H&E tiles to {args.output}")


if __name__ == "__main__":
    main()
