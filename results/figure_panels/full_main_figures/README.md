# Full main figures

Each PDF is one page the size of the artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai`, 612 x 792 pt,
carrying the connector page of Figures 1 to 4, the current checksummed panels from the folder above,
and James's own panel letters. Every position, scale and letter comes from
[main_figure_layout.csv](../main_figure_layout.csv), measured from those six files on 25 December 2026.

The artwork remains the file of record: these pages show what the repository's panels make of
James's layout, so a panel that has drifted shows up here before it reaches Illustrator. Rebuild after
any panel changes with

```sh
python3 scripts/reports/assemble_main_figures.py
```

[Manuscript index](../../current_panels.md) · [Panel placement, scale and source hashes](assembly.csv)

| Figure | Panels | Connector page | Page (pt) |
| --- | --- | --- | --- |
| [Figure 1](Figure1.pdf) | ABCDEFGHIJK | yes | 612 × 792 |
| [Figure 2](Figure2.pdf) | ABCDEFGHIJK | yes | 612 × 792 |
| [Figure 3](Figure3.pdf) | ABCDEFGHIJKL | yes | 612 × 792 |
| [Figure 4](Figure4.pdf) | ABCDEFGHIJ | yes | 612 × 792 |
| [Figure 5](Figure5.pdf) | ABCDEFG | — | 612 × 792 |
| [Figure 6](Figure6.pdf) | ABCDEFGHIJK | — | 612 × 792 |

## Panels the artwork does not link yet

Drawn by hand in the .ai file; their scripts draw them on the artboard region they occupy, so
the assembly below is already the repository's version.

| Panel | Top left (pt) | Size (pt) |
| --- | --- | --- |
| 2G | 262.9, 375.0 | 334.2 × 176.3 |
| 3D | 34.0, 232.0 | 157.0 × 92.0 |
| 4E | 224.0, 256.0 | 168.2 × 166.1 |
| 4F | 422.6, 256.0 | 168.2 × 166.1 |
| 6D | 259.0, 10.0 | 201.0 × 254.0 |

## Links the artwork does not place at 100%

Placed here at 100%, which is what James asked for on 25 December 2026: the script has to
draw the panel at the slot size, because scaling at placement shrinks the type below 7 pt.
Until each script is changed, the panel on this page is its own size, not the artwork's.

| Panel | Artwork scale | Panel page (pt) | Slot on the artboard (pt) |
| --- | --- | --- | --- |
| 1J | 99.71% | 284.0 × 209.0 | 283.2 × 208.4 |
| 2I | 104.17% | 121.0 × 175.0 | 126.0 × 182.3 |
| 2J | 102.42% | 114.0 × 175.0 | 116.8 × 179.2 |
| 3F | 94.86% | 98.0 × 119.0 | 93.0 × 112.9 |
| 5G | 96.42% | 340.0 × 186.0 | 327.8 × 179.3 |

## Panels whose rectangles overlap

Crop boxes, not ink: a panel with a white margin can overlap its neighbour's box and still
print clear of it. Compare the list with the artwork before treating one as a collision.

| Figure | Panels | Overlap (pt) |
| --- | --- | --- |
| 5 | 5B and 5C | 43.4 × 154.0 |
