# Full main figures

Each PDF is one page the size of the artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai`, 612 x 792 pt,
carrying the connector page of Figures 1 to 4, the current checksummed panels from the folder above,
and James's own panel letters. Every position, scale and letter comes from
[main_figure_layout.csv](../main_figure_layout.csv), measured from those six files on 25 December 2026.

These pages are the reference for the main figures. The `.ai` files were archived on 25 December
2026 and serve only as the source of the layout. Rebuild after any panel changes with

```sh
python3 scripts/reports/assemble_main_figures.py
```

[Manuscript index](../../current_panels.md) · [Panel placement, scale and source hashes](assembly.csv)

| Figure | Panels | Connector page | Page (pt) |
| --- | --- | --- | --- |
| [Figure 1](Figure1.pdf) | ABCDEFGHIJ | yes | 612 × 792 |
| [Figure 2](Figure2.pdf) | ABCDEFGHIJK | yes | 612 × 792 |
| [Figure 3](Figure3.pdf) | ABCDEF | — | 612 × 792 |
| [Figure 4](Figure4.pdf) | ABCDEFGHIJKL | yes | 612 × 792 |
| [Figure 5](Figure5.pdf) | ABCDEFGHIJ | yes | 612 × 792 |
| [Figure 6](Figure6.pdf) | ACBDEFGHIJ | — | 612 × 792 |
| [Figure 7](Figure7.pdf) | ABCDEFGHIJKL | — | 612 × 792 |

## Panels the artwork does not link yet

Drawn by hand in the .ai file; their scripts draw them on the artboard region they occupy, so
the assembly below is already the repository's version.

| Panel | Top left (pt) | Size (pt) |
| --- | --- | --- |
| 2G | 256.6, 375.0 | 334.2 × 176.3 |
| 4D | 34.0, 232.0 | 157.0 × 92.0 |
| 5E | 224.0, 256.0 | 168.2 × 166.1 |
| 5F | 423.0, 256.0 | 168.2 × 166.1 |
| 7D | 257.4, 10.0 | 201.0 × 254.0 |

## Links the artwork does not place at 100%

Placed here at 100%, which is what James asked for on 25 December 2026: the script has to
draw the panel at the slot size, because scaling at placement shrinks the type below 7 pt.
Until each script is changed, the panel on this page is its own size, not the artwork's.

None: every link is at 100% since 25 December 2026, when 1J, 2I, 2J, 3F and 5G were redrawn at
their slot sizes. A row appearing here again means a panel's script no longer draws it at the size
the artwork gives it, and its type will not print at the size the script sets.

## Panels whose rectangles overlap

Crop boxes, not ink: a panel with a white margin can overlap its neighbour's box and still
print clear of it. Compare the list with the artwork before treating one as a collision.

| Figure | Panels | Overlap (pt) |
| --- | --- | --- |
| 6 | 6C and 6B | 43.4 × 154.0 |
