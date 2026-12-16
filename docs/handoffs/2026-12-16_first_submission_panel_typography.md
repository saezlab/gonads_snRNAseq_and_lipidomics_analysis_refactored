# Panels realigned with the first submission (16 December 2026)

James compared the figures of the first submission with the revised manuscript and asked for
the drift to be removed in the panels themselves. No plotted value changes: every edit is
typography or label placement, and the source tables are byte-identical to the previous render
apart from the Figure 5F label table, which records the new label coordinates.

## What changed

| Panel | Drift | Fix |
| --- | --- | --- |
| 1C, 2D, S6A | The correlation annotation and the axis ticks used a hyphen where the rest of the panels use a typographic minus | `msp_minus_labels()` on both scales; the annotation builds its own minus |
| 4D | The four PC/PP corner labels of the first submission were missing, and the x axis was labelled only at −4 and 0 while points run past +2 | New `msp_zone_corner_labels()`; the x axis now labels −4, 0 and 2 |
| 5F | The four labels along the lower display cap overlapped, with crossing leaders; the score box read −6.8 against −6.79 in the legend | Labels spread along the left and right margins with two leaders; the box prints three significant digits |

`msp_zone_corner_labels()` and `msp_minus_labels()` are in `scripts/reports/manuscript_panel_io.R`.
The corner labels follow the figure convention: pericentral left, periportal right, ovary red above
and testis blue below the sex threshold.

## How it was rendered and checked

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R \
  --output=results/runs/panels_20261216_drift --panels=1C,2D,4D,5F,S6A
Rscript tests/test_saved_manuscript_panels.R
```

The five PDFs were copied to `results/figure_panels/` and their rows in `panel_manifest.csv`
rehashed. `pdffonts` reports Arial only in all five. `build_workflow_documentation.py`,
`build_analysis_index.py`, `verify_repository_organization.py` and
`audit_github_readiness.py --strict` all pass.

The 1C and 2D PDFs on the shelf had been exported by an earlier version of the renderer, so their
files differ by more than the minus signs; the drawing is the same, as a render of the previous
files confirms.

## Not fixable here

Three of the drift items James listed live in the Illustrator layer, not in the repository:

- the pericentral–periportal wedges and their dashed CV markers in Figures 4A and 5A, and the
  PC–PP key: `Figure4A.pdf` is a plain faceted box plot and `Figure5A.pdf` has no wedges;
- the cramped rotated p values in Figure 4A;
- the panel title "SINGLE-NUCLEUS RNA-SEQ" in Figure 4A, which the text now calls sci-RNA-seq.
