# Revised panels from saved results

Run the plot-only entry from the repository root with a fresh destination.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --output=results/runs/revised_saved_panels
Rscript scripts/reports/render_saved_manuscript_panels.R --panels=2D,3C,xenium_sex_against_zonation --output=results/runs/selected_manuscript_panels
```

The default renders all 44 labels below using the selected release. `--panels`
takes comma-separated manuscript labels and `--input-root` selects a different
result tree with the same section folders. The input tree must contain the
saved results needed by the requested panels. Curated inputs such as the mouse
overview workbook, scaled pseudobulk CSVs and gene lists are read from the checkout.
Each output uses the first Results section assigned to that label in the
[manuscript index](../../results/current_panels.md).

The source blocks in the third column are where each layout came from. They are *not* a second
producer: this entry point is the canonical one for every panel below, and what it writes is what
is committed in `results/figure_panels/` and linked into the Illustrator files. Figures 1B, 1C and
1D are the case to know about — until 23 December 2026 `figure_1.R` and this route drew them at
different page sizes (154x147 against 155x147 pt, 176x190 against 184x187, 169x493 against
192x493), and it was `figure_1.R`'s versions that were committed and linked. This route now
reproduces those three exactly, page size and pixels; `figure_1.R` is reference only, and a change
to 1B, 1C or 1D is made in `saved_panels_lipids.R`.

| Manuscript panels | Parent workflows and handoffs | Source blocks the layouts came from |
| --- | --- | --- |
| 1B, S1A | 01 and 03. Centred PCA on the 43 lipid-profiled FCG mice shared with the RNA cohort, using all eligible lipid features. | `figure_1.R` (1B, reproduced exactly), `figure_s1.R` |
| 1C–D, S1B, S1C–E | 03. Saved lipid and gonadectomy effects, class order, correlation summary and the retained wild-type comparison. | `figure_1.R` (1C–D, reproduced exactly), `figure_s1.R` |
| 1E–H | 03 and 06. Structural positions, saved effect sizes and saved fitted class statistics. | `figure_1.R` |
| S8A–B, S19C | 03, 06, 15. Chain parsing and summaries of saved FCG effects, and exact species matches to the saved within-sex diet effects. | `figure_s11.R`, `figure_s24.R` |
| old 2B–D, S3I, S4E, `cell_type_pseudobulk_pca`, `xx_testes_vs_ovaries_hepatocyte_genes` | 01 and 02. Centred PCA from the released scaled pseudobulks, followed by saved effect, enrichment and concordance tables. | `figure_2.R`, `figure_s5.R`, `figure_s6.R`, `figure_s7.R` |
| 2B | 01. The PC1 ridges of old 2C on a page of their own, with the separation of the sexes per cell type written beside it. | `figure_2.R` |
| 2D, `xenium_sex_against_zonation` (the data of 4A) | 10. Use the retained `All_Hepatocytes_Sex` and `Portal_vs_Central` workbook sheets and the `gdg` genes from the Xenium panel. `--input-root` pointed at a Workflow 10 run draws them from the rebuilt workbooks. | `figure_2.R`, `figure_4.R` |
| 3A–C | 03 and 04. The selected HDF5 model, enrichment fit, sparse graph and lipid contrast determine the quantitative Figure 3 components. 3B also reads its node positions from `support/Fig3B_network_layout.csv`. | `figure_3.R` and the artwork in `FCGL_Fig3.ai` |
| S9A | 03 and 04. The full 98-node, 231-edge sparse network, released edge table, lipid contrast and full Cytoscape view. | Released Workflow 04 network and `cor_networks_MOFA.cys` |
| 3F, 3G (two pages), S9C, 5F | 04, 05, 07 and 11. Use the matched-lipid siRNA results, sex-matched full KO references and the stated male-periportal result. | `figure_3.R`, `figure_5.R` |
| 3C, 4A–D, S14C, S14F, S17B | 02, 03, 05 and 17. Use the expanded-marker contrasts, selection, lipid-class membership, four selected subnetworks and threshold sweep. | `figure_4.R`, `figure_5.R`, `figure_s19.R`, `figure_s20.R`, `figure_s23.R` |

## Display and inference

- Figure S1D and `xx_testes_vs_ovaries_hepatocyte_genes` plot the saved XX contrast, XX-testes minus
  XX-ovaries, as stored (no display flip since the 9 December 2026 contrast
  fix). The source tables preserve the stored effects and p values. S1B and the RNA volcanoes use nominal p values. The other lipid
  volcanoes use the saved BH values. The curved display gate is separate from
  a test threshold and the source data preserve any cap applied to the display.
- Xenium 2D uses the existing adjusted p values and an absolute logFC cutoff
  above 0.5. Xenium 3D uses the absolute logFC cutoff on both axes for its
  descriptive classes. `xenium_panel_gene_selection` uses the separate FCG sci-RNA-seq contrast.
- Figure 3A reconstructs the absolute binary-enrichment t statistic from the
  saved R² and the HDF5 mouse count. For 3F–G, 210 unique matched lipids per
  gene determine the plotted fit and native ULM. The 3J–K source exports keep
  the animal-level KO bootstrap p value alongside the nominal ULM p value.
  Figure 5F uses the saved ULM against the full 554-lipid KD background and
  displays 325 matched lipid points. The Mtmr11 reference is the male PP network.
- Figures 3A–C are drawn in the layout of James's artwork since 23 December 2026, so that they can be linked at
  100% like the other panels. Their code works in points from the top left of the Figure 3 artboard. The links sit
  at (16, 17.5), (326.3, 6.2) and (309.7, 61.2) pt and measure 249 x 192, 199 x 55 and 289 x 148 pt. The 3C page
  covers the panel letter C, so its link lies behind the letters. The panel letters and the line from 3A to 3B are
  drawn in Illustrator.
- The 3B page draws its own furniture, on white: the title FULL SPECIES-LEVEL NETWORK (Arial 9 pt, centred on
  x 477.56, baselines 20.59 and 31.39), the end of the 0.4 pt arrow from Figure 3A, and the 0.4 pt line on to the
  Figure 3C frame, (418.86, 39.68) to (524.83, 39.68) and down to y 61.42. New nodes are kept clear of the arrow. The
  3C frame is a six-point polygon: its top edge is at y 61.42 on the right and steps down to 74.15 over the left half,
  up to x 451.3, where the network of Figure 3B ends. James asked for a bare 3B page, 90 pt wide, and a straight 3C
  frame on 23 December 2026 (acf330c) and went back to this version on 24 December (d743a59), so FCGL_Fig3.ai must not
  hold a second copy of the title, the arrow or the line.
- The node positions of Figure 3B were read off the artwork, because no saved Cytoscape session holds that view.
  `support/Fig3B_network_layout.csv` gives the node centres in the same points. Seven nodes of the current network
  were not in the artwork (Ahr, Hnf4a, Nr1i2, Echdc2, Pon1, St3gal6 and FA(28:5;O)). The script places such nodes
  beside their neighbours, names them in its log and marks them in `Figure3B_nodes.csv`; a row in the table fixes a
  position by hand. Colours, edges and opacities always come from the released tables.
- Figure S9A takes its node positions from the full Cytoscape graph and its
  edges from the released table. The session was laid out for the 112-node network
  of the 1,254-lipid matrix; the 98 current nodes and 231 edges are all in it. The render starts from the saved TF and
  enzyme positions, stretched to a 510 x 368 pt page, and moves nodes along fixed rows so that none overlaps another and few
  edges pass behind a node they do not belong to. Lipids stand in rows, and edge opacity follows the absolute correlation.
  TF and gene ellipses are 29.7 x 16.4 pt, twice their earlier width and height; TFs have a 0.9 pt black border and genes
  none. Lipid tiles are 61.1 x 19.9 pt, twice their earlier area, because 54 tiles of twice the width and height leave no
  room for the TFs and genes on a sheet shared with S12A (James, 24 December 2026).
  The node CSV keeps both the saved and displayed coordinates.
- Old Figure 4B validates dual-bias counts from the two saved BH families. Figure
  4A and S17B use the published cutoff of 4.4 and check that it scores within 1% of
  the maximum in the saved threshold table. Figure 5C assigns lipid sex-bias
  groups by the sign of the lipid effect. Its PC/PP summaries use pooled
  association membership. Figure 5D line style encodes the sign of Pearson r.
- Figure S8A derives rank-sum and signed-rank summaries from the saved
  lipid t statistics, with BH correction within each chain-position set. S8B
  uses the N-acyl species and their saved lipid BH values. The current C16
  column contains 15 saturated 16:0 species and one 16:1 species. S19C uses agreement
  between the two within-sex diet effects to select the top 50 from
  exactly matched species and draws them in one scatter plot (78 x 70 mm since 16 December
  2026, so that S19 fits one page; the names are in `FigureS19C_matched.csv`). These summaries are conditional and descriptive.

- Typography aligned with the first submission on 16 December 2026, with no change to
  any plotted value: Figure 4D regains the four PC/PP corner labels (pericentral left,
  periportal right, ovary red above and testis blue below the sex threshold) and labels
  its x axis at 2, the last break the data reach; Figure 5F spreads the three lipid
  labels that share the lower display cap along the panel margins, and its score box
  prints three significant digits so that it matches the value quoted in the legend.
  Figures 1C, old 2D and S4E keep the hyphen of their published panels: James prefers those
  exports and they stay on the shelf unchanged.
- Since 23 December 2026 the furniture that had been drawn over Figures 4C, 4D, 5A and 5B
  in Illustrator is part of the panels, so that each can be linked at 100% (James):
  the lobule wedges, sex symbols, brackets and headings, and the arrows and correlation-matrix
  icons that lead from 4B to 4C. `msp_page()` in `manuscript_panel_io.R` lays them out in
  points on a transparent page around the unchanged plot. 4B is redrawn as restyled in the
  artwork, from the same counts; its page overlaps the left margin of 4C. No plotted value
  changed.

## Exports and prerequisites

Each panel has a PDF and one or more plotted CSVs. (Figure 5D also had an SVG until
21 December 2026, when James asked for it to stop.)
The run writes `panel_manifest.csv`, `panel_sources.csv`, `panel_inputs.csv`,
`input_sha256.csv` and R session information. It rechecks the inputs after
rendering and moves the complete export to the fresh destination on success.
The renderer and source accessors can also be sourced for read-only tests.

The renderer uses ggplot2 3.5 or later, ggrepel, ggridges, patchwork, igraph,
scales, withr, readxl, readr, dplyr, tidyr, svglite, ragg, jsonlite and digest.
Figure S9A reads XGMML through `xml2`.
Figure 3A reads HDF5 through R `rhdf5` or Python `h5py`. Set `FCG_PANEL_PYTHON`
to the interpreter in the MOFA environment when using the Python reader.
The PDF device uses Quartz on macOS and Cairo on other systems.

Run `Rscript tests/test_saved_manuscript_panels.R` to verify key signs, IDs and
counts. Pass the completed render directory as an argument to check its panel
coverage, outputs and provenance links. The complete source paths and examples
are in the [workflow reference](../WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels).

## Pending source files

The renderer produces Figures 3A–C and old Figure 4B whole. Microscopy and design
drawings are assembly assets. [Workflow 19's plasma mode](19_manuscript_cohort_panels.md#published-human-plasma-lipid-comparison)
rebuilds Figures 1J–L, S2D and Table S3b from the published workbooks; `--cohort=subclass` rebuilds Figures S2E and S2B.
[Workflow 19's assignment comparison](19_manuscript_cohort_panels.md#score-based-and-two-marker-zonation)
replays Figure S14B and Table S23 from the 8 December B1 exports.
