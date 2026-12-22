# Revised panels from saved results

Run the plot-only entry from the repository root with a fresh destination.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --output=results/runs/revised_saved_panels
Rscript scripts/reports/render_saved_manuscript_panels.R --panels=2F,4C,4D,5F --output=results/runs/selected_manuscript_panels
```

The default renders all 46 labels below using the selected release. `--panels`
takes comma-separated manuscript labels and `--input-root` selects a different
result tree with the same section folders. The input tree must contain the
saved results needed by the requested panels. Curated inputs such as the mouse
overview workbook, scaled pseudobulk CSVs and gene lists are read from the checkout.
Each output uses the first Results section assigned to that label in the
[manuscript index](../../results/current_panels.md).

| Manuscript panels | Parent workflows and handoffs | James’s source blocks |
| --- | --- | --- |
| 1B, S1A | 01 and 03. Centred PCA on the 43 lipid-profiled FCG mice shared with the RNA cohort, using all eligible lipid features. | `figure_1.R`, `figure_s1.R` |
| 1C–D, S1B–E | 03. Saved lipid and gonadectomy effects, class order, correlation summary and the retained wild-type comparison. | `figure_1.R`, `figure_s1.R` |
| 1E–H, S1F–H, S2A | 03 and 06. Structural positions, saved effect sizes and saved fitted class statistics. | `figure_1.R`, `figure_s1.R`, `figure_s2.R` |
| S12A–B, S25B | 03, 06, 15. Chain parsing and summaries of saved FCG effects, and exact species matches to the saved within-sex diet effects. | `figure_s11.R`, `figure_s24.R` |
| 2B–D, S4G, S5B, S6A–C | 01 and 02. Centred PCA from the released scaled pseudobulks, followed by saved effect, enrichment and concordance tables. | `figure_2.R`, `figure_s5.R`, `figure_s6.R`, `figure_s7.R` |
| 2F, 4D | 10. Use the retained `All_Hepatocytes_Sex` and `Portal_vs_Central` workbook sheets and the `gdg` genes from the Xenium panel. `--input-root` pointed at a Workflow 10 run draws them from the rebuilt workbooks. | `figure_2.R`, `figure_4.R` |
| 3A–C | 03 and 04. The selected HDF5 model, enrichment fit, sparse graph and lipid contrast determine the quantitative Figure 3 components. | `figure_3.R` |
| S14A | 03 and 04. The full 98-node, 231-edge sparse network, released edge table, lipid contrast and full Cytoscape view. | Released Workflow 04 network and `cor_networks_MOFA.cys` |
| 3F–G, 3J–K, 5F | 04, 05, 07 and 11. Use the matched-lipid siRNA results, sex-matched full KO references and the prespecified male-periportal result. | `figure_3.R`, `figure_5.R` |
| 4C, 5A–D, S20C, S19A, S24A | 02, 03, 05 and 17. Use the expanded-marker contrasts, selection, lipid-class membership, four selected subnetworks and threshold sweep. | `figure_4.R`, `figure_5.R`, `figure_s19.R`, `figure_s20.R`, `figure_s23.R` |

## Display and inference

- Figures S1D and S6B plot the saved XX contrast, XX-testes minus
  XX-ovaries, as stored (no display flip since the 9 December 2026 contrast
  fix). The source tables preserve the stored effects and p values. S1B and the RNA volcanoes use nominal p values. The other lipid
  volcanoes use the saved BH values. The curved display gate is separate from
  a test threshold and the source data preserve any cap applied to the display.
- Xenium 2F uses the existing adjusted p values and an absolute logFC cutoff
  above 0.5. Xenium 4D uses the absolute logFC cutoff on both axes for its
  descriptive classes. S6C uses the separate FCG sci-RNA-seq contrast.
- Figure 3A reconstructs the absolute binary-enrichment t statistic from the
  saved R² and the HDF5 mouse count. For 3F–G, 210 unique matched lipids per
  gene determine the plotted fit and native ULM. The 3J–K source exports keep
  the animal-level KO bootstrap p value alongside the nominal ULM p value.
  Figure 5F uses the saved ULM against the full 554-lipid KD background and
  displays 325 matched lipid points. The Mtmr11 reference is the male PP network.
- Figure S14A takes its node positions from the full Cytoscape graph and its
  edges from the released table. The session was laid out for the 112-node network
  of the 1,254-lipid matrix; the 98 current nodes and 231 edges are all in it. The render retains the saved TF and enzyme positions, distributes
  lipid labels into rows and uses absolute correlation for edge opacity.
  The node CSV keeps both the saved and displayed coordinates.
- Figure 4C validates dual-bias counts from the two saved BH families. Figure
  5A and S24A use the published cutoff of 4.4 and check that it scores within 1% of
  the maximum in the saved threshold table. Figure 5C assigns lipid sex-bias
  groups by the sign of the lipid effect. Its PC/PP summaries use pooled
  association membership. Figure 5D line style encodes the sign of Pearson r.
- Figure S12A derives rank-sum and signed-rank summaries from the saved
  lipid t statistics, with BH correction within each chain-position set. S12B
  uses the N-acyl species and their saved lipid BH values. The current C16
  column contains 15 saturated 16:0 species and one 16:1 species. S25B uses agreement
  between the two within-sex diet effects to select the top 50 from
  exactly matched species and draws them in one scatter plot (78 x 70 mm since 16 December
  2026, so that S19 fits one page; the names are in `FigureS25B_matched.csv`). These summaries are conditional and descriptive.

- Typography aligned with the first submission on 16 December 2026, with no change to
  any plotted value: Figure 4D regains the four PC/PP corner labels (pericentral left,
  periportal right, ovary red above and testis blue below the sex threshold) and labels
  its x axis at 2, the last break the data reach; Figure 5F spreads the three lipid
  labels that share the lower display cap along the panel margins, and its score box
  prints three significant digits so that it matches the value quoted in the legend.
  Figures 1C, 2D and S6A keep the hyphen of their published panels: James prefers those
  exports and they stay on the shelf unchanged.

## Exports and prerequisites

Each panel has a PDF and one or more plotted CSVs. (Figure 5D also had an SVG until
21 December 2026, when James asked for it to stop.)
The run writes `panel_manifest.csv`, `panel_sources.csv`, `panel_inputs.csv`,
`input_sha256.csv` and R session information. It rechecks the inputs after
rendering and moves the complete export to the fresh destination on success.
The renderer and source accessors can also be sourced for read-only tests.

The renderer uses ggplot2 3.5 or later, ggrepel, ggridges, patchwork, igraph,
scales, withr, readxl, readr, dplyr, tidyr, svglite, ragg, jsonlite and digest.
Figure S14A reads XGMML through `xml2`.
Figure 3A reads HDF5 through R `rhdf5` or Python `h5py`. Set `FCG_PANEL_PYTHON`
to the interpreter in the MOFA environment when using the Python reader.
The PDF device uses Quartz on macOS and Cairo on other systems.

Run `Rscript tests/test_saved_manuscript_panels.R` to verify key signs, IDs and
counts. Pass the completed render directory as an argument to check its panel
coverage, outputs and provenance links. The complete source paths and examples
are in the [workflow reference](../WORKFLOW_REFERENCE.md#workflow-saved_manuscript_panels).

## Pending source files

The renderer produces the 3A heatmap and bars and the 5B count bars for final
assembly. Layouts such as the PP–PC schematics, microscopy and design drawings
are assembly assets. [Workflow 19's plasma mode](19_manuscript_cohort_panels.md#published-human-plasma-lipid-comparison)
rebuilds Figures 1J–L, S3A and Table S3b from the published workbooks.
[Workflow 19's assignment comparison](19_manuscript_cohort_panels.md#score-based-and-two-marker-zonation)
replays Figure S20B and Table S23 from the 8 December B1 exports.
