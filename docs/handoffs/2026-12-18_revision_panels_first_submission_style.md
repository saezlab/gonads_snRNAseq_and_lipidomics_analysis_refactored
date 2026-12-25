# Revision panels brought into the first-submission style (18 December 2026)

James asked for the panels added in the revision to follow the style of the first submission. Every
main-figure panel was laid out at true size next to the first-submission figure pages and measured
(fonts, text sizes, line widths, text colours). The first-submission panels share one style
(`msp_theme`: Arial, black text, 7–8 pt axis titles with a bold keyword, 6–6.4 pt ticks, 7 pt in-panel
labels, thin axes, no boxed strips, colour keys written as coloured words). These revision panels
departed from it and were redrawn. No plotted value changes.

| Panel | Drift | Fix |
| --- | --- | --- |
| 4A | Vertical boxes in boxed facet strips headed "Wilcoxon p = …", black group names, a percentage axis | First-submission layout: horizontal boxes in the order of the zone wedges (♀ PP, ♀ PC, ♂ PC, ♂ PP from the top), group names in their zone colours, proportions on a top axis, and each zone's female-versus-male p rotated beside a bracket (inner PC, outer PP). The wedge artwork of the first submission fits the rows again. The left axis line is drawn, and both axes are 0.2 pt. The panel is now 40 × 62 mm (was 105 × 61 mm), with the axis title (7 pt) on two lines centred on the whole panel (a plot title, so the first line does not run past the right edge) |
| 5G | Drawn in `fcgl_theme` (8.5 pt titles, grey zero line, plain "Males/Females" strips) unlike the rest of Figure 5 | `msp_theme`; Male and Female written bold in their colours; dashed zero line; ticks labelled at −1, 0 and 1; bold-keyword x title |
| 5H | `fcgl_theme` with a four-key legend below the plot | `msp_theme`; the four 5A–B classes named in their colours under the plot instead of legend keys (Female PC, Female PP, Male PC, Male PP); dashed zero lines; bold-keyword axis titles; sparse tick labels |
| 6B, 6C, 6E | Interaction p written with a plotmath subscript (p<sub>diet×sex</sub>), which Illustrator opens as separate pieces | "Diet × sex p = …" on one baseline |
| 6F | y title −log<sub>10</sub>(BH q) as plotmath | Plain "−log10(BH q)", as the other panels write log2 |
| 6G | Legend keys "higher in males / higher in females" | Legend removed; "Higher in males" and "Higher in females" written in blue and red above the bars |
| 1J | Correlation annotation at 8 pt, larger than the 7 pt used for in-panel text elsewhere | 7 pt; 20% wider at James's request (50 × 66 mm, was 42 × 66 mm) |
| 1L | A text block right of the bars (n per class and the sex and menopause agreement percentages) | Removed at James's request; the panel shows the class means only and is 71 × 66 mm (was 78 × 66 mm; the bars are 22% wider than in the bars-only first draft). The n and agreement values remain in the source data (`Figure1L_classes.csv`, unchanged) and Figure S3A keeps the text block (`agreement_text = TRUE`) |
| 1K | Base size 8.5 (titles 8.5 pt, ticks 6.8 pt, strips in grey10), y title without a keyword | Base 8 like the first-submission panels, black 7 pt strips, y title "**SM** log2 ratio"; 20% wider at James's request (47 × 66 mm, was 39 × 66 mm; the S3A copy keeps 39 mm) |

## Dashed reference lines drawn above the data

James asked for dashed reference lines (zero lines, thresholds, the 50% line of 4B) to be brought to the front
across all plots, as dense points often hid them. `msp_reference_lines_on_top()` in
`scripts/reports/manuscript_panel_io.R` moves dashed `geom_hline`, `geom_vline` and `geom_abline` layers to the
top; `manuscript_panel_graphics()` applies it to every panel it saves (patchwork subplots included) and Workflow 33
calls it in its own save. Dashed lines that encode data (non-significant arrows in 6H, network edges in 5D and
6K) are not reference lines and keep their place. Figure 4B (matplotlib) draws its 50% line at `zorder=4`.

A scan of every PDF for filled marks drawn over a dashed line now finds none in 1J, 4A, 4B, 4C, 4D, 4H, 5A, 5C,
5G, 5H, 6F and S17F, which were re-rendered and shelved. Their pixels differ from the previous PDFs only along
the dashed lines (4A also has its smaller title). Source data are unchanged (Workflow 24 and 33 tables equal the
tracked ones; 4C, 4D, 5A and 5C equal earlier renders; 4B equals its 9 December run).

Figure 1D was not replaced: the shelf PDF is the original first-submission export, whose thicker dashed line
already reads above the points, and a fresh render draws a thinner line.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --output=results/runs/style_20261218/dash/saved \
  --panels=1D,4C,4D,5A,5C
Rscript scripts/workflows/24_maldi_msi.R --output=results/runs/style_20261218/dash/maldi
Rscript scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/style_20261218/dash/workflow33b
python -I scripts/core/gdx_rna_fish/figure_4b_gdx.py results/runs/workflow23_gdx_rna_fish_20261209/segment_maps \
  data/RNA_FISH/gdx_csb177/csb177_fish_samples.csv results/runs/workflow23_gdx_rna_fish_20261209/tables/segment_per_slide.csv \
  results/runs/workflow23_gdx_rna_fish_20261209/tables/segment_tests.csv results/runs/style_20261218/fig4b/Figure4B
```
(1J, 4A and 6F as above, into `results/runs/style_20261218/dash/`.)

## Checks

- Tables written by each render are byte-identical to the tracked ones (Workflow 33 all ten tables;
  CF453 phenotype source data; `cf453_sex_bias_by_diet` tables). The 1J and 1K source data equal those of
  the 13 December render, and 4A prints the same p values (1.1e-06, 0.62).
- `tests/test_cf453_revised_figure6.R` and `tests/test_manuscript_cohort_panels.R` pass.
- `pdffonts` reports Arial only in every replaced PDF.

## Not changed, and why

- **2K** (facet titles in 10 pt bold) was not regenerated. Re-running the human GSE210077 fit gives human t
  values that differ by up to 0.23 from the run behind the shelf panel, and the 2I agreement counts move
  (379 versus 381 genes over 50 y). That is a reproducibility question for the human fit, not a style
  change, so the shelf panel stays as it is; the facet titles can be set to 8 pt in Illustrator.
- **S7E** shares a file with 5G and 5H but its code is unchanged and its shelf PDF was left in place.
- Other remaining differences from the first submission are in the Illustrator layer (wedge artwork and
  panel titles; see the 16 December typography note).

**Note added 24 December 2026: the human caution above and in "Confidence bands above the points"
no longer holds, and the text is kept only as the record of what was seen in December.** The human
fit never was run-to-run random: there is no seed, sampling or iterative random start anywhere in it,
only limma-voom with `duplicateCorrelation`. The whole of the movement was `voom()`'s `adaptive.span`,
whose default changed from FALSE to TRUE in limma 3.66.0; d5b2dae9 (23 December 2026) pins it to FALSE
at every call. Measured here on 24 December: `--cohort=human` rendered twice in one checkout gives all
sixteen output files byte-identical, and against the tracked limma 3.68.5 tables the concordance
summary, age comparison, donor roster and public ledger are byte-identical while the 332,496 matched
gene statistics agree to 3.3e-13 (mouse_t exactly). **2K and S9B are therefore unblocked, and so is 2J:
all three re-render byte-identical to their shelf PDFs**, so they can be regenerated whenever a change
calls for it, with no risk to their plotted values. They were not regenerated on 24 December because
nothing about them needed to change. S8A and S8B belong to the `p14` cohort, not the human one; the
12 December note that their coordinates move slightly is a separate question and is untouched by this.

## Main-figure panels to replace in Illustrator

`results/figure_panels/`: Figure1/Figure1J.pdf, Figure1/Figure1K.pdf, Figure1/Figure1L.pdf, Figure4/Figure4A.pdf, Figure4/Figure4B.pdf, Figure4/Figure4C.pdf, Figure4/Figure4D.pdf, Figure4/Figure4H.pdf, Figure5/Figure5A.pdf, Figure5/Figure5C.pdf,
Figure5/Figure5G.pdf, Figure5/Figure5H.pdf, Figure6/Figure6B.pdf, Figure6/Figure6C.pdf,
Figure6/Figure6E.pdf, Figure6/Figure6F.pdf, Figure6/Figure6G.pdf.

## How it was rendered

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg --input=data/cohorts/fcg --panels=4A \
  --output=results/runs/style_20261218/fcg_title2
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=cf453 --input=data/cohorts/cf453 \
  --panels=6B,6C,6E --output=results/runs/style_20261218/cf453
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma \
  --input=../misc/data/figure_source_data/published/beyene_2020 --panels=1J,1K --output=results/runs/style_20261218/plasma_1JK_wide
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma \
  --input=../misc/data/figure_source_data/published/beyene_2020 --panels=1L --output=results/runs/style_20261218/plasma_1L_wide
Rscript scripts/reports/cf453_revised_figure6.R --output=results/runs/style_20261218/fig6_revised
Rscript scripts/reports/cf453_sex_bias_by_diet.R --output=results/runs/style_20261218/sex_bias_by_diet
Rscript scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/style_20261218/workflow33
```

The PDFs were copied to `results/figure_panels/` and their rows in `panel_manifest.csv` rehashed.

## Figure 4B dot plot regrouped (afternoon)

`scripts/core/gdx_rna_fish/figure_4b_gdx.py`: the six dot-plot rows are now a PC block (♀ sham, ♂ sham,
♂ GDX) and a PP block in the same order, with a gap between blocks and bold vertical PC/PP labels; row
labels are the group names in the zone colour. Larger dots (s = 22) and mean bars, x axis 41–59 (ticks
45/50/55); the GDX vs male sham PP bracket now joins adjacent rows. The section images above are unchanged.
Plotted values are identical to the previous shelf panel (points, fields and summary compared; only the
`row` index in `Figure4B_points.csv`/`Figure4B_summary.csv` follows the new order). Re-rendered from the
saved segmentation with the fish env:

```sh
D=results/current/05_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish
python -I scripts/core/gdx_rna_fish/figure_4b_gdx.py $D/segment_maps data/RNA_FISH/gdx_csb177/csb177_fish_samples.csv \
  $D/tables/segment_per_slide.csv $D/tables/segment_tests.csv <out>/Figure4B
```

## Figures 3F, 3G, 3J, 3K taller (afternoon)

`scripts/reports/saved_panels_networks.R` (`msp_lipid_validation`): the four Figure 3 concordance scatters
are now 59 × 67 mm (were 59 × 62) to fill the row height next to D/E and H/I, and their ULM score boxes
use two significant figures (−0.37, −4.3, 0.33, −5.7), as the manuscript text and the previous shelf
panels do; the code had printed three since 73602a9 but these panels had not been re-shelved since.
Figure 5F uses the same function and is unchanged (62 mm, −6.79). Panel text is otherwise identical.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --panels=3F,3G,3J,3K,5F --output=results/runs/fig3_taller_20261218c
```

## Figure 3 reorganised: C22 ceramide in, Cyp2d9 to the supplement (evening)

James (18 Dec): replace the Cyp2d9 knockdown scatter with the C22 ceramide result, in the in vitro row
after the Cyp2c38 knockdown (that is where the text describes it); move the Cyp2d9 half of 3E to the
supplement as well. No values change; only panels move.

| Now | Was | Producer |
| --- | --- | --- |
| 3E Cyp2c38 knockdown RNA (30 × 42 mm) | 3E right half | Workflow 19 `--cohort=assays` |
| 3F Cyp2c38 knockdown lipid concordance | 3G | saved_manuscript_panels (data rows still labelled G in `Fig3FG_matched_*.csv`) |
| 3G C22 chain specificity (59 × 67 mm, msp_theme, plain axis titles) | S14F | `c22_ceramide_chain_specificity.R` |
| S12D Cyp2d9 knockdown RNA | 3E left half | Workflow 19 `--cohort=assays` |
| S12E Cyp2d9 knockdown lipid concordance | 3F | saved_manuscript_panels |
| S14 ends at E | S14F removed | |

Index, `current_panels.md`, panel README, Workflow 07 plan, tests and Table S30 (regenerated and
promoted; its input hash matches the final index) follow the new letters. Running the C22 script also
re-saves S14C–E; they were pixel-identical to the committed files and were restored.

## Confidence bands above the points (evening)

James: "bring the error bands … to the front". `msp_reference_lines_on_top()` in
`manuscript_panel_io.R` now also moves confidence bands (`geom_ribbon`, `geom_smooth` with its band) to just
above the last point layer, so they cover dense points; labels drawn after the points stay on top and dashed
reference lines stay topmost. It runs for every panel saved by `manuscript_panel_graphics()` and for
Workflow 33. Re-rendered and shelved, text unchanged: 1C, 1E–H, S1C, S1F–H, S2A, 2D, S6A, 3F, 3J, 3K, 5F,
S12E (saved_manuscript_panels) and 5H (Workflow 33).

**Not re-rendered: 2K and S8B.** Their Workflow 19 human path refits GSE210077, which is not
reproducible run to run (human t moves by up to 0.23), so re-rendering would change plotted values. They
get bands on top at the next deliberate human re-run.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays --panels=3E,S12D \
  --april=data/RNA/primary_hepatocytes/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv \
  --output=results/runs/fig3e_split_20261218
Rscript scripts/reports/c22_ceramide_chain_specificity.R
Rscript scripts/reports/render_saved_manuscript_panels.R \
  --panels=1C,1E,1F,1G,1H,S1C,S1F,S1G,S1H,S2A,2D,S6A,3F,3J,3K,5F,S12E --output=results/runs/bands_front_20261218
Rscript scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/bands_front_20261218_w33
python3 -I scripts/workflows/30_table_s30.py --output=results/runs/workflow30_table_s30_20261218_fig3c
```

Main-figure panels for Illustrator: 1C, 1E–H, 2D, 3E, 3F, 3G, 3J, 3K, 4B, 5F, 5H. Panel 3D (manual
schematic) needs a lipid-treatment arm.

## Figure 4B section images centred over the dot plot (late)

`figure_4b_gdx.py`: the black rectangle of section fields keeps its size but is now centred over the
dot-plot axes (it was left-aligned with them and ran past their right end). Plotted values unchanged.

## Gene name in the y-axis title of 3E, 5E and S12D (late)

James: fold the coloured gene name into the y-axis title. Single-gene knockdown-efficiency panels
(`assay_april_efficiency()` with one gene) now read "*Cyp2c38* expression (max-normalised)" with the gene in
its colour, and the gene label under the boxes is gone (`fold_gene` in `assay_scaled_box()`); 3I and the
two-gene layout are unchanged. Plotted values unchanged.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays --panels=3E,5E,S12D \
  --april=data/RNA/primary_hepatocytes/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv \
  --output=results/runs/fold_gene_20261218
```

## What the 7 pt floor costs a panel whose shapes were drawn for 4 pt type (24 December 2026)

`MSP_TEXT_PT = c(7, 9)` arrived on 21 December (`ac9074d`) and clamps every panel's type at save
time. It does not resize anything the type sits in, and two long-standing supplementary defects turned
out to be that, not a drawing mistake.

**S14A, the 98-node network.** Its node labels were written at 4.15 pt (species) and 3.75 pt (genes) on
8 December, the sizes the shapes were built around: a .62 x .123 in tile and a .206 x .114 in ellipse.
The clamp prints them at 7 pt, 69% and 87% larger, so 43 of the 54 species names and 36 of the 44 gene
names are now wider than the shape they sit in. The names are white, so the overhang is white on white
paper and simply disappears - `Hnf4a` reads `nf4`, `HexCer(18:0;O2/23:0)` stops at `HexCer(18:0;O2/23`.
Measured at 7 pt Arial on the panel's own cairo device: the widest species name is 68.9 pt against a
44.6 pt tile, the widest gene name 28.0 pt against a 14.8 pt ellipse.

The fix keeps the page at 398 x 368 pt, because Figure S14 only just reaches the reader on one page
(`862c555`), and the height is what is scarce:

- Species names go on two lines, broken after the separator that leaves the halves closest in length -
  the idiom Figure 3C already uses (`split_labels` in `msp_cyp_subnetwork`). The widest line is then
  41.6 pt, so every name fits a tile and stays white on its own colour. The tile is .60 x .195 in and the
  grid is 9 across and 6 down instead of 8 and 7, so six deeper rows occupy the 1.203 in the seven
  shallow ones did and the grid's top edge, which the gene cluster is dropped onto, does not move.
- Gene names are black and are moved clear of each other when they collide, with a 0.2 pt leader back to
  the node (`msp_place_node_labels()`). No ellipse small enough to keep the saved Cytoscape layout can
  hold a 7 pt gene symbol, so the name has to leave the node; black is legible on the fill and on the
  paper alike. 30 of the 44 stay on their node, 14 move.
- `msp_place_labels()` in `saved_panels_common.R` is the paper's general placer and is deliberately not
  used here: it moves every label at least .15 in off its point and forbids a leader from crossing any
  point or any other leader, which 44 names among 98 nodes and 231 edges cannot satisfy.

**Figure 3B does not share this.** It draws the same network from the same `msp_network_tables()` call
but puts no label on any node, so it has no white type to lose; it re-renders byte-identical and its
199 x 55 pt link is untouched. Figure 3C labels its nodes white-on-fill and escaped because its shapes
are three to four times larger and its long names were already hand-split.

**S22C and S23C, clipped facet strips.** `msp_theme()` is `theme_classic()`, whose strip is a boxed
rectangle, and ggplot2 clips strip text to the strip's own viewport - as wide as its panel. "Zonation,
female (log2 PC / PP)" is a little wider than its panel, so its closing bracket was cut in half by the
box rule. House style has no boxed strips, so both panels now call `msp_plain_strips()`, which drops the
box and turns `strip.clip` off with it: with no box there is nothing to clip to, and the overhang falls
in the gap between panels. Pages stay 481 x 147 pt. The helper's other callers - S16A, 2K and S9B - set
strip labels far narrower than their panels, and S16A re-renders byte-identical.
