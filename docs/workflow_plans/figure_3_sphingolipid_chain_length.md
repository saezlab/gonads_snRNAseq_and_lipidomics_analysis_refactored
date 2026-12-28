# Figure 3: sphingolipid chain length, enzyme knockdown and its read-outs

Four plot-only entries draw the seven pages of Figure 3. None fits a model of its own: every
estimate is read from a released table, or recomputed by the workflow that owns it.

| Entry | Script | Panels |
| --- | --- | --- |
| `sphingolipid_chain_length_panels` | `scripts/reports/sphingolipid_chain_length_panels.R` | 3A, 3B and the enzyme survey of the supplement |
| `arm_gene_expression_panel` | `scripts/reports/arm_gene_expression_panel.R` | 3C |
| `enzyme_knockdown_design_schematic` | `scripts/reports/enzyme_knockdown_design_schematic.R` | 3D |
| `enzyme_knockdown_arm_grid` | `scripts/reports/enzyme_knockdown_arm_grid.R` | 3E, 3F, 3G |

Each page is drawn at the size it occupies on the main-figure artboard and is placed at 100% by
`scripts/reports/assemble_main_figures.py`, from the geometry in
`results/figure_panels/main_figure_layout.csv`.

## One page, one type size and one key

The panels were drawn for other figures before this one took them, so each arrived set in its old
figure's type. Every axis title on the page is now 8 pt with the first-submission bold keyword and
everything else is 7 pt; 3A, which came from Figure 1 at base size 9, is re-themed in the panel
script rather than in `plasma_sphingolipid_panel()`, which still draws the supplementary copy at
its own size.

Red `#e54141` and blue `#4173d8` are the only colours on the page. In 3A they are the sex a lipid
is biased towards; in 3B, 3C and 3E-G they are the sex a gene is biased towards, read for every gene
from one call to `fkb_arms()`. Greys carry everything else: the control wells in 3E and the comparison
lipids of each row's own test in 3G.

## What each panel shows, and what it reads

- **3A** The sphingolipid sex effect by inferred N-acyl chain length, mouse liver beside human
  plasma, from `TableS3b_human_plasma_lipidome_comparison.csv` (Workflow 19). Drawn by
  `plasma_sphingolipid_panel()` in `scripts/reports/cohort_panels_plasma.R`.
- **3B** The sex-biased chain-length and saturation enzymes under male gonadectomy. The panel calls
  `ep_fits()` and `ep_table()` in `scripts/workflows/26_enzyme_panel.R`, so the fit is Workflow 26's
  own rather than a stored copy. The knockdown genes are emphasised where the enzyme panel contains
  them; Sgms1 is a head-group enzyme and is not one of its enzymes, which the script asserts. The
  survey of the whole enzyme panel by substrate group is drawn by the same script and stands in the
  supplement.
- **3C** Hepatocyte expression of the four arm genes in the two gonadal designs: Four Core Genotypes
  ovaries against testes above, and the gonadectomy cohort's males, sham against gonadectomised, below.
  The fits are Workflow 26's own, read through `ep_fits()`, over every gene that passes filterByExpr
  in hepatocytes rather than the 97-enzyme panel, so all four arms are present.
- **3D** The design of the CSB334 round. Arms, wells, replicate sets, sequenced libraries and lipids
  tested are counted at draw time from
  `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`, the CSB334 gene count matrix and
  the released knockdown tables, and the script stops if the three disagree.
- **3E-G** share four rows, one per depleted gene, in the order Cers6, Sgms1, Elovl1, Scd1 - the two
  female-biased genes first, then the two male-biased - named at the far left of 3E in the colour of the
  sign of its hepatocyte gonadal effect (`pseudobulk/ttop_full_long.csv`, Workflow 02), each with a
  plain black "KD" under it. The arm ordered against Elovl3 depletes Elovl1 and is reported as an
  Elovl1 knockdown, as in Table S15.
- **3E** Expression of the target in the four control and four knockdown wells, from the paired
  RNA-seq, max-normalised to a 0-1 axis with ticks at the quarters.
- **3F** The change of the sphingolipids from the control by N-acyl chain length: knockdown minus
  control in log2, zero being the control. A point is one well, read against the control well of its
  own replicate set, and the bar is the mean of the four; the axis is the same in every row, over the
  lengths with at least three species. `fkb_abundance()` reads the lipid matrix through `ekd_merge()`,
  so the lipids are those Table S15 was fitted on. The well values are saved in
  `in_vitro_validation/enzyme_knockdown/source_data/Figure3F_points.csv`.
- **3G** The two groups of each row's own prespecified rank-sum test (Workflow 07) and that one p
  value: the gene's expected lipids against the comparison lipids the test was run on, which differ by
  row and are named beside it. The survey of all eighteen lipid classes, arm by arm, is not on the page;
  it is drawn by `scripts/reports/enzyme_knockdown_class_survey.R` into
  `results/figure_panels/_candidates/`, is in no figure, and its values are in Table S15.

## Checks the scripts enforce

- The enzyme panel still holds 89 expressed enzymes, 26 of them sex-biased, and does not contain
  Sgms1.
- 3F draws nine N-acyl lengths with their expected species counts, four wells per condition, inside
  its axis, every knockdown well has a control well of its own replicate set, and every knockdown minus
  control difference is the mean logFC of the same species in Table S15.
- The prespecified sets keep their species counts, each row of 3G draws the two groups of its own test,
  the dropped Sgms1 C16:0 cell is asserted absent, and every gene of 3E-G is sex-biased in
  hepatocytes at BH < 0.05.
- No y axis title of 3E-G is longer than the rows it stands beside, no gene name is longer than its
  row, and no p value is wider than its column.
- 3E's plot leaves the same white space either side of it, measured ink to ink against the figure's
  own 25.31 pt panel spacing.
- 3A's one-line x axis title is narrower than the plotting area it sits under.
- No placed label overlaps a marker or another label; point jitter is drawn under a fixed seed, so
  re-running reproduces the committed pages byte for byte.
- For 3D: no pictogram is distorted, no label is an arm name, and Elovl3 is never drawn.

## Running them

```
Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=results/runs/figure3_panels
Rscript scripts/reports/arm_gene_expression_panel.R --output=results/runs/figure3_panels
Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=results/runs/figure3_panels
Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=results/runs/figure3_panels
```

Without `--output` each script writes its pages into `results/figure_panels/Figure3/`, the
committed panel shelf.
