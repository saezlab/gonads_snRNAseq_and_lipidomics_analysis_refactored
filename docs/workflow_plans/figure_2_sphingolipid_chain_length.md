# Figure 2: sphingolipid chain length, enzyme knockdown and its read-outs

These plot-only scripts draw panels G and H of Figure 2 and the pages that left it: S7E to S7G and
S8D, and old 2D to 2F and 3D in `results/figure_panels/orphaned_panels/`, under the labels they had. None fits a model of its own: every
estimate is read from a released table, or recomputed by the workflow that owns it.

| Entry | Script | Panels |
| --- | --- | --- |
| `sphingolipid_chain_length_panels` | `scripts/reports/sphingolipid_chain_length_panels.R` | 1K, old 2E and the enzyme survey of the supplement |
| `enzyme_protein_layers_panels` | `scripts/reports/enzyme_protein_layers_panels.R` | S7E, S7F |
| `enzyme_knockdown_design_schematic` | `scripts/reports/enzyme_knockdown_design_schematic.R` | old 3D |
| `enzyme_knockdown_arm_grid` | `scripts/reports/enzyme_knockdown_arm_grid.R` | 2G, 2H, S8D |
| `mouse_proteome_panels` | `scripts/reports/mouse_proteome_panels.R` | old 2D (`old_Figure2D_enzymes.pdf`), old 2F |
| 54 | `scripts/reports/human_proteome_panel.R` | S7G |

Figure 2 was rebuilt on 1 January 2027 as two rows, A to H. The other panels come from `fcg_design_schematic.R` (2A),
`render_saved_manuscript_panels.R` (2B, 2D), `xenium_design_schematic.R` (2C),
`scripts/core/xenium/xenium_main_figure_panels.py` (2E) and [Workflow 26](26_enzyme_panel.md) (2F). The former 2D to 2G left the
figure that day; old 2H and 2I are 2G and 2H. Old 2G, 3C, 3G and 3H came back the same day as S7E, S7F, S8D and S7G.

Each page is drawn at the size it occupies on the main-figure artboard and is placed at 100% by
`scripts/reports/assemble_main_figures.py`, from the geometry in
`results/figure_panels/main_figure_layout.csv`.

## One page, one type size and one key

The panels were drawn for other figures before this one took them, so each arrived set in its old
figure's type. Every axis title on the page is now 8 pt with the first-submission bold keyword and
everything else is 7 pt; 1K keeps the type of Figure 1.

Red `#e54141` and blue `#4173d8` are the only colours on the page. In 1K they are the sex a lipid
is biased towards; in 2G, 2H, old 2E and S8D they are the sex a gene is biased towards, read for every gene
from one call to `fkb_arms()`. Greys carry everything else: the control wells in 2G and the comparison
lipids of each row's own test in S8D.

## What each panel shows, and what it reads

- **1K** The sphingolipid sex effect by inferred N-acyl chain length, mouse liver over human plasma
  on one chain-length axis, from `TableS3b_human_plasma_lipidome_comparison.csv` (Workflow 19). Drawn by
  `plasma_sphingolipid_panel()` in `scripts/reports/cohort_panels_plasma.R`.
- **old 2D** The sex bias of the 219 panel enzymes measured in the mouse TMT liver proteome, by enzyme group.
  The rows run from the most female-biased group mean to the most male-biased. A row is tinted where its
  group score passes q <= 0.10, the cut-off of Figure 1J; none does.
- **old 2E** The sex-biased chain-length and saturation enzymes under male gonadectomy. The panel calls
  `ep_fits()` and `ep_table()` in `scripts/workflows/26_enzyme_panel.R`, so the fit is Workflow 26's
  own rather than a stored copy. The knockdown genes are emphasised where the enzyme panel contains
  them; Sgms1 is a head-group enzyme and is not one of its enzymes, which the script asserts. The
  survey of the whole enzyme panel by substrate group is drawn by the same script and stands in the
  supplement.
- **old 2F** The gonadal contrast of Four Core Genotypes hepatocytes against male minus female in the TMT
  proteome, over the 6,490 genes measured in both, with the 216 panel enzymes expressed in hepatocytes on
  top. Both this panel and old 2D read `proteomics_rna_concordance.csv` (Workflow 02).
- **S7E** The enrichment of the enzyme panel among sex-biased features in hepatocyte RNA and in two liver
  proteomes, on three universes, and **S7F** the two proteomes enzyme by enzyme, both from the source
  tables of Workflow 53. S7F's axes stop at +/-10 t and the enzymes beyond are drawn on the limit.
- **old 3D** The design of the CSB334 round. Arms, wells, replicate sets, sequenced libraries and lipids
  tested are counted at draw time from
  `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`, the CSB334 gene count matrix and
  the released knockdown tables, and the script stops if the three disagree.
- **2G, 2H and S8D** have the same four rows, one per depleted gene, in the order Cers6, Sgms1, Elovl1, Scd1 - the two
  female-biased genes first, then the two male-biased - named si<Gene> at the far left of 2G in the colour of the
  sign of its hepatocyte gonadal effect (`pseudobulk/ttop_full_long.csv`, Workflow 02). The elongase arm is Elovl1, as in Table S15.
- **2G** Expression of the target in the four control and four knockdown wells, from the paired
  RNA-seq, max-normalized to a 0-1 axis with ticks at the quarters, as a box with every well on it.
- **2H** The change of the sphingolipids from the control by N-acyl chain length: knockdown minus
  control in log2, zero being the control. A point is one well, read against the control well of its
  own replicate set, and the box gives the quartiles and the median of the four (Table S15 gives means); the axis is the same in every row, over the
  lengths with at least three species. A length is tinted, in the color of the gene, where it changes after the
  knockdown (two-sided paired t test over the four replicate sets, BH q < 0.01 over the nine lengths of the row), differs between the
  sexes in mouse liver (mean log2 fold change of the 70 species of Figure 1K of at least 0.5 either way), and the direction fits: losing a
  female-biased gene lowers a female-biased length or raises a male-biased one, and the reverse for a male-biased gene. Eight of the
  36 pass; all 36 with every condition are in `Figure2H_tint_tests.csv` beside the well values. `fkb_abundance()` reads the lipid matrix through `ekd_merge()`,
  so the lipids are those Table S15 was fitted on. The well values are saved in
  `in_vitro_validation/enzyme_knockdown/source_data/Figure2H_points.csv`.
- **S8D** The two groups of each row's own stated rank-sum test (Workflow 07) and that one p
  value: the gene's expected lipids against the comparison lipids the test was run on, which differ by
  row and are named beside it. The survey of all eighteen lipid classes, arm by arm, is not on the page;
  it is drawn by `scripts/reports/enzyme_knockdown_class_survey.R` into
  `results/figure_panels/_candidates/`, is in no figure, and its values are in Table S15.

## Checks the scripts enforce

- The enzyme panel still holds 89 expressed enzymes, 26 of them sex-biased, and does not contain
  Sgms1.
- 2H draws nine N-acyl lengths with their expected species counts, four wells per condition, inside
  its axis, every knockdown well has a control well of its own replicate set, and every knockdown minus
  control difference is the mean logFC of the same species in Table S15.
- The stated sets keep their species counts, each row of S8D draws the two groups of its own test,
  the dropped Sgms1 C16:0 cell is asserted absent, and every gene of 2G, 2H and S8D is sex-biased in
  hepatocytes at BH < 0.05.
- No y axis title of 2G, 2H and S8D is longer than the rows it stands beside, no gene name is longer than its
  row, and no p value is wider than its column.
- 2G's plot stands 5 pt right of its turned gene names, measured ink to ink (12 pt until 1 January 2027). It stood 25.31 pt
  from them until 28 December 2026, the same white the figure leaves between neighbouring panels;
  James read that as a gap rather than as symmetry and the clearance is now its own number.
- 1K's one-line x axis title is narrower than the plotting area it sits under.
- No placed label overlaps a marker or another label; point jitter is drawn under a fixed seed, so
  re-running reproduces the committed pages byte for byte.
- For old 3D: no pictogram is distorted.

## Running them

```
Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=results/runs/figure2_panels
Rscript scripts/reports/mouse_proteome_panels.R --output=results/runs/figure2_panels
Rscript scripts/reports/enzyme_protein_layers_panels.R --output=results/runs/figure2_panels
Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=results/runs/figure2_panels
Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=results/runs/figure2_panels
```

Without `--output` each script writes its pages into `results/figure_panels/Figure2/`, the
committed panel shelf, or into `results/figure_panels/orphaned_panels/`.
