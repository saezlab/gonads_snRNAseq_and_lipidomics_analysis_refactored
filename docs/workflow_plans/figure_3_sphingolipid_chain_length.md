# Figure 3: sphingolipid chain length, enzyme knockdown and its read-outs

Two plot-only entries draw the seven pages of Figure 3. Neither fits a model of its own: every
estimate is read from a released table, or recomputed by the workflow that owns it.

| Entry | Script | Panels |
| --- | --- | --- |
| `sphingolipid_chain_length_panels` | `scripts/reports/sphingolipid_chain_length_panels.R` | 3A, 3B, 3C, 3E, 3F, 3G |
| `enzyme_knockdown_design_schematic` | `scripts/reports/enzyme_knockdown_design_schematic.R` | 3D |

Each page is drawn at the size it occupies on the main-figure artboard and is placed at 100% by
`scripts/reports/assemble_main_figures.py`, from the geometry in
`results/figure_panels/main_figure_layout.csv`.

## One page, one type size and one key

The panels were drawn for other figures before this one took them, so each arrived set in its old
figure's type. Every axis title on the page is now 8 pt with the first-submission bold keyword and
everything else is 7 pt; 3A, which came from Figure 1 at base size 9, is re-themed in the panel
script rather than in `plasma_sphingolipid_panel()`, which still draws the supplementary copy at
its own size.

Red `#e54141` and blue `#4173d8` are the only colours on the page. In 3A and in the upper half of
3F they are the sex a lipid is biased towards; in 3B, 3C, 3E and 3G they are the sex a gene is
biased towards, read for every arm from one call to `arm_gonadal_colours()`, so 3E and 3G cannot
disagree about an arm. The key is written as coloured words in 3B and 3F, in the same wording
both times. Greys carry everything that is not one of those two things.

## What each panel shows, and what it reads

- **3A** The sphingolipid sex effect by inferred N-acyl chain length, mouse liver beside human
  plasma, from `TableS3b_human_plasma_lipidome_comparison.csv` (Workflow 19). Drawn by
  `plasma_sphingolipid_panel()` in `scripts/reports/cohort_panels_plasma.R`.
- **3B** The chain-length and saturation enzyme panel by substrate group, coloured by gonadal sex
  bias. **3C** The same enzymes under male gonadectomy. Both call `ep_fits()` and `ep_table()` in
  `scripts/workflows/26_enzyme_panel.R`, so the fit is Workflow 26's own rather than a stored copy.
  The four knockdown arms the figure follows are emphasised where the panel contains them; Sgms1
  is a head-group enzyme and is not one of the panel's enzymes, which the script asserts.
- **3D** The design of the CSB334 round: arms, wells, replicate sets, sequenced libraries and
  lipids tested. Every number is counted at draw time from
  `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`, the CSB334 gene count matrix and the released
  knockdown tables, and the script stops if the three disagree. The arm ordered against Elovl3 is
  drawn as an Elovl1 knockdown, the naming used in Table S15 and in the supplement.
- **3E** How far each of the four arms was knocked down, from the paired RNA-seq, with each gene
  name coloured by the sign of its own hepatocyte gonadal effect
  (`pseudobulk/ttop_full_long.csv`, Workflow 02).
- **3F** The knockdown effect by N-acyl chain length drawn over the in vivo sex effect, from the
  two chain-specificity series (Workflow 07).
- **3G** The knockdown effect by lipid class for every fitted species, with the three prespecified
  sets marked, from the knockdown source data and prespecified tests (Workflow 07). Each row is
  drawn in the gonadal colour of the gene it knocks down, and the siRNA name in the strip is the
  coloured word that states it; the set the row tests is named under it in black, so the colour
  cannot be read as a claim about the lipids. A set marked in a row that is not its own test - the
  C16:0 N-acyl sphingolipids are marked in the Sgms1 row as well as in the Cers6 row - is drawn in
  a dark grey underneath, so only the set the row is about is in colour.

## Checks the scripts enforce

- The enzyme panel still holds 89 expressed enzymes, 26 of them sex-biased, and does not contain
  Sgms1.
- The chain-length series stays inside the axis the panel draws.
- The three prespecified sets keep their species counts, and the plotted set keeps its size.
- Every colour 3G draws is one of the two gonadal colours or one of its two greys, and every arm
  it colours is sex-biased in hepatocytes at BH < 0.05.
- 3A's one-line x axis title is narrower than the plotting area it sits under.
- No placed label overlaps a marker or another label; point jitter is drawn under a fixed seed, so
  re-running reproduces the committed pages byte for byte.
- For 3D: no pictogram is distorted, no label is an arm name, and Elovl3 is never drawn.

## Running them

```
Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=results/runs/figure3_panels
Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=results/runs/figure3_panels
```

Without `--output` each script writes its pages into `results/figure_panels/Figure3/`, the
committed panel shelf.
