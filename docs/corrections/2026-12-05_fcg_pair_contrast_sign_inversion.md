# Inverted sign of three FCG pair contrasts

- **Found:** 2026-12-05. Root cause traced the same day.
- **Fixed in:** `3c7a135` ("Fix the inverted FCG pair contrasts by naming contrast groups").
- **Present on `main`:** yes, up to and including `38db275`.

## What was wrong

`scripts/config/contrasts.R` defined `XXT_vs_XXO`, `XYT_vs_XYO` and
`XYO_vs_XXO` as numeric design positions. The positions assumed the group order
XXO, XXT, XYO, XYT, as the file's own comment said. `runLimma()` builds the
design from `factor(condition, levels = unique(condition))`, i.e. order of first
appearance, which is XXO, XYT, XYO, XXT in both the RNA and the lipid arm. The
three contrasts were therefore stored as XXO − XXT, XYO − XYT and XXO − XYO,
under labels that say the opposite.

Magnitudes, p values and FDRs were correct. Only the sign was inverted.
`Testes vs Ovaries`, `XY vs XX` and `XYT vs XXT` were correct.

## How it was found

Known sex-biased genes had the wrong sign in the gonad contrasts at a fixed
chromosome background. Hepatocytes, `ttop_full_long.csv` on `38db275`:

| gene | Testes vs Ovaries | XXT vs XXO (stored) | XYT vs XYO (stored) |
|---|---|---|---|
| Elovl3 (male-biased) | +2.60 | −2.41 | −2.79 |
| Cyp2b9 (female-biased) | −2.92 | +2.85 | +2.98 |

In the lipids, `XXT vs XXO` and `XYT vs XYO` are testes-minus-ovaries
comparisons, so their t statistics should correlate strongly and positively with
`Testes vs Ovaries`. They correlated at −0.990 and −0.991 (n = 1,254 lipids).

## Affected

- RNA: `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/`:
  `ttop_full_list.RData`, `ttop_full_long.csv`, `tval_full_df.{RData,csv}`,
  pathway and TF scores and heatmaps, and the 15 volcanoes for the three
  contrasts.
- Lipids: `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/`:
  `ttop_full_list.RData`, the lipid-class enrichment scores and the three
  contrast volcanoes.
- **Table S1** (`TableS1_FCG_lipids_as_run.csv`): the three columns were
  inverted. No script produced this table before the fix.
- Figures S1D and S7B: their renderers flipped the stored sign to compensate.
  The plotted panels were correct and are unchanged after the fix, which removes
  the compensating flip.

According to the fixing commit, every other consumer reads only
`Testes vs Ovaries`.

## Fix and checks

Each contrast now names its groups (first minus the rest). `makeContrastsAlt()`
matches those names against the design columns, so the sign no longer depends
on sample order. Workflows 02 and 03 were rerun into
`results/runs/contrast_fix_20261209`. The three contrasts flip exactly, with
identical magnitudes and p values, in every cell type and in the lipids. The
other three contrasts are unchanged. The outputs were promoted to
`results/current/`, and `docs/provenance/result_layout_20261120.csv` records
the new hashes, keeping each original hash in `prior_sha256`. Workflow 02 now
writes `ttop_full_long.csv` and Workflow 03 writes Table S1.

## Outside the repository

Any copy of Table S1 exported before 2026-12-09 has the three columns inverted
and must be re-exported from Workflow 03.
