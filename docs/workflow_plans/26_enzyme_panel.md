# Workflow 26 · Chain-length and saturation enzyme panel

The manuscript ("Gonadal sex shapes a coordinated gene-lipid programme in
hepatocytes") and the reviewer letter (major point 5; R1.12) score an a priori
panel of 97 enzymes that set acyl-chain length and saturation. Workflow 26
produces [Figure S10A–C](../../results/current_panels.md#figs10a) and the panel
component of Table S15; the knockdown component of Table S15 is
[Workflow 07](07_validation_experiments.md#enzyme-knockdown-lipidomics-figure-s11cd)
`--enzyme-kd-only`.

Run [Workflow 26](../../scripts/workflows/26_enzyme_panel.R) from the repository root.

## Inputs

| Input | Content |
| --- | --- |
| `data/RNA/enzyme_panel/enzyme_panel_97_list.csv` | The 97 genes and their five groups, with the as-run t, FDR and calls of the November 2026 analysis kept for comparison |
| `data/RNA/cell_type_counts/fcg_cell_types/` | Raw counts of the FCG cell-type pseudobulks, 43 mice × 5 cell types ([counts-only exports](../PSEUDOBULK_CSV_INPUTS.md#counts-only-cell-type-exports)) |
| `data/RNA/cell_type_counts/gdx_cell_types/` | Raw counts of the gonadectomy cell-type pseudobulks, 22 vehicle mice × 5 cell types |
| `results/current/02_…/pseudobulk/ttop_full_list.RData` | Workflow 02 scaled-expression hepatocyte fit, reported beside the voom fit |
| `results/current/02_…/gh_stat5_public_reanalysis/tables/fcg_vs_gh_stat5_genes.csv` | Workflow 25 GH-pulse responsiveness, for the panel-level GH test |

## Fits

The panel is scored on limma-voom fits of raw counts, as in the analysis behind
the manuscript, not on the Workflow 02 scaled-expression fit:

- **Sex bias.** FCG hepatocytes, 43 mice. edgeR `filterByExpr(group = gonad)`,
  TMM (`keep.lib.sizes = FALSE`), voom, `~ gonadal_type`, coefficient Testes.
  "Expressed in hepatocytes" means passing that filter (13,827 genes); "sex-biased"
  means BH FDR < 0.05. The 8 panel enzymes that fail the filter were not tested:
  Table S15 leaves their `sex_biased` empty (NA), distinct from the 63 tested non-hits.
- **voom trend pinned.** `voom(span = 0.5, adaptive.span = FALSE)`; `adaptive.span`
  is passed only when the installed limma has it. Newer limma releases default to an
  adaptive span, which under limma 3.68.5 gave 4,011 background hits and a GDX
  reversal p of 2.1e-8. Pinned, limma 3.62.2 gives 4,005/13,827 and p = 1.94e-8,
  and `--validate-only` checks both counts exactly.
- **Male gonadectomy.** GDX hepatocytes, 22 vehicle mice, same steps,
  `~ 0 + group`, contrast `m_g_v − m_s_v`.
- **Cell types.** Mean `log2(CPM + 1)` over the 43 FCG mice in each of five cell
  types, CPM on each profile's library size.

## Results (run 12 December 2026)

| Claim | Value |
| --- | --- |
| Panel, expressed, sex-biased | 97, 89, 26 (29.2%) |
| Background among expressed genes | 4,005 / 13,827 (29.0%); panel vs rest OR 1.01, p = 1.00 (conditional MLE) |
| Sex-biased by step | elongation 7/14, desaturation 2/8, de novo 1/5, sphingoid base and N-acyl 2/11, acyl-CoA pool 14/51 |
| Elongation excess | OR 2.45, p = 0.135 against all other expressed genes (letter: "2.45, p = 0.14"); OR 2.91, p = 0.105 against the rest of the panel |
| Concentration in any one group | permutation chi-square across the five substrate-preference groups, p = 0.438 (100,000 permutations of the sex-bias labels, seed 1; manuscript "p = 0.44"). Added 12 December 2026: no code had produced the manuscript value |
| Gonadectomy reversal, 26 sex-biased enzymes | Pearson r = −0.859, p = 1.9 × 10⁻⁸; 22 of 26 change sign; GDX FDR < 0.05 for Elovl3 and Acnat2 only |
| Highest expression in hepatocytes | 53 of 89; Cers6 highest in immune cells |
| GH-pulse responsive (Workflow 25) | 7 of 26 sex-biased vs 7 of 61 other expressed; OR 2.84, p = 0.109 (letter: p = 0.109) |
| Cers5 | t = 1.64, FDR = 0.23 (manuscript: 1.63, 0.23) |

The voom t-values agree with the as-run panel to within 0.11 (median 0.004);
membership and every call are identical.

## Vulnerabilities and notes for the text

- **Two fits are quoted.** The manuscript's calls and Figure S10A use the voom
  fit. The letter's t-values for named enzymes (Acot3 −10.19, Acot4 −10.94,
  Cers6 −9.61, Elovl1 5.48, Elovl3 8.45, Scd1 2.82, Sgms1 −6.35, Ugcg −5.48) are
  the Workflow 02 scaled-expression fit. On voom these are Acot3 −12.93, Acot4
  −11.40, Cers6 −9.46, Elovl1 5.31, Elovl3 8.27, Scd1 2.78. The fits also differ
  on calls: on the scaled fit Elovl5 and Hacd3, which the manuscript names as
  female-biased, are not significant (FDR 0.074 and 0.068). `TableS15_enzyme_panel.csv`
  carries both fits for every enzyme.
- The 29.0% background is the voom fit's expressed genes. The Workflow 02 scaled
  fit tests all 20,123 genes, of which 4,103 (20.4%) are significant; setting the
  panel's 26 of 89 against that rate mixes the two fits and makes the panel look
  enriched (OR 1.62, p = 0.047 in the 8 December backlog report). The manuscript's
  like-for-like comparison (OR 1.01, p = 1.00) is the one to quote.
- The gonadectomy reversal is −0.875 if the scaled-fit sex t is used instead.

## Rerun and outputs

```sh
Rscript scripts/workflows/26_enzyme_panel.R --validate-only
Rscript scripts/workflows/26_enzyme_panel.R --output=results/runs/workflow26_enzyme_panel_DATE
```

`--validate-only` fits both cohorts and stops unless every value above that the
documents cite reproduces, membership and calls match the as-run panel and the
voom t-values stay within 0.11 of it. It writes nothing and takes under 10 seconds.
Packages: edgeR, limma, digest, jsonlite, ggplot2, ggrepel, svglite, ragg.

Outputs: `tables/TableS15_enzyme_panel.csv` (97 rows: both fits, gonadectomy
effect, mean expression per cell type, highest cell type),
`tables/enzyme_panel_statistics.csv`, `tables/enzyme_panel_cited_values.csv`,
`panels/FigureS10{A,B,C}.{pdf,svg,png}`, `source_data/FigureS10{A,B,C}.csv`,
`input_provenance.csv` and `session_info.txt`. The 12 December 2026 run is
published at `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/`.
The panels are plain renders of the source data; they are not promoted to
`results/figure_panels/`.
