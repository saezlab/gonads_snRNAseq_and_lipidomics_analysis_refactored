# Workflow 18 · FCG gonad × chromosome

The December manuscript uses [Figure S1H](../../results/current_panels.md#figs1h) in
**Sexual dimorphism in hepatic lipid homeostasis is driven by gonadal sex** and
[Figure S4A](../../results/current_panels.md#figs4a) in
**Sexual dimorphism in hepatocyte gene expression is driven by gonadal sex**.
Both sections cite [Table S4](../../results/current_panels.md#tables4). The reviewer
response uses the formal interaction and within-chromosome concordance.

## Inputs and fit

Port of James's `figure_s2.R` (S1H) and `figure_s7.R` (S4A) from the 3 December
revision handoff. Run [Workflow 18](../../scripts/workflows/18_fcg_gonad_chromosome.R)
from the repository root. It reuses the whole-cell data loaders and matching
rules from [Workflow 02](02_fcg_pseudobulk_analysis.md) and
[Workflow 03](03_fcg_lipidomic_analysis.md).

| Assay | Input | Effect unit |
| --- | --- | --- |
| Liver lipidomics | `../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`, log2 transformed | Difference in log2 intensity |
| Hepatocyte pseudobulk | `data/RNA/scaled_RNA_{1,2,3}.csv`, Hepatocytes columns | Difference in scaled expression |
| Matched sample roster | `data/Suppl_Table_1_OverviewData.xlsx` and `data/RNA/meta_data_df.csv` | 43 mice, with 10 XXO and 11 each in XXT, XYO and XYT |

Every feature in the two input matrices enters the fit. RNA and lipid columns
are aligned by normalized mouse ID with a one-to-one check of group, gonad and
chromosome. The models run independently by assay. Fitting uses limma
`lmFit` and default `eBayes` on `~ gonad * chromosome`, with sum coding
Ovaries/XX +1 and Testes/XY −1. The displayed terms are:

| Term | Reported effect | Positive direction |
| --- | --- | --- |
| Gonad | `((XXT − XXO) + (XYT − XYO)) / 2` | Higher in testes, equally averaged across XX and XY |
| Chromosome | `((XYO − XXO) + (XYT − XXT)) / 2` | Higher in XY, equally averaged across ovaries and testes |
| Interaction | `(XYT − XYO) − (XXT − XXO)` | Larger testes-minus-ovaries effect in XY |

The first two coefficients are multiplied by −2 and the interaction by +4.
Only the main-effect t-statistics change sign. An independent four-cell limma
fit validates coefficients, moderated t, p and degrees of freedom. It also
supplies the separate XXT−XXO and XYT−XYO effects and moderated t-statistics.
BH adjustment runs within each term and assay. The points use the
nominal p-value for the y term. The dashed guides mark its two-sided p = 0.05
threshold. The S4A chromosome axis uses a signed pseudo-log scale.

## Rerun and outputs

```sh
Rscript scripts/workflows/18_fcg_gonad_chromosome.R --output=results/runs/revised_fcg_factorial
Rscript scripts/workflows/18_fcg_gonad_chromosome.R --validate-only
```

Use a fresh destination for the render. Validation fits both models and
cross-checks both parameterizations in memory. The public split CSVs, lipid
matrix and shared metadata supply the models. Packages are limma, readr, readxl, dplyr, ggplot2,
ggrepel, patchwork, scales, digest, jsonlite, and svglite.

- `01_gonadal_sex_and_hepatic_lipid_homeostasis/panels/FigureS1H.pdf`
- `02_gonadal_sex_and_hepatocyte_gene_expression/panels/FigureS4A.pdf`
- `supplementary_tables/TableS4.csv` with one row per assay and feature,
  residual SD before moderation and all five contrasts. The two panels use the main-effect and interaction
  columns from this same table.
- `supplementary_tables/TableS4_summary.csv` and
  `TableS4_within_chromosome_concordance.csv` in the same directory. The latter
  gives Pearson r across the within-chromosome estimates and across their
  moderated t-statistics, for all features and for features with gonadal main-effect q < 0.05.
- `samples.csv`, `input_sha256.csv` and `sessionInfo.txt` record roster,
  input hashes, and software.

The 12 December 2026 run's tables, roster and hashes are published at
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/`,
so Table S4 (including the Sult5a1 and Zap70 interaction hits) is tracked. The
panels are not copied there; the canonical renders stay in `results/figure_panels/`.

## December manuscript reconciliation

- Since the 22 December 2026 deduplication the lipid fit has 1,069 species: 646
  gonadal main-effect hits, one chromosome hit and no interaction hit at BH
  q < 0.05, with 503 hits within XX (`TableS4_summary.csv`).
- Before it, the lipid fit reproduced 1,254 species, two chromosome main-effect hits and
  zero interaction hits at BH q < 0.05. It gave 744 gonadal main-effect hits.
  The 565 in the reviewer response matches the number of within-XX gonadal hits
  in this run. These counts identify different tests.
- James's supplied S4A scaled-expression fit contains 20,123 genes and yields
  two interaction hits at BH q < 0.05, Sult5a1 and Zap70. It gives 4,069 gonadal
  main-effect hits. The 3 December manuscript and reviewer response describe
  14,245 genes, one interaction hit and 2,409 gonadal main-effect hits. The
  supplied handoff lacks an input matrix, fit or filter specification that
  reproduces that feature universe. Use the workflow's saved values for this
  version of S4A and Table S4.
- The scaled-expression fit includes 519 genes with an exact zero residual
  SD before moderation. This produces limma's zero-variance warning.
  Sult5a1 and Zap70 both have positive unmoderated residual SD.
- The concordance result depends on assay, feature subset and effect statistic.
  For the gonadal main-effect BH subset, the correlations of moderated t are
  0.978 for lipids and 0.906 for hepatocyte genes. Table S4 records the exact
  values, both denominators and both statistics.
- The data and contrast family for the original 02/03 pairwise analyses remain
  documented in their own plans.
