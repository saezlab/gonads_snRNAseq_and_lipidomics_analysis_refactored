# The expanded lipid-structure enzyme panel

Written by `Rscript scripts/workflows/26_enzyme_panel.R --panel=expanded --output=DIR`, 26 December
2026. The sibling `enzyme_panel/` holds the same workflow's run on the a priori 97-enzyme panel,
which is the one the present manuscript text reports; nothing there is changed by this directory.

## What this panel is

366 genes that could feasibly have contributed to the structural sex differences of Figure 1 —
the class-level differences of Figure 1D and the acyl chain length and double-bond differences of
Figures 1E–1H. It was defined in December 2026, **after** the results of the a priori panel were
known, so it is not a prespecified list and is not reported as one. The rule, the Gene Ontology
terms it reads and the Figure 1 feature each term serves are in
[`data/RNA/enzyme_panel/`](../../../../data/RNA/enzyme_panel/README.md);
`enzyme_panel_expanded_go_terms.csv` carries the terms and `enzyme_panel_expanded_list.csv` the
genes.

## Files

| File | Content |
| --- | --- |
| `tables/TableS15_enzyme_panel.csv` | 366 rows. The first columns are the panel's definition — the functional category, `in_original_97`, and for every gene the rule admitted the Gene Ontology term that admitted it with its name and size, the lipid-enzyme-activity flag and the annotation release. The rest are the results: hepatocyte expression, gonadal sex bias on both fits, the male gonadectomy effect, mean expression in the five cell types and the cell type each gene is highest in |
| `tables/enzyme_panel_statistics.csv` | Every statistic, for the whole panel and separately for the original 97 and for the 269 genes added |
| `tables/enzyme_panel_cited_values.csv` | The published values of the a priori panel, reproduced on the a priori panel, which the run checks before it scores this one |
| `panels/enzyme_sex_bias_by_group.pdf` | The grouped sex-bias plot by category |
| `panels/enzyme_gonadectomy_reversal.pdf` | The gonadectomy reversal of the sex-biased enzymes |
| `panels/enzyme_hepatocyte_expression.pdf` | The hepatocyte expression map, set on its side and broken into columns, with an open mark on each gene whose mean expression is highest in another liver cell type; this is the page committed as [Figure S7B](../../../figure_panels/FigureS7/) |
| `source_data/` | One CSV per panel, plus the tested-gene background, the category counts and the highest cell type. `enzyme_hepatocyte_expression.csv` keeps all five cell types even though only hepatocytes are drawn |

## Headline statistics, beside the a priori panel

| | a priori 97 | expanded 366 | the 269 added |
| --- | --- | --- | --- |
| Genes | 97 | 366 | 269 |
| Expressed in hepatocytes | 89 | 324 | 235 |
| Sex-biased (BH q < 0.05) | 26 (29.2%) | 97 (29.9%) | 71 (30.2%) |
| Against the 28.97% background | OR 1.01, p = 1.00 | OR 1.05, p = 0.71 | OR 1.06, p = 0.66 |

The conclusion does not change: neither the a priori panel nor the expanded panel is enriched for
gonadal sex bias relative to all expressed hepatocyte genes.

Where the enzymes are highest, which `enzyme_hepatocyte_expression` marks and Table S15's `highest_cell_type` column
records: 148 of the 324 hepatocyte-expressed genes are highest in hepatocytes, 91 in immune cells,
41 in endothelial cells, 26 in cholangiocytes and 18 in stellate cells. On the a priori panel it is
53 of 89, and on its 26 sex-biased enzymes 20 of 26. *Cers6* is highest in immune cells on either
panel.

One statistic does change its significance. The growth-hormone-pulse test is 19 of 92 sex-biased
against 25 of 223 other expressed genes on the expanded panel — sample odds ratio 2.06, Fisher
p = 0.033 — where on the a priori panel it is 7 of 26 against 7 of 61, odds ratio 2.84, p = 0.109.
The effect is slightly smaller and the test much better powered. Because this panel was defined
after the results were known, that p value is not evidence of the same standing as the a priori
panel's, and the manuscript does not report it.
