# Workflow 26 · Chain-length and saturation enzyme panel

The manuscript ("Gonadal sex shapes a coordinated gene-lipid programme in
hepatocytes") and the reviewer letter (major point 5; R1.12) score apanel of 97 enzymes that set acyl-chain length and saturation. Workflow 26
produces [old Figure 2E](../../results/current_panels.md#old_fig2e) and
[Figure S7A](../../results/current_panels.md#figs7a), and the panel
component of Table S15; the knockdown component of Table S15 is
[Workflow 07](07_validation_experiments.md#enzyme-knockdown-lipidomics-figure-s8c)
`--enzyme-kd-only`.

Run [Workflow 26](../../scripts/workflows/26_enzyme_panel.R) from the repository root.

## Inputs

| Input | Content |
| --- | --- |
| `data/RNA/enzyme_panel/enzyme_panel_97_list.csv` | The 97 genes and their five groups, with the as-run t, FDR and calls of the November 2026 analysis kept for comparison |
| `data/RNA/enzyme_panel/enzyme_panel_expanded_list.csv` | The expanded 366-gene lipid-structure panel in eight groups, read instead when `--panel=expanded` is given ([panel README](../../data/RNA/enzyme_panel/README.md)) |
| `data/RNA/cell_type_counts/fcg_cell_types/` | Raw counts of the FCG cell-type pseudobulks, 43 mice × 5 cell types ([counts-only exports](../PSEUDOBULK_CSV_INPUTS.md#counts-only-cell-type-exports)) |
| `data/RNA/cell_type_counts/gdx_cell_types/` | Raw counts of the gonadectomy cell-type pseudobulks, 22 vehicle mice × 5 cell types |
| `results/current/02_…/pseudobulk/ttop_full_list.RData` | Workflow 02 scaled-expression hepatocyte fit, reported beside the voom fit |
| `results/current/02_…/gh_stat5_public_reanalysis/tables/fcg_vs_gh_stat5_genes.csv` | Workflow 25 GH-pulse responsiveness, for the panel-level GH test |

The tracked `enzyme_panel/figure_script_source_data/TableS15_enzyme_panel_figure_s10.csv`
under section 03 is a verification input. Match the 97 genes by name and check
all supplied columns after rounding t, logFC and mean expression to three decimal
places and FDR to three significant figures. Preserve full precision in the output.
Use a fixed voom span of 0.5 in both fits and disable adaptive span where supported.

## Figure 2F: the eight classes in RNA and protein

`scripts/reports/figure_2_enzyme_class_tests.R` refits the hepatocyte RNA t of the expanded panel, requires it to equal
the saved one, takes the protein t Workflow 02 saved for the TMT proteome, and writes
`source_data/Figure2F_enzyme_class_points.csv` (324 enzymes in RNA, 219 in protein) and
`source_data/Figure2F_enzyme_class_tests.csv`. It asks two different questions per class: is the class different from
the other genes of the layer (camera, correlation estimated per class), and is its mean t different from zero (roast,
99,999 rotations). BH runs over the eight classes within a layer. No class differs from the other genes; against zero,
five classes lean female in RNA, and in protein desaturation leans female and storage and mobilization male. So "no
class stands out" holds and "no sex difference in any class" does not. `scripts/reports/figure_2_class_panel.R` draws
Figure 2F from the points.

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

## The expanded panel (`--panel=expanded`)

`--panel=expanded` scores a second, wider list of 366 lipid-structure genes in
eight groups, built from Gene Ontology by
[`scripts/maintenance/build_enzyme_panel_expanded.R`](../../scripts/maintenance/build_enzyme_panel_expanded.R)
and documented in [the panel README](../../data/RNA/enzyme_panel/README.md). Its
scope is set by Figure 1: a gene qualifies if it could feasibly have contributed
to the class abundances of Figure 1D or the acyl-chain length and saturation of
Figure 1E–1H. It was defined in December 2026, after the results of the original
panel were known, so it is **not a stated list** and must not be described
as one. The 97 are kept unconditionally and keep their published group; the
`in_original_97` column separates the two halves.

Whichever panel is selected, the run scores the original 97 first and stops
unless every published value still reproduces, so the expanded run cannot drift
from the manuscript's numbers unnoticed. The expanded run's Table S15 carries the
definition columns (`in_original_97`, `selection`, `go_term`, `go_term_name`,
`go_term_genes`, `lipid_enzyme_activity`, `annotation_release`) after `group`,
and drops the as-run comparison columns, which exist only for the 97.

| Claim | original 97 | expanded 366 | the 269 added |
| --- | --- | --- | --- |
| Expressed in hepatocytes | 89 | 324 | 235 |
| Sex-biased (BH q < 0.05) | 26 (29.2%) | 97 (29.9%) | 71 (30.2%) |
| vs the 29.0% background, conditional-MLE OR, p | 1.01, p = 1.00 | 1.05, p = 0.710 | 1.06, p = 0.664 |

**Widening the panel does not make it enriched for gonadal sex bias.** Other
expanded-panel values: sex-biased by group — de novo 2/10, elongation 10/23,
desaturation 3/12, sphingoid 11/47, acyl-CoA 17/62, head group 36/112, storage
11/30, remodelling 7/28; substrate-group permutation chi-square p = 0.668;
gonadectomy reversal r = −0.804 over the 97 sex-biased genes, 81 changing sign,
GDX FDR < 0.05 for Abcd2, Acnat2 and Elovl3; highest in hepatocytes 148 of 324.
The one statistic whose significance changes is the GH-pulse test: 19 of 92
sex-biased versus 25 of 223 other expressed, sample OR 2.06, p = 0.033, against
OR 2.84, p = 0.109 on the 97-enzyme panel.

The expanded run is published at
`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel_expanded/`.
Figures old 2E and S7A and the mediation, chromatin and zonation analyses still read
the 97-enzyme panel; only Figure S7B is drawn from the expanded one.

## Vulnerabilities and notes for the text

- **Two fits are quoted.** The manuscript's calls and Figure S7A use the voom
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
Rscript scripts/workflows/26_enzyme_panel.R --panel=expanded --output=results/runs/workflow26_expanded_DATE
```

`--validate-only` fits both cohorts and stops unless every value above that the
documents cite reproduces, membership and calls match the as-run panel and the
voom t-values stay within 0.11 of it. It writes nothing and takes under 10 seconds.
Packages include edgeR, limma, digest, jsonlite, ggplot2, ggrepel, svglite, dplyr, tidyr, withr and patchwork.

Outputs: `tables/TableS15_enzyme_panel.csv` (97 rows: both fits, gonadectomy
effect, mean expression per cell type, highest cell type),
`tables/enzyme_panel_statistics.csv`, `tables/enzyme_panel_cited_values.csv`,
three pages under `panels/` and their tables under `source_data/`,
`input_provenance.csv` and `session_info.txt`. The 12 December 2026 run is
published at `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/`.
The original renders there document the December run.
`enzyme_sex_bias_by_group` is the grouped plot, which labels nine
genes; `enzyme_gonadectomy_reversal` labels all 26 FCG-selected genes; `enzyme_hepatocyte_expression` is the
expression map. Only the last is used for assembly, as the committed
[Figure S7B](../../results/figure_panels/FigureS7/). That page draws
**hepatocyte expression alone**, one tile per gene, and is laid out for the
number of genes it is given: one row per gene with the name read horizontally,
and as many columns as the 612 pt supplementary page holds, which makes the
page as short as it can be. The other four cell types are not drawn, but the
one comparison the manuscript makes across them is kept — a gene whose mean
expression is highest in another liver cell type carries an open mark beside
its tile, and the cell type itself stays in `enzyme_hepatocyte_expression_highest_cell_type.csv`,
in the full five-cell-type `enzyme_hepatocyte_expression.csv` and in Table S15. On the expanded
panel the page is 508 × 460 pt in seven columns, with 176 of the 324 genes
marked as highest elsewhere. The script stops rather than drop below the 7 pt
type floor, overflow the page or spill onto a second one. Figures old 2E
and old 3C are redrawn at their main-figure size by
`scripts/reports/sphingolipid_chain_length_panels.R`, which calls this
workflow's own fit rather than a stored copy
(see [Figure 2](figure_2_sphingolipid_chain_length.md)). Deterministic jitter
only affects horizontal display positions.

The source exports also include `enzyme_sex_bias_by_group_background.csv` (all 13,827 tested
genes with panel membership and BH calls), `enzyme_sex_bias_by_group_counts.csv`
and `enzyme_hepatocyte_expression_highest_cell_type.csv`. The Fisher comparison is 26 hits and
63 non-hits versus 3,979 hits and 9,759 non-hits. Eight untested enzymes
retain missing calls. The catalog links this workflow's enzyme-panel pages to
TableS15a and Workflow 07's knockdown pages to TableS15b. These identifiers
distinguish the two producers within Table S15.
