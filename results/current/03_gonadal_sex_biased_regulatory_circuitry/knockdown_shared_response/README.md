# Figure S16D source data: shared and target-specific knockdown response

Workflow 19 `--cohort=assays --panels=S16D`, run on 13 December 2026 from the
tracked April 2025 counts
(`data/RNA/primary_hepatocytes/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv`)
and CSB336 counts
(`data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv`).
The panel files in `results/figure_panels/FigureS16/` are unchanged by this run
(PNG and SVG are byte-identical).

Blocked limma-voom fits each targeting siRNA against the Neg2 control siRNA:
16,351 genes for the April round.

- `FigureS16D_classifications.csv.gz`: every gene × knockdown for both rounds
  (logFC, t, P, BH FDR and the shared/specific category). This is the
  full per-gene result for the five April knockdowns (Cyp2b9, Cyp2c38, Cyp2d9,
  Sult3a1, Mtmr11) and for CSB336.
- `FigureS16D_april_knockdown_summary.csv`: per April knockdown, the genes
  tested and the genes at FDR < 0.05 (7,304–10,776 of 16,351), the
  correlation with the shared component (r = 0.74–0.88), the median log2FC of
  six interferon genes (+0.92 Cyp2c38 to +1.61 Cyp2b9), the target-specific
  genes (FDR < 0.05 and more than 1 log2 unit from the shared component: Cyp2c38
  97, Mtmr11 173, Sult3a1 431, Cyp2d9 764, Cyp2b9 803), and the target's own
  log2FC (Cyp2c38 −2.87; the Cyp2b9 siRNA raises Cyp2b9, +0.59).
- `FigureS16D_april_pairwise_correlation.csv`: log2FC correlation between the
  April knockdowns, mean r = 0.556.
- `FigureS16D_april_lipid_enzymes.csv`: Cers6, Sgms1, Ugcg, Elovl1, Sptlc2,
  B4galt5, Cyp2a4, Cyp2a5, Cyp2c29 and Cyp2c37 in each April knockdown.
- `FigureS16D_counts.csv`, `_markers.csv`, `_cyp2c_family.csv`, `_rosters.csv`:
  the plotted values and the sample rosters.
- `FigureS16D_cyp2c_points.csv`: the points on the Cyp2c bars, log2 CPM of the
  Cyp2c38 well minus the Neg2 well of the same replicate set. The four sets are
  transfections of one hepatocyte preparation. The bar is the blocked limma-voom
  estimate; the mean of the points is within 0.05 log2 of it for every gene.

The shared component of a gene is its mean log2FC over the five April
knockdowns (`assay_april_shared_component()` in
`scripts/reports/cohort_panels_assay_responses.R`).
