# Elovl3, Cers6, Mtmr11 and Fads2 in FCG hepatocytes (Figure 5K)

Written by `scripts/reports/figure_5k_lipid_enzymes.R`. Method:
[workflow 05 plan](../../../../docs/workflow_plans/05_zonation_analysis.md#figure-5k-four-lipid-enzymes-beside-the-lipids-of-figure-5j).

| File | Content |
| --- | --- |
| `tables/lipid_enzyme_zonation_stats.csv` | Testes minus ovaries for the four genes, on the log2 pericentral expression (`log2_CPM_PC`) and on log2(PC / PP) (`log2_PC_PP`): group means, two-sided equal-variance t test over 43 mice, and `FDR`, BH over the genes with a mean of at least 2 counts per million. `drawn` marks the comparison shown |
| `tables/lipid_enzyme_zonation_points.csv` | Both measures for every mouse, and `drawn`, the value plotted: for *Elovl3* and *Cers6* the log2 pericentral expression in SD about the mean of all mice, for *Mtmr11* and *Fads2* log2(PC / PP) |
| `input_sha256.csv` | The two inputs and their SHA-256 |
