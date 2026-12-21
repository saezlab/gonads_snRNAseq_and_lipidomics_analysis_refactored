# Nuclei versus whole cells (21 December 2026)

Written by `scripts/reports/sorted_rnaseq_nuclei_crossval.R`: are the snRNA-seq zonation and its sex-dependence
reproduced in whole hepatocytes separated by zone? Whole-cell references: Oskar's TFN29 magnetically sorted
PC/PP fractions (5 male, 5 female wild-type) and FACS-sorted hepatocytes (Ben-Moshe et al. 2019, `ref_lfc` of
the Figure S21C table). Nuclei: Table S10 contrasts and the 173 Table S13 genes. Positive = pericentral.

| File | Content |
| --- | --- |
| `nuclei_vs_sorted_summary.csv` | correlations, slopes and sign agreement per comparison and gene set |
| `nuclei_vs_sorted_per_gene.csv` | per-gene nuclei and sorted estimates |

Headline (reviewer letter, Reviewer 2 point 3): 629 genes with FACS |log2FC| > 1: 94% same direction in nuclei,
r = 0.85. Magnetic sort: 86% of the 1,617 genes zonated (q < 0.05) in both agree. Sex x zone for the 140 of
173 genes measured in the sorted fractions: 80% same direction, rho = 0.69; 17 of the 19 with sorted p < 0.05
agree (Hsd3b5 and Mup7 do not).
