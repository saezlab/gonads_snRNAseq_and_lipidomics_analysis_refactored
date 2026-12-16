# CF453 chronic Western diet cohort: per-mouse inputs

F1 hybrid mice (*M. m. castaneus* mothers × C57BL/6J fathers), standard or Western diet for 32 weeks,
n = 7 per sex and diet (28 mice). The files here feed Workflow 19 `--cohort=cf453` (Figure 6B, 6C and 6E plots and
S24A) and the Figure 6D histology tiles.

| File | Content |
| --- | --- |
| `Mouse_phenotypes.csv` | Per-mouse phenotype table (the `Mouse_phenotypes` sheet of the handoff workbook `Supplementary_file_1.xlsx`): composite pathology score, body weight, absolute liver weight (missing for one female WD mouse) and the individual histopathology scores. |
| `Supplementary_file_1.csv` | The same table as exported earlier; kept because `scripts/figures/figure_s24.R` reads it. |
| `reprocessed/` | Nuclei behind Figure 6 and S24A since 16 December 2026, from `scripts/reports/cf453_reprocessing.R`: cell type per nucleus (`nuclei.csv.gz`, 345,861), zonation scores of the hepatocytes (`zonation_score_per_nucleus.csv.gz`, 272,037), marker detection, cluster names and removed clusters. |
| `cell_metadata.csv`, `qc_cells_per_sample.csv`, `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv` | The same information with the collaborator's original labels. Kept for comparison. |
| `mt_score_genes.csv` | Ensembl IDs of the 28,857 genes allowed in the mitochondrial gene score (the genes of the collaborator's merged object). Read by `scripts/reports/cf453_reprocessing.R`. |
| `histology/cf453_histology_panel.png` | Representative liver per group (F-SD, F-WD, M-SD, M-WD): whole liver on 5 mm grid paper, H&E and Sirius Red, 600 dpi. Scale bars, 100 µm. Added 15 December 2026. |

Histopathology (H&E and Sirius Red) was scored by Tanja Poth (Center for Model System and Comparative
Pathology, Institute of Pathology, Heidelberg University Hospital), as described for the composite score
in `Mouse_phenotypes.csv`.

Figure 6D (artwork, assembled by hand) uses all three rows. `scripts/reports/cf453_histology_tiles.py` cuts
the twelve tiles unchanged (`Figure6D_{Live,HE,SiriusRed}_{group}.png`) into
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_phenotype/histology/`. The same images appear
in the companion CF453 manuscript (Lee, Cleland et al.); if that is published first, cite it in the 6D legend.
