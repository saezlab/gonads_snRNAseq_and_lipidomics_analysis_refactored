# CF453 chronic Western diet cohort: per-mouse inputs

F1 hybrid mice (*M. m. castaneus* mothers × C57BL/6J fathers), standard or Western diet for 32 weeks,
n = 7 per sex and diet (28 mice). The files here feed Workflow 19 `--cohort=cf453` (Figure 6A plots and
S24A) and the Figure 6A histology tiles.

| File | Content |
| --- | --- |
| `Mouse_phenotypes.csv` | Per-mouse phenotype table (the `Mouse_phenotypes` sheet of the handoff workbook `Supplementary_file_1.xlsx`): composite pathology score, body weight, absolute liver weight (missing for one female WD mouse) and the individual histopathology scores. |
| `Supplementary_file_1.csv` | The same table as exported earlier; kept because `scripts/figures/figure_s24.R` reads it. |
| `cell_metadata.csv`, `qc_cells_per_sample.csv`, `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv` | sci-RNA-seq nucleus metadata, QC counts and zonation scores for S24A. |
| `histology/cf453_histology_panel.png` | Representative liver per group (F-SD, F-WD, M-SD, M-WD): whole liver on 5 mm grid paper, H&E and Sirius Red, 600 dpi. Scale bars, 100 µm. Added 15 December 2026. |

Histopathology (H&E and Sirius Red) was scored by Tanja Poth (Center for Model System and Comparative
Pathology, Institute of Pathology, Heidelberg University Hospital), as described for the composite score
in `Mouse_phenotypes.csv`.

Figure 6A uses only the H&E row. `scripts/reports/cf453_histology_tiles.py` cuts it unchanged into
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_phenotype/histology/`.
