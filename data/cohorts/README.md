# Cohort exports from the sci-RNA-seq preprocessing

Per-nucleus and per-mouse tables exported by the cohort preprocessing
(Workflows 00b–00f) and their roster/phenotype sheets. The Seurat objects they
come from stay local; these CSV exports are what the manuscript numbers are
computed from. Imported on 12 December 2026 from the local share
(`fcgl_paper/<cohort>_sci/`, `figure_source_data/`, `for_aurelien_20261204/`);
origin paths and SHA-256 are in
[`docs/provenance/offrepo_data_import_20261212.csv`](../../docs/provenance/offrepo_data_import_20261212.csv).
Workbooks were converted to CSV (`sci_metadata.csv`, `Supplementary_file_1.csv`).

| Folder | Cohort | Main files | Used for |
| --- | --- | --- | --- |
| `fcg/` | Four Core Genotypes | `zonation_score_per_nucleus.csv.gz` (UCell scores, assignment, QC depth per hepatocyte nucleus), `zonation_score_marker_detection.csv`, `zonation_proportions_score_per_animal.csv`, `sci_metadata.csv`, `FigS5C_celltype_markers.csv`, `genes_Y.csv` | Figure 4A, S4E, S5C, S17B, S19A; Table S22 |
| `gdx/` | Sham/gonadectomy | `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv`, `sci_metadata.csv` | GDX zonal composition (reviewer letter) |
| `cf453/` | Standard/Western diet | `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv`, `cell_metadata.csv` (per-nucleus QC), `qc_cells_per_sample.csv`, `Mouse_phenotypes.csv`, `Supplementary_file_1.csv` | Figure S24A; diet zonal composition (reviewer letter) |
