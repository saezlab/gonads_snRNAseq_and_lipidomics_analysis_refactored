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
| `fcg/` | Four Core Genotypes | `zonation_score_per_nucleus.csv.gz` (UCell scores, assignment, QC depth per hepatocyte nucleus), `zonation_score_marker_detection.csv`, `zonation_proportions_score_per_animal.csv`, `sci_metadata.csv`, `FigS4H_celltype_markers.csv`, `genes_Y.csv` | Figure 4A, S4E, S4H, S15B, S16A; Table S22 |
| `gdx/` | Sham/gonadectomy | `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv`, `sci_metadata.csv` | GDX zonal composition (reviewer letter) |
| `cf453/` | Standard/Western diet | `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv`, `cell_metadata.csv` (per-nucleus QC), `qc_cells_per_sample.csv`, `Mouse_phenotypes.csv`, `Supplementary_file_1.csv` | Figure S19A; diet zonal composition (reviewer letter) |
| `gdx_hormone_replacement/` | Gonadectomy with testosterone or estradiol replacement (CSB177) | `mice_used.csv` (38 mice), `gdx_hormone_roster_44mice_pump_status.csv`, `lipidomics_samples_used.csv`, curated MS-DIAL TIC exports (`Normalized-TIC_curated_csb177_{pos,neg}.txt`), `lipidomics_gdxhr_90col.csv`, `nuclei_per_mouse_celltype.csv` | Figures S7C–D, Table S10 |
| `p14/` | Postnatal day 14 | `sex_assignment.csv`, `qc_summary.csv` | Figures S7A–B, Table S9 |
