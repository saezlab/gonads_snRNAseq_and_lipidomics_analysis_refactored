# Cohort exports from the sci-RNA-seq preprocessing

Per-nucleus and per-mouse tables exported by the cohort preprocessing
(Workflows 00b–00f) and their roster/phenotype sheets. These CSV exports are what the manuscript numbers are computed from. Imported on 12 December 2026 from the local share
(`fcgl_paper/<cohort>_sci/`, `figure_source_data/`, `for_aurelien_20261204/`);
origin paths and SHA-256 are in
[`docs/provenance/offrepo_data_import_20261212.csv`](../../docs/provenance/offrepo_data_import_20261212.csv).
Workbooks were converted to CSV (`sci_metadata.csv`, `Supplementary_file_1.csv`).

| Folder | Cohort | Main files | Used for |
| --- | --- | --- | --- |
| `fcg/` | Four Core Genotypes | `zonation_score_per_nucleus.csv.gz` (UCell scores, assignment, QC depth per hepatocyte nucleus), `umap_coordinates.csv.gz` (cell, mouse, cell type and the two UMAP axes of all 419,906 nuclei), `zonation_score_marker_detection.csv`, `zonation_proportions_score_per_animal.csv`, `sci_metadata.csv`, `FigS3G_celltype_markers.csv` (the marker order of the panel) and `FigS3G_celltype_markers_43mice.csv` (the source table), `fcg_all_nuclei.csv.gz` (UMAP coordinates, cell type and QC of all nuclei), `fcg_marker_expression_by_mouse.csv.gz`, `zonation_marker_counts_per_nucleus.csv.gz` and `zonation_marker_ranks_per_nucleus.csv.gz` (35 candidate zonation markers in 280,620 hepatocyte nuclei), `genes_Y.csv` | Figures 1A, old 2A, 4A, S3A–H, S13A–B, S14A; Table S22 |
| `gdx/` | Sham/gonadectomy | `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv`, `sci_metadata.csv` | GDX zonal composition (reviewer letter) |
| `cf453/` | Standard/Western diet | `zonation_score_per_nucleus.csv.gz`, `zonation_score_marker_detection.csv`, `cell_metadata.csv` (per-nucleus QC), `qc_cells_per_sample.csv`, `Mouse_phenotypes.csv`, `Supplementary_file_1.csv` | Figure S18A; diet zonal composition (reviewer letter) |
| `gdx_hormone_replacement/` | Gonadectomy with testosterone or estradiol replacement (CSB177) | `mice_used.csv` (38 mice), `gdx_hormone_roster_44mice_pump_status.csv`, `lipidomics_samples_used.csv`, curated MS-DIAL TIC exports (`Normalized-TIC_curated_csb177_{pos,neg}.txt`), `lipidomics_gdxhr_90col.csv`, `nuclei_per_mouse_celltype.csv` | Figures S5C–D, Table S10 |
| `p14/` | Postnatal day 14 | `sex_assignment.csv`, `qc_summary.csv` | Figures S5A–B, Table S9 |
| `ploidy_sorted/` | 2n and 4n nuclei sorted from eight standard-diet mice of `cf453/` | `zonation_score_per_nucleus.csv.gz` (115,800 hepatocyte nuclei), `per_mouse_zonation.csv` (primary, depth-matched and within-fraction scorings), `glul_counts_per_nucleus.csv.gz` (nuclei without a count left out), `zonation_score_marker_detection.csv`, `sex_assignment.csv` | Figure S14D |

`ploidy_sorted/` was added on 25 December 2026 as byte copies of the Workflow 00g
outputs in `fcgl_paper/misc/data/ploidy_sci/` (run of the same day, after commit `7ba95b5`).
`mouseN` there is `cf453-N` here (confirmed by James, 25 December 2026); the recorded sexes of
all eight agree, and the sample sheets of the sort name the same B6 × CAST_EiJ cross.

`fcg/umap_coordinates.csv.gz` was added on 25 December 2026, so that the
sci-RNA-seq thumbnail of Figures 1A and old 2A can be the real embedding rather
than five discs at the cluster centres. It is the `cell`, `sample_name`,
`cell_type`, `umap_1` and `umap_2` columns of the 43 FCG mice, taken from the
Workflow 00b export `results/runs/fcg_nucleus_exports_20261209_fcg43/fcg_all_nuclei.csv.gz`
(SHA-256 `c35a096d82530cdf3cf6df6066ac7ebc2c66535086a458870c0e15374ea75129`,
recorded in [`docs/provenance/fcg_nucleus_exports_20261209.csv`](../../docs/provenance/fcg_nucleus_exports_20261209.csv)),
with the 46,506 nuclei of the five XYT-WT reference males dropped and the
coordinates rounded to four decimals, which moves no cell type's median by more
than 4 × 10⁻⁵. The same export is what Figure S3F is drawn from, and
`fcg_thumbnail()` requires the per-cell-type counts and medians here to equal
the ones `FigureS3F_centres.csv` records.
