# Human liver snRNA-seq (Rahman et al., GEO GSE210077)

Derived tables of the human cross-species comparison, computed from the public
GEO series GSE210077 by the human preprocessing (Workflow 00e). Imported on
12 December 2026 from the local `fcgl_paper/human/rahman/`; provenance in
`docs/provenance/offrepo_data_import_20261212.csv`. The GEO matrices and SOFT
file are not copied: cite the accession (pinned metadata in
`support/human_gse210077_donors.csv` and `docs/provenance/human_gse210077_snapshot.json`).

| File | Content | Used for |
| --- | --- | --- |
| `human_rahman_cells.csv.gz` | per nucleus: GEO donor title, sex and age band, QC depth, hepatocyte score, zonation score and call | Figure S21A |
| `human_rahman_fitted_donors.csv`, `human_rahman_samples.csv` | GEO sample list (GSM, title, sex, age band, disease) and the nuclei counts and fit membership per donor | Figures 2I–K, S9, S21; Table S14 |
| `human_rahman_orthologs_resolved.csv` | mouse–human orthologue resolution | Figures 2J–K, S9; Table S14 |
| `human_rahman_marker_detection.csv`, `human_rahman_run_summary.csv` | executed marker detection, run summary | Methods |

Donor attributes are only those GEO publishes (sex, ten-year age band, disease
label). The per-donor pseudobulk object (`human_rahman_zone_pseudobulk.rds`)
stays local; the limma results computed from it are in
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/`.
