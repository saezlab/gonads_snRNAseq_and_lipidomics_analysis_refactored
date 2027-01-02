# Cyp2c38 hetKO organ collection

`Organ-collection-database---both-batches.csv`: body and liver weights of the
Cyp2c38 heterozygous knockout and wild-type mice of both batches, read by
`scripts/figures/figure_s16.R` and by Workflow 19 (`scripts/reports/cohort_panels_phenotype.R`)
for Figure S11A, which since 13 December 2026 shows only the 32 batch-1 mice of the
omics sample key. Known issues: label 19 appears twice (row 4 is label 20) and labels 23,
24 and 27 have genotypes opposite to the sample sheet; see
`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_organ_weights/README.md`. Imported on 12 December 2026 from
`fcgl_paper/cyp2c38_ko_phenotyping/`; provenance in
`docs/provenance/offrepo_data_import_20261212.csv`.

`csb327_ground_truth_sample_sheet_with_BW_LW_TOD.csv` (added 25 December 2026) is the bench sheet of the 32 omics mice:
sample name, group, mouse label, body weight, liver weight and time of death. It gives the mouse listed twice as label 19
in the collection database its correct label, 20. Origin and SHA-256 are in `docs/provenance/source_data_import_20261225.csv`.

`cyp2c38ko_liver_samples.csv`: the 32 mice by sample name, as used in the lipidomics and the proteomics
(`data/proteomics/cyp2c38ko_liver_proteomics.csv`), with sex, genotype and mouse label.
