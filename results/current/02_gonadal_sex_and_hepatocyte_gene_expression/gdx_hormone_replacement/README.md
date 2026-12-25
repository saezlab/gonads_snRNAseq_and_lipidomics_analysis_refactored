# Hormone replacement after gonadectomy (Figures S8C–D, Table S10)

Outputs of the hormone-replacement section of `scripts/figures/figure_s8.R` on
the 38-mouse CSB177 cohort (inputs in `data/cohorts/gdx_hormone_replacement/`).
Imported on 12 December 2026 from `fcgl_paper/gdx_sci/hormone_arms/`;
provenance in `docs/provenance/offrepo_data_import_20261212.csv`.

`hepatocyte_de_8group.csv` is the eight-group hepatocyte pseudobulk fit of the 38
mice (`hepatocyte_de_8group_summary.csv`: 513 + 389 = 902 sham sex-biased genes at
FDR < 0.05), and `restoration_genes.csv` the restoration values computed from it.
The four hormone rows of Figure S8C still use this fit and print these values. Since
24 December 2026 (705b1d55) the two GDX-versus-sham rows do not: they come from the
fit on all 22 vehicle mice, whose reference is 654 sham sex-biased genes, and read
ρ = −0.863 (males) and +0.353 (females), not the −0.842 and +0.517 of
`restoration_genes.csv`. The `sham_sex` rows of Table S10a are that 22-mouse fit
(322 + 332 = 654), so the 902 genes are listed only in `hepatocyte_de_8group.csv`.
Tables S10a and S10b are in `../supplementary_tables/`.

Figure S8D no longer comes from this folder. Workflow 19 draws it from the
deduplicated lipids of Workflow 49 (351 sham sex-biased lipids; Table S10b).
`restoration_lipids.csv` (380 sex-biased lipids) and
`lipidomics_gdxhr_merged_38mice.csv`, the merged matrix behind it, are the
figure-script version from before that deduplication (22 December 2026).
