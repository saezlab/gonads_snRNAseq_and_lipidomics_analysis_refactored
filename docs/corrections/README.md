# Corrections log

One note per mistake found in this repository: code, saved results or panels
that were wrong. A note is added in the same branch as the fix. It records:

- what was wrong, and since when;
- how it was found;
- which files, panels, tables and numbers were affected, and which were not;
- the fixing commit and how the fix was checked;
- anything outside the repository that still needs action.

Notes are never edited to soften them. If a later finding changes one, add a
dated addendum at the end.

| date found | note | fixed in | affected |
|---|---|---|---|
| 2026-12-05 | [Inverted sign of three FCG pair contrasts](2026-12-05_fcg_pair_contrast_sign_inversion.md) | `3c7a135` | Workflows 02, 03; Table S1; RNA and lipid DE archives |
| 2026-12-09 | [XYT-WT mice included in Workflow 08 and the S4H markers](2026-12-09_xyt_wt_in_primary_analyses.md) | `d5f8bd9` | Workflow 08 outputs; Figure S4H marker table |
| 2026-12-17 | [The C24 lipid-treatment arm is labelled C24:0 but received C24:1](2026-12-17_c24_ceramide_arm_mislabelled.md) | this branch | Figure S17A arm label; `figure_s16.R`, `cohort_panels_assay_transcripts.R` |
| 2026-12-20 | [`sirna_duplexes.csv` lost its column alignment to an unquoted comma](2026-12-20_sirna_duplexes_csv_unquoted_comma.md) | this branch | Workflow 45 re-runnability and its stale `duplex_seeds.csv`; no published number |
| 2026-12-21 | [Lipids counted more than once, and matched between experiments by name](2026-12-21_duplicate_lipid_features.md) | this branch | Every lipid analysis; Figures 1, 3, 5, 6 and their supplements; Tables S1, S5, S8, S14 |
| 2026-12-22 | [The two zonal rows of `validation_summary.csv` come from the retired zonation release](2026-12-22_validation_summary_zonal_rows_stale.md) | fixed; addendum 22 Dec drops the rows a global-only run cannot compute | `validation_summary.csv` zonal rows only; no manuscript number |
| 2026-12-22 | [Provenance manifests record this machine's absolute paths](2026-12-22_provenance_paths_absolute.md) | producers fixed; promoted tree not re-run | `input_sha256.csv` and `run_manifest.json` under `results/current`; no manuscript number |
| 2026-12-22 | [The WDSD lipid overlap audit was left on the pre-deduplication annotations](2026-12-22_wdsd_overlap_audit_half_migrated.md) | fixed; addendum 22 Dec migrates the audit and re-derives its counts | `tests/test_wdsd_lipid_overlap_audit.R`; the audit's own counts; no manuscript number |
| 2026-12-22 | [The panel renderer will not build S14B, S15A and Table S17 from the deduplicated fit](2026-12-22_moon_panels_blocked_on_dedup_panel.md) | fixed; route retention is reported, not presumed | Figures S14B, S15A, Table S17; the signed-route claim |
| 2026-12-22 | [The Figure S14B display set presumed a fit, and one lipid node was drawn twice](2026-12-22_moon_display_set_and_lpc_duplicate.md) | fixed; two addenda 22 Dec: the CSB336 display rule reversed, then the whole fitted network drawn from the deduplicated refit | Figures S14B, S15A, Table S17; the LPC(18:0) node |
| 2026-12-22 | [The recorded hash of `engine_fcg05` was three commits out of date, and one of them disabled the historical threshold replay](2026-12-22_engine_fcg05_hash_drift.md) | this branch | `tests/test_analysis_release.R`; the Workflow 17 historical threshold replay; no manuscript number |
| 2026-12-22 | [Every lipidome handled the same way, and CF459 dropped](2026-12-22_lipid_intake_uniformity_audit.md) | fixed; all seven gaps closed, addendum 22 Dec evening | Workflow 13 and the CF459 cohort removed entirely (no manuscript panel or table); Figures 6G/S25C/S25D re-run (+52% to +56%, no conclusion changes); Workflow 19 S3B 491 to 460 features and S21D/S21E re-run; Table S19 round-1 and round-3 ULM re-run, three non-significant sign flips |
| 2026-12-23 | [`variance_explained_pheatmap.pdf` has been a PDF with no page since it entered the repository](2026-12-23_variance_explained_pheatmap_no_page.md) | producer `de63f2d`; this branch re-renders and promotes the file | Workflow 04's standalone R² heatmap only, empty since `4f1e469` (5 Dec 2025); `main` and `james/b6-38wk-lipids` still carry it; no published number, panel or claim |
| 2026-12-24 | [BMP was deleted as a duplicate of the PG with the same formula](2026-12-24_bmp_merged_into_pg.md) | rule, Workflows 49 and 50 and the four input guards fixed in this branch, and every downstream table and panel re-run and re-promoted | 61 BMP species in eight smaller runs (CSB334, CSB335, CSB336, sorted hepatocytes, the two March 2025 rounds, B6 38 wk, XX/XO); Figures S2B, S3B, S13A, S13B, S16A, S16C, S21D, S21E and Tables S5, S15, S19, S30, S31 all move, none by enough to change a verdict, and no panel changes its file name or page size. FCG, CF453, *Cyp2c38* KO, hormone, *Pnpla3* KO and the 23 April round are byte-identical; no conclusion changes |
| 2026-12-24 | [Sham-versus-GDX statistics were quoted from the 38-mouse hormone fit](2026-12-24_sham_vs_gdx_quoted_from_the_hormone_fit.md) | this branch | Figures S10A, 5G, S8C–D; Tables S10a–b, three contrasts each; no direction or significance call changes |
| 2026-12-25 | [The index kept the ploidy numbers of the run that `7ba95b5` corrected](2026-12-25_ploidy_numbers_before_annotation_fix.md) | this branch | Workflow 00g entries of the index and dependency map; no panel, table or manuscript number |
