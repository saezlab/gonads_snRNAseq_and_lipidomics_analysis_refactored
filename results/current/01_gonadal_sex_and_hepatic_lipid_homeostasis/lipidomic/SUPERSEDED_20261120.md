# Seventeen pre-deduplication files in this folder

25 December 2026. **The seventeen files listed below were last written on 20 November
2026, on the 1,254-feature lipid matrix. They are not current results. Do not read
them, and do not quote a number from them.** Everything else in this folder was
re-run on the deduplicated 1,069-feature panel on 22 December 2026 (Workflow 49,
commit `5ba65dbd`) or repaired on 24 December (`d0c1ed70`).

They are not simply stale copies that a re-run would refresh: the refactored
`scripts/workflows/03_fcg_lipidomic_analysis.R` no longer writes any of them. They
are outputs of the notebook-era Workflow 03 that the refactor dropped, promoted into
`results/current/` by the 20 November reorganisation and left behind by every
re-run since.

They stay on disk because `docs/provenance/result_layout_20261120.csv` records their
bytes and `scripts/maintenance/verify_repository_organization.py` requires every one
of its 463 rows to resolve to a file with the recorded hash. Deleting or moving them
means editing a dated provenance ledger, which needs an author's decision, not a maintenance
one. `tests/test_superseded_lipidomic_outputs.py` keeps them quarantined in the
meantime: it fails if any script under `scripts/` reads one of them.

| File | Why it is superseded | Read it from instead |
| --- | --- | --- |
| `tval_full_df.csv` | 1,254-feature t matrix; the 1,069-feature fit differs in every value | `../supplementary_tables/TableS1_FCG_lipids_as_run.csv` |
| `gonade_type_ttop_20.csv` | top-20 slice of the same superseded fit | the same table |
| `significant_lipids_network.csv` | superseded by the 22 December network, 194 against 5,208 SIF edges | `network/significant_lipids_network_SIF.csv` |
| `significant_lipids_network_SIF.csv` | the same | `network/significant_lipids_network_SIF.csv` |
| `significant_lipids_network_ATT.csv` | the same | `network/significant_lipids_network_ATT.csv` |
| `PCA_sample_coord_lipid.csv` | PCA on 1,254 features; the published variance is now PC1 39.16%, PC2 15.69% against 38.37% / 15.84% | `pca/pca_lipidomic_gonadal_type.pdf`, drawn by `scripts/figures/figure_1.R` |
| `lipid_weights_classes.csv` | class weights from the superseded fit | `enrichment/lipid_class_enrichment_gonadal.csv` |
| `factor_enrichment_long.csv` | the same | `enrichment/lipid_class_enrichment_gonadal.csv` |
| `top_20_deregulated_lipid_species.xlsx` | the same | `../supplementary_tables/TableS1_FCG_lipids_as_run.csv` |
| `lipid_conv_network.cys` | Cytoscape session over the superseded network | `network/` |
| `lipidspecies_conv_network.cys` | the same | `network/` |
| `enrichment/lipid_class_enrichment_heatmap.pdf` | rendered from the superseded enrichment | `enrichment/lipid_class_enrichment_plot.pdf` |
| `insaturation_vs_tvalue_by_class.pdf` | rendered on 1,254 features | `structural_model/` |
| `insaturation_vs_tvalue_global.pdf` | the same | `structural_model/` |
| `TG_DGs.pdf` | the same | `structural_model/lipid_only_plots/` |
| `top_5pos_5neg_3intermediate_lipids.pdf` | the same | `volcanos/` |
| `wild_type_validation/FigS1E_XYT_vs_XYT_WT.pdf` | Aurelien's render on 1,254 features | `wild_type_validation/FigS1E_XYT_vs_XYT_WT_results.csv` (1,069), which `scripts/figures/figure_s1.R` redraws |

## The eighteenth file: `gonade_type_ttop.csv` is deliberately kept

`gonade_type_ttop.csv` is from the same 20 November promotion and the same 1,254
features, but from an older fit than `tval_full_df.csv` beside it (773 lipids at
FDR < 0.05 against 744; Testes vs Ovaries t values correlate at 0.992 and differ by up
to 6.2), and it is **read by live code on purpose**:

* `scripts/pkn/map_lipids.py` and `scripts/pkn/write_build_manifest.py` declare
  it as the measured-lipid universe of the COSMOS prior-knowledge-network crosswalk,
  which is why `results/causal_modelling/cosmos_mouse_pkn/mapping_features.csv` has
  1,254 feature rows, built 8 September 2026.
* The frozen PKN is the control that the deduplicated MOON refit is compared against.
  `results/causal_modelling/factor1_current/README.md` states that the refit "reuses
  the audited lipid-to-node assignments and adds none" and maps 399 of 423
  observations against the published fit's 423. Rebuilding the crosswalk on the
  1,069-feature panel would remove the fixed point that comparison rests on.
* `scripts/workflows/03_fcg_lipidomic_analysis.R:32` already records that the
  "773 of 1,254 in the frozen `gonade_type_ttop.csv` is an older fit".

So it stays and so does its behaviour. No manuscript or reviewer-letter sentence
quotes a number from it, and no figure panel or supplementary table reads it;
`tests/run_workflow_tests.R:199` and `tests/test_all_workflows.R:306` only check
that it exists.
