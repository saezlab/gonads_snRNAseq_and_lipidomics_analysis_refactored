# Workflow execution and data reference

Code audit: **2026-11-18**, working tree based on commit `f45e2a9702dae4274d8581d647f219b548525bdb`.

Generated from [workflow_dependencies.json](workflow_dependencies.json). Use [PIPELINE.md](../PIPELINE.md) for the short execution map, the linked per-workflow plans for methods and the [manuscript index](../results/current_panels.md) for section, panel and table lookup. This reference distinguishes reading an existing result from producing it, and orchestration from data flow.

**Availability records what Git tracks at this commit, not what one working copy holds, and it is not a full execution guarantee.** A path Git does not track reads as local-only whether or not a given checkout happens to hold a copy, so these labels are the same in every clone. A shipped derived result can be consumed without rerunning its producer. Local model caches and private/external inputs must be regenerated or restored as stated. Validation flags have the exact scope shown below; none is a substitute for a scientific reproduction run.

**Numbering is not execution order.** Workflows 05 and 14 read the current zonal inputs directly. Workflow 17 provides an optional batch run and retrospective audit.

## Workflow index

| ID | Role | Entry point | Detailed plan |
| --- | --- | --- | --- |
| [00](#workflow-00) | optional_external_inactive_reference | [00_snrnaseq_preprocessing.R](../scripts/workflows/00_snrnaseq_preprocessing.R) | [00_snrnaseq_preprocessing.md](workflow_plans/00_snrnaseq_preprocessing.md) |
| [00b](#workflow-00b) | optional_external_inactive_reference | [00b_fcg_zonation_preprocessing.R](../scripts/workflows/00b_fcg_zonation_preprocessing.R)<br>[00b_fcg_nucleus_exports.R](../scripts/workflows/00b_fcg_nucleus_exports.R) | [00b_fcg_zonation_preprocessing.md](workflow_plans/00b_fcg_zonation_preprocessing.md) |
| [00c](#workflow-00c) | optional_external_inactive_reference | [00c_gdx_zonation_preprocessing.R](../scripts/workflows/00c_gdx_zonation_preprocessing.R) | [00c_gdx_zonation_preprocessing.md](workflow_plans/00c_gdx_zonation_preprocessing.md) |
| [00d](#workflow-00d) | optional_external_inactive_reference | [00d_wdsd_zonation_preprocessing.R](../scripts/workflows/00d_wdsd_zonation_preprocessing.R) | [00d_wdsd_zonation_preprocessing.md](workflow_plans/00d_wdsd_zonation_preprocessing.md) |
| [00e](#workflow-00e) | optional_external_inactive_reference | [00e_human_snrnaseq_preprocessing.R](../scripts/workflows/00e_human_snrnaseq_preprocessing.R) | [00e_human_snrnaseq_preprocessing.md](workflow_plans/00e_human_snrnaseq_preprocessing.md) |
| [00f](#workflow-00f) | optional_external_inactive_reference | [00f_p14_preprocessing.R](../scripts/workflows/00f_p14_preprocessing.R) | [00f_p14_preprocessing.md](workflow_plans/00f_p14_preprocessing.md) |
| [00g](#workflow-00g) | optional_external_inactive_reference | [00g_ploidy_sorted_preprocessing.R](../scripts/workflows/00g_ploidy_sorted_preprocessing.R) | [00g_ploidy_sorted_preprocessing.md](workflow_plans/00g_ploidy_sorted_preprocessing.md) |
| [00h](#workflow-00h) | optional_external_inactive_reference | [00h_pnpla3_zonation_preprocessing.R](../scripts/workflows/00h_pnpla3_zonation_preprocessing.R) | See notes |
| [01](#workflow-01) | local_preparation_not_public_prerequisite | [01_data_preparation_qc.R](../scripts/workflows/01_data_preparation_qc.R) | [01_data_preparation_qc.md](workflow_plans/01_data_preparation_qc.md) |
| [02](#workflow-02) | public_science_fixed_output | [02_fcg_pseudobulk_analysis.R](../scripts/workflows/02_fcg_pseudobulk_analysis.R) | [02_fcg_pseudobulk_analysis.md](workflow_plans/02_fcg_pseudobulk_analysis.md) |
| [03](#workflow-03) | public_science_fixed_output | [03_fcg_lipidomic_analysis.R](../scripts/workflows/03_fcg_lipidomic_analysis.R) | [03_fcg_lipidomic_analysis.md](workflow_plans/03_fcg_lipidomic_analysis.md) |
| [04](#workflow-04) | public_science_with_retained_model_cache | [04_mofa_integration.R](../scripts/workflows/04_mofa_integration.R) | [04_mofa_integration.md](workflow_plans/04_mofa_integration.md) |
| [05](#workflow-05) | current_component_public_CSV_inputs | [05_zonation_analysis.R](../scripts/workflows/05_zonation_analysis.R) | [05_zonation_analysis.md](workflow_plans/05_zonation_analysis.md) |
| [06](#workflow-06) | public_science_fixed_output | [06_structural_analysis.R](../scripts/workflows/06_structural_analysis.R) | [06_structural_analysis.md](workflow_plans/06_structural_analysis.md) |
| [07](#workflow-07) | source_safe_three_mode_component | [07_validation_experiments.R](../scripts/workflows/07_validation_experiments.R) | [07_validation_experiments.md](workflow_plans/07_validation_experiments.md) |
| [08](#workflow-08) | independent_public_science_fixed_output | [08_variance_analysis.R](../scripts/workflows/08_variance_analysis.R) | [08_variance_analysis.md](workflow_plans/08_variance_analysis.md) |
| [09](#workflow-09) | Archived analysis of the earlier bulk-liver cohort; external inputs for replay. | [09_human_analysis.py](../miscellaneous/older_code/retired_20261203/workflows/09_human_analysis.py) | [09_human_analysis.md](workflow_plans/09_human_analysis.md) |
| [10](#workflow-10) | Executable; verified rerun 9 December 2026 | [10_xenium_analysis.py](../scripts/workflows/10_xenium_analysis.py) | [10_xenium_analysis.md](workflow_plans/10_xenium_analysis.md) |
| [11](#workflow-11) | active independent extension | [11_cyp2c38_in_vivo_validation.R](../scripts/workflows/11_cyp2c38_in_vivo_validation.R) | [11_cyp2c38_in_vivo_validation.md](workflow_plans/11_cyp2c38_in_vivo_validation.md) |
| [12](#workflow-12) | Archived historical-definition comparison; saved results retained. | [12_wdsd_network_comparison.R](../miscellaneous/older_code/retired_20261231/workflows/12_wdsd_network_comparison.R) | [12_wdsd_network_comparison.md](workflow_plans/12_wdsd_network_comparison.md) |
| [14](#workflow-14) | current upstream model stage; full presentation alternative | [14_cf453_standalone_figure6.R](../scripts/workflows/14_cf453_standalone_figure6.R) | [14_cf453_standalone_figure6.md](workflow_plans/14_cf453_standalone_figure6.md) |
| [15](#workflow-15) | current upstream direct-evidence stage; four-panel alternative | [15_cf453_diet_impact_figure6.R](../scripts/workflows/15_cf453_diet_impact_figure6.R) | [15_cf453_diet_impact_figure6.md](workflow_plans/15_cf453_diet_impact_figure6.md) |
| [16](#workflow-16) | current Figure6 presentation | [16_cf453_diet_rewiring_figure6.R](../scripts/workflows/16_cf453_diet_rewiring_figure6.R) | [16_cf453_diet_rewiring_figure6.md](workflow_plans/16_cf453_diet_rewiring_figure6.md) |
| [17](#workflow-17) | optional batch run and retrospective audit | [17_expanded_marker_zonation_update.R](../scripts/workflows/17_expanded_marker_zonation_update.R) | [17_expanded_marker_zonation_update.md](workflow_plans/17_expanded_marker_zonation_update.md) |
| [18](#workflow-18) | Optional manuscript analysis with shipped inputs | [18_fcg_gonad_chromosome.R](../scripts/workflows/18_fcg_gonad_chromosome.R) | [18_fcg_gonad_chromosome.md](workflow_plans/18_fcg_gonad_chromosome.md) |
| [19](#workflow-19) | Verified collaborator cohort, local assay and published data replays | [19_manuscript_cohort_panels.R](../scripts/workflows/19_manuscript_cohort_panels.R) | [19_manuscript_cohort_panels.md](workflow_plans/19_manuscript_cohort_panels.md) |
| [23](#workflow-23) | Executable; csb177 verified rerun 9 December 2026, csb327 run 17 December 2026 | [23_gdx_rna_fish_zonation.sh](../scripts/workflows/23_gdx_rna_fish_zonation.sh) | [23_gdx_rna_fish_zonation.md](workflow_plans/23_gdx_rna_fish_zonation.md) |
| [24](#workflow-24) | Executable; verified run 10 December 2026 | [24_maldi_msi.R](../scripts/workflows/24_maldi_msi.R) | [24_maldi_msi.md](workflow_plans/24_maldi_msi.md) |
| [25](#workflow-25) | Executable; verified run 12 December 2026 | [25_gh_stat5_public_reanalysis.R](../scripts/workflows/25_gh_stat5_public_reanalysis.R) | [25_gh_stat5_public_reanalysis.md](workflow_plans/25_gh_stat5_public_reanalysis.md) |
| [26](#workflow-26) | Executable; verified run 12 December 2026 | [26_enzyme_panel.R](../scripts/workflows/26_enzyme_panel.R)<br>[figure_2_enzyme_class_tests.R](../scripts/reports/figure_2_enzyme_class_tests.R)<br>[figure_2_class_panel.R](../scripts/reports/figure_2_class_panel.R) | [26_enzyme_panel.md](workflow_plans/26_enzyme_panel.md) |
| [27](#workflow-27) | Executable; verified run 12 December 2026 | [27_gonadectomy_reversal.R](../scripts/workflows/27_gonadectomy_reversal.R) | [27_gonadectomy_reversal.md](workflow_plans/27_gonadectomy_reversal.md) |
| [28](#workflow-28) | Executable; verified run 12 December 2026 | [28_zonation_sex_permutation.R](../scripts/workflows/28_zonation_sex_permutation.R) | [28_zonation_sex_permutation.md](workflow_plans/28_zonation_sex_permutation.md) |
| [29](#workflow-29) | Executable; verified run 12 December 2026 | [29_zonation_sex_neutral_markers.R](../scripts/workflows/29_zonation_sex_neutral_markers.R) | [29_zonation_sex_neutral_markers.md](workflow_plans/29_zonation_sex_neutral_markers.md) |
| [30](#workflow-30) | Executable; verified run 26 December 2026 | [30_table_s30.py](../scripts/workflows/30_table_s30.py) | [30_table_s30.md](workflow_plans/30_table_s30.md) |
| [31](#workflow-31) | Executable; verified run 13 December 2026 | [31_fcg_lipid_matrix.py](../scripts/workflows/31_fcg_lipid_matrix.py) | [31_fcg_lipid_matrix.md](workflow_plans/31_fcg_lipid_matrix.md) |
| [32](#workflow-32) | Executable; verified run 13 December 2026 | [32_derived_statistics.R](../scripts/workflows/32_derived_statistics.R) | [32_derived_statistics.md](workflow_plans/32_derived_statistics.md) |
| [05b](#workflow-05b) | Archived phase wrapper of Workflow 12; historical scientific definition. | [05b_wdsd_network_comparison.R](../miscellaneous/older_code/retired_20261231/workflows/05b_wdsd_network_comparison.R) | [05b_wdsd_network_comparison.md](workflow_plans/05b_wdsd_network_comparison.md) |
| [05c](#workflow-05c) | Archived phase wrapper of Workflow 12; historical scientific definition. | [05c_wdsd_lipid_overlap_and_pooled_network.R](../miscellaneous/older_code/retired_20261231/workflows/05c_wdsd_lipid_overlap_and_pooled_network.R) | [05c_wdsd_lipid_overlap_and_pooled_network.md](workflow_plans/05c_wdsd_lipid_overlap_and_pooled_network.md) |
| [07b](#workflow-07b) | Archived phase wrapper of Workflow 12; historical scientific definition. | [07b_cyp2c38_in_vivo_validation.R](../scripts/workflows/07b_cyp2c38_in_vivo_validation.R) | [07b_cyp2c38_in_vivo_validation.md](workflow_plans/07b_cyp2c38_in_vivo_validation.md) |
| [07c](#workflow-07c) | Archived phase wrapper of Workflow 12; historical scientific definition. | [07c_cyp2c38_ulm_resampling.R](../scripts/workflows/07c_cyp2c38_ulm_resampling.R) | [07c_cyp2c38_ulm_resampling.md](workflow_plans/07c_cyp2c38_ulm_resampling.md) |
| [6A_layouts](#workflow-6a_layouts) | current optional display entry | [cf453_figure6a_layouts.R](../scripts/reports/cf453_figure6a_layouts.R) | [16_cf453_diet_rewiring_figure6.md](workflow_plans/16_cf453_diet_rewiring_figure6.md) |
| [6BE_manuscript](#workflow-6be_manuscript) | Plot-only alternative views; workflow 16 and 6BE_revised draw the manuscript panels | [cf453_manuscript_panels.R](../scripts/reports/cf453_manuscript_panels.R) | [16_cf453_diet_rewiring_figure6.md](workflow_plans/16_cf453_diet_rewiring_figure6.md) |
| [6BE_revised](#workflow-6be_revised) | Plot-only entry for the revised Results section on chronic Western diet | [cf453_revised_figure6.R](../scripts/reports/cf453_revised_figure6.R) | [16_cf453_diet_rewiring_figure6.md](workflow_plans/16_cf453_diet_rewiring_figure6.md) |
| [cf453_gene_lipid_by_diet](#workflow-cf453_gene_lipid_by_diet) | current Figure 6 presentation | [cf453_gene_lipid_by_diet.R](../scripts/reports/cf453_gene_lipid_by_diet.R)<br>[cf453_gene_lipid_by_diet_panels.R](../scripts/reports/cf453_gene_lipid_by_diet_panels.R) | [16_cf453_diet_rewiring_figure6.md](workflow_plans/16_cf453_diet_rewiring_figure6.md) |
| [cf453_fcg_networks](#workflow-cf453_fcg_networks) | current Figure S19 presentation | [cf453_fcg_networks.R](../scripts/reports/cf453_fcg_networks.R)<br>[cf453_fcg_networks_panels.R](../scripts/reports/cf453_fcg_networks_panels.R) | [16_cf453_diet_rewiring_figure6.md](workflow_plans/16_cf453_diet_rewiring_figure6.md) |
| [saved_manuscript_panels](#workflow-saved_manuscript_panels) | Plot-only entry for the December manuscript. | [render_saved_manuscript_panels.R](../scripts/reports/render_saved_manuscript_panels.R) | [saved_manuscript_panels.md](workflow_plans/saved_manuscript_panels.md) |
| [sphingolipid_chain_length_panels](#workflow-sphingolipid_chain_length_panels) | Plot-only entry; Figure 1K, and a page that is no longer in Figure 2 | [sphingolipid_chain_length_panels.R](../scripts/reports/sphingolipid_chain_length_panels.R) | [figure_2_sphingolipid_chain_length.md](workflow_plans/figure_2_sphingolipid_chain_length.md) |
| [mouse_proteome_panels](#workflow-mouse_proteome_panels) | Plot-only entry; both pages are parked in orphaned_panels | [mouse_proteome_panels.R](../scripts/reports/mouse_proteome_panels.R) | [figure_2_sphingolipid_chain_length.md](workflow_plans/figure_2_sphingolipid_chain_length.md) |
| [enzyme_knockdown_design_schematic](#workflow-enzyme_knockdown_design_schematic) | Plot-only entry for the revised Figure 2 | [enzyme_knockdown_design_schematic.R](../scripts/reports/enzyme_knockdown_design_schematic.R) | [figure_2_sphingolipid_chain_length.md](workflow_plans/figure_2_sphingolipid_chain_length.md) |
| [enzyme_knockdown_arm_grid](#workflow-enzyme_knockdown_arm_grid) | Plot-only entry for the revised Figure 2 | [enzyme_knockdown_arm_grid.R](../scripts/reports/enzyme_knockdown_arm_grid.R) | [figure_2_sphingolipid_chain_length.md](workflow_plans/figure_2_sphingolipid_chain_length.md) |
| [enzyme_knockdown_class_survey](#workflow-enzyme_knockdown_class_survey) | Plot-only entry for a panel that is in no figure | [enzyme_knockdown_class_survey.R](../scripts/reports/enzyme_knockdown_class_survey.R) | [07_validation_experiments.md](workflow_plans/07_validation_experiments.md) |
| [enzyme_panel_zonation](#workflow-enzyme_panel_zonation) | Plot-only entry; its artwork moves into Figure 4F | [enzyme_panel_zonation.R](../scripts/reports/enzyme_panel_zonation.R) | [05_zonation_analysis.md](workflow_plans/05_zonation_analysis.md) |
| [spatial_sorting_design_schematic](#workflow-spatial_sorting_design_schematic) | Plot-only entry; its artwork moves into Figure 4F | [spatial_sorting_design_schematic.R](../scripts/reports/spatial_sorting_design_schematic.R) | [19_manuscript_cohort_panels.md](workflow_plans/19_manuscript_cohort_panels.md) |
| [MOON_EXPANDED](#workflow-moon_expanded) | Active optional sensitivity; retained preferred outputs differ from runner defaults. | [audit_measured_lipid_reaction_targets.py](../scripts/pkn/audit_measured_lipid_reaction_targets.py)<br>[build_expanded_lipid_rules.py](../scripts/pkn/build_expanded_lipid_rules.py)<br>[prepare_expanded_factor1_mapping.py](../scripts/moon/ancillary/prepare_expanded_factor1_mapping.py)<br>[build_currency_traversal_policy.py](../scripts/moon/ancillary/build_currency_traversal_policy.py)<br>[run_expanded_factor1_tf_to_lipid.R](../scripts/moon/ancillary/run_expanded_factor1_tf_to_lipid.R)<br>[build_current_factor1_inputs.R](../scripts/moon/ancillary/build_current_factor1_inputs.R)<br>[reextract_expanded_factor1_thresholds.R](../scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R)<br>[export_expanded_factor1_network.py](../scripts/moon/ancillary/export_expanded_factor1_network.py) | [moon_factor1_tf_to_lipid_expanded_species.md](workflow_plans/moon_factor1_tf_to_lipid_expanded_species.md) |
| [MOON_MANUSCRIPT](#workflow-moon_manuscript) | Optional manuscript replay with shipped fit states and fixed scores | [render_factor1_manuscript_panels.R](../scripts/moon/ancillary/render_factor1_manuscript_panels.R) | [moon_factor1_manuscript_panels.md](workflow_plans/moon_factor1_manuscript_panels.md) |
| [MOON_KO](#workflow-moon_ko) | Optional no-fit evidence/proposal branch; raw-count regeneration needs local inputs. | [audit_factor1_ko_expression.R](../scripts/moon/ancillary/audit_factor1_ko_expression.R)<br>[propose_factor1_ko_validation.py](../scripts/moon/ancillary/propose_factor1_ko_validation.py) | [moon_factor1_ko_validation_prioritization.md](workflow_plans/moon_factor1_ko_validation_prioritization.md) |
| [MOON_LIPID_TO_TF](#workflow-moon_lipid_to_tf) | Active optional branch; main entry produces coarsegrid, not every retained refinement/export. | [run_factor1_lipid_to_tf.R](../scripts/moon/run_factor1_lipid_to_tf.R)<br>[refine_lipid_tf_thresholds.R](../scripts/moon/ancillary/refine_lipid_tf_thresholds.R)<br>[audit_lipid_tf_scores.R](../scripts/moon/ancillary/audit_lipid_tf_scores.R) | [moon_factor1_lipid_to_tf.md](workflow_plans/moon_factor1_lipid_to_tf.md) |
| [MOON_RELAXED](#workflow-moon_relaxed) | Active optional sensitivity; distinct from original-prior lipid→TF and selected baseline. | [run_factor1_lipid_to_tf_relaxed.R](../scripts/moon/run_factor1_lipid_to_tf_relaxed.R)<br>[search_factor1_lipid_to_tf_relaxed_parameters.R](../scripts/moon/ancillary/search_factor1_lipid_to_tf_relaxed_parameters.R) | [moon_factor1_lipid_to_tf_relaxed.md](workflow_plans/moon_factor1_lipid_to_tf_relaxed.md) |
| [MOON_TF_TO_LIPID](#workflow-moon_tf_to_lipid) | Active optional branch; saved result/reference checks available; current full-fit software gate fails. | [run_factor1_tf_to_lipid.R](../scripts/moon/run_factor1_tf_to_lipid.R)<br>[validate_frozen_archives.R](../scripts/moon/ancillary/validate_frozen_archives.R) | [moon_factor1_tf_to_lipid.md](workflow_plans/moon_factor1_tf_to_lipid.md) |
| [PKN](#workflow-pkn) | Optional resource generation; retained priors/evidence ship; full source rebuild has additional packages/raw prerequisites. | [run_build.py](../scripts/pkn/run_build.py)<br>[build_stitch_directional.py](../scripts/pkn/build_stitch_directional.py)<br>[validate_export.R](../scripts/pkn/validate_export.R) | [CAUSAL_ANALYSIS_MAP.md](CAUSAL_ANALYSIS_MAP.md) |
| [33](#workflow-33) | Executable; verified run 17 December 2026 | [33_gdx_hormone_zonation.R](../scripts/workflows/33_gdx_hormone_zonation.R) | [33_gdx_hormone_zonation.md](workflow_plans/33_gdx_hormone_zonation.md) |
| [34](#workflow-34) | Executable; verified run 18 December 2026 (results/runs/chain_length_cohorts_20261218), re-validated 23 December 2026 with --validate-only after the lipid deduplication: every CL_EXPECTED guard and both reproduction checks pass on the current tables | [34_chain_length_cohorts.R](../scripts/workflows/34_chain_length_cohorts.R) | [34_chain_length_cohorts.md](workflow_plans/34_chain_length_cohorts.md) |
| [35](#workflow-35) | Executable; verified run 19 December 2026 (results/revision_controls/task01_knockdown_cross_scoring, 10,000 permutations, seed 20261219) | [35_knockdown_network_cross_scoring.R](../scripts/workflows/35_knockdown_network_cross_scoring.R) | [35_knockdown_network_cross_scoring.md](workflow_plans/35_knockdown_network_cross_scoring.md) |
| [35b](#workflow-35b) | Executable; verified run 19 December 2026 (results/revision_controls/task01_knockdown_cross_scoring/sensitivity_class_preserving_null.csv, 10,000 draws, seed 20261219) | [35b_cross_scoring_class_preserving_null.R](../scripts/workflows/35b_cross_scoring_class_preserving_null.R) | [35b_cross_scoring_class_preserving_null.md](workflow_plans/35b_cross_scoring_class_preserving_null.md) |
| [36](#workflow-36) | Executable; verified run 19 December 2026 (results/revision_controls/task02_shared_transfection_response, 10,000 permutations, seed 20261219) | [36_shared_transfection_response_lipids.R](../scripts/workflows/36_shared_transfection_response_lipids.R) | [36_shared_transfection_response_lipids.md](workflow_plans/36_shared_transfection_response_lipids.md) |
| [37](#workflow-37) | Executable; verified run 19 December 2026 (results/revision_controls/task03_within_arm_dose_response). The result is a negative. | [37_within_arm_dose_response.R](../scripts/workflows/37_within_arm_dose_response.R) | [37_within_arm_dose_response.md](workflow_plans/37_within_arm_dose_response.md) |
| [38](#workflow-38) | Executable; verified run 19 December 2026 (results/revision_controls/task04_target_expression_gate). Reproduces all seven tracked round-2 scores to 5.3e-15. | [38_target_expression_gate.R](../scripts/workflows/38_target_expression_gate.R) | [38_target_expression_gate.md](workflow_plans/38_target_expression_gate.md) |
| [39](#workflow-39) | Executable; verified run 22 December 2026 on the deduplicated panel (results/revision_controls/task05_within_sex_correlations). Reproduces all 540,796 published coefficients to 1.1e-13. The result is a negative. | [39_within_sex_gene_lipid_correlations.R](../scripts/workflows/39_within_sex_gene_lipid_correlations.R) | [39_within_sex_gene_lipid_correlations.md](workflow_plans/39_within_sex_gene_lipid_correlations.md) |
| [39b](#workflow-39b) | Executable; verified run 22 December 2026 on the deduplicated panel (results/revision_controls/task05b_sex_axis_rank). Reproduces all 540,796 published Figure 3 coefficients to 1.1e-13 and all 18,173 published zonal weights to 1.5e-13. Sets no threshold and overturns no earlier verdict. | [39b_sex_axis_rank_and_identifiability.R](../scripts/workflows/39b_sex_axis_rank_and_identifiability.R) | [39b_sex_axis_rank_and_identifiability.md](workflow_plans/39b_sex_axis_rank_and_identifiability.md) |
| [40](#workflow-40) | Executable; verified run 19 December 2026 and re-run on the deduplicated lipid panel 22 December 2026 (results/revision_controls/task06_composition_adjusted_zonation). Reproduces all 20,123 genes x 7 contrasts to 6.0e-14 and reselects exactly the 173 Table S13 genes. Verdict: mixed. One part is skipped for want of a tracked input. | [40_composition_adjusted_zonation.R](../scripts/workflows/40_composition_adjusted_zonation.R) | [40_composition_adjusted_zonation.md](workflow_plans/40_composition_adjusted_zonation.md) |
| [45](#workflow-45) | Executable; verified run 19 December 2026 (results/revision_controls/sirna_seed_offtarget). Written twice, in Python and in R, agreeing to the printed digits. Cyp2c38 is the only April arm with no detectable seed-driven off-targeting. | [45_sirna_seed_offtarget.R](../scripts/workflows/45_sirna_seed_offtarget.R) | [45_sirna_seed_offtarget.md](workflow_plans/45_sirna_seed_offtarget.md) |
| [42](#workflow-42) | Executable; verified run 19 December 2026. The premise of the concern does not hold: Figure 4H already takes one mean per ion x mouse x zone, reproduced to 4.66e-15 with 0 of 497 ions changing category. Four of five stated rules pass; R3 fails and is reported in full. | [42_maldi_resampled_contrasts.R](../scripts/workflows/42_maldi_resampled_contrasts.R) | [42_maldi_resampled_contrasts.md](workflow_plans/42_maldi_resampled_contrasts.md) |
| [43](#workflow-43) | Executable; verified run 22 December 2026 on the deduplicated panel (seed 20261219). Negative: the stated claim gate is closed. Reported in full, with every pair written out whatever it shows. | [43_mediation_sex_enzyme_lipid.R](../scripts/workflows/43_mediation_sex_enzyme_lipid.R) | [43_mediation_sex_enzyme_lipid.md](workflow_plans/43_mediation_sex_enzyme_lipid.md) |
| [41](#workflow-41) | Executable; verified run 19 December 2026. Mixed: the stated primary arm fails in three of seven cohorts and the Figure 1D cohort cannot be tested at all, both reported in full. | [41_internal_standard_renormalisation.R](../scripts/workflows/41_internal_standard_renormalisation.R) | [41_internal_standard_renormalisation.md](workflow_plans/41_internal_standard_renormalisation.md) |
| [46](#workflow-46) | Executable; verified run 19 December 2026 and re-run 20 December 2026 (every CSV byte-identical). Mixed: R1, R3 and R4 supported, R2 returned 'no GH specificity detected' and runs inverted; all reported in full. Contributes two sheets to Table S32, so every chromatin number quoted in the manuscript rests on a published file. | [46_waxman_dhs_sex_chromatin.R](../scripts/workflows/46_waxman_dhs_sex_chromatin.R) | [46_waxman_dhs_sex_chromatin.md](workflow_plans/46_waxman_dhs_sex_chromatin.md) |
| [47](#workflow-47) | Executable; verified run 19 December 2026 and independently recomputed from its own tables. NEGATIVE: 0 of 3 primaries supported. 202 anchors, Spearman rho 0.127 on log2 fold change, sign concordance 113/202 (0.56) against 0.4905 in 12,423 background genes; 16 lipid classes, rho 0.221, 8/16 signs agreeing; the zonation set only modestly enriched (p = 0.0253). Not a power failure: the same data give 4,114 genes at BH q <= 0.05 for disease grade and none for steatosis (minimum q 0.0568 over 20,323 genes). No human claim is made in the manuscript; the result is reported in the reviewer letter. | [47_human_fig6_support.R](../scripts/workflows/47_human_fig6_support.R) | [47_human_fig6_support.md](workflow_plans/47_human_fig6_support.md) |
| [48](#workflow-48) | Executable; first run 20 December 2026, 10,000 permutations, seed 20261220, and re-run on the deduplicated lipid panel, last on 24 December 2026. Every premise of the brief reproduced from tracked files first. NOT a seed artefact: the two seeds share 1 of 7 bases, no 6-of-7 contiguous overlap, and the cross-seed odds ratios are 0.85 (si-Cyp2d9 arm, Mtmr11 seed, CI 0.56-1.26) and 0.54 (si-Mtmr11 arm, Cyp2d9 seed, CI 0.22-1.13), both below 1. NOT a batch effect: r = 0.873 unblocked, 0.881 with the replicate block in the model, 0.880 with replicate means removed; the design is fully balanced over replicate. The axis is instead a generic transfection response - in the 25 March round, duplexes against Abcb1a, Kitl and Mindy3 carry the same saturation axis, si-Mindy3 correlates with si-Mtmr11 at r = 0.88, and the generic axis matches the round-2 shared axis at rho = 0.4376 (n = 297). On the specificity claim: the 173 networks share ONE 325-lipid membership set exactly (every pairwise Jaccard 1.000; 5.7 effective independent networks), the Mtmr11 network ranks 12 of 173 for its own knockdown (6.6th percentile) against -7.52 for si-Cyp2d9, and the count - 131 of 173 on this panel, against the 133 the manuscript prints - lies far beyond both permutation nulls (medians 4 and 25, P < 1e-4), real and coordinated, but not that many independent findings. si-Cyp2d9 moves more of the 173 networks (139) than si-Mtmr11 does. | [48_shared_lipid_axis_origin.R](../scripts/workflows/48_shared_lipid_axis_origin.R) | [48_shared_lipid_axis_origin.md](workflow_plans/48_shared_lipid_axis_origin.md) |
| [49](#workflow-49) | Executable; verified run 22 December 2026 | [49_lipid_feature_dedup.py](../scripts/workflows/49_lipid_feature_dedup.py) | [49_lipid_feature_dedup.md](workflow_plans/49_lipid_feature_dedup.md) |
| [50](#workflow-50) | Executable; verified run 22 December 2026 | [50_lipid_crosswalk.py](../scripts/workflows/50_lipid_crosswalk.py) | [50_lipid_crosswalk.md](workflow_plans/50_lipid_crosswalk.md) |
| [51](#workflow-51) | Executable; the comparison first run 22 December 2026 and reproduced byte-for-byte on 23, 24 and 27 December 2026; the panels drawn 27 December 2026. 222 of the 310 lipids sex-biased on CF453 standard diet (BH q <= 0.05) go the same way in B6 (71.61 %), permutation p = 0.131 over all 924 relabellings; 13 of the 18 lipid classes with at least five shared species agree in direction. The direction is reproduced in a second background; the permutation does not let that be called more than consistent. | [51_b6_vs_f1_standard_diet.R](../scripts/workflows/51_b6_vs_f1_standard_diet.R) | [51_b6_vs_f1_standard_diet.md](workflow_plans/51_b6_vs_f1_standard_diet.md) |
| [44](#workflow-44) | Executable; verified run 25 December 2026 (21 s, 2.3 GB) | [44_xenium_cell_vs_nucleus.py](../scripts/workflows/44_xenium_cell_vs_nucleus.py) | [44_xenium_cell_vs_nucleus.md](workflow_plans/44_xenium_cell_vs_nucleus.md) |
| [52](#workflow-52) | Executable; run 29 December 2026 from committed inputs only, no refitting. Verdict REAL, not detection: on the 6,306-gene shared universe the RNA odds ratio is 1.221 (Fisher p = 0.49) and 1.064 once protein abundance is held fixed, while protein is 3.248 (p = 7.5e-06) and 2.518 after the same adjustment; the ratio of the two odds ratios is 2.661 (95 % CI 1.288-5.497, p = 0.0082). The control reproduces the committed RNA odds ratio of 1.012 (p = 1.00) from its own background, so the manuscript's 1.05 and 1.67 are both superseded. Two asymmetries are reported rather than removed and belong in any legend: the protein arm is intact male versus intact female, so gonadal and chromosomal sex are confounded there, and it is whole liver against a hepatocyte transcriptome. Sample size and global call rate both favour the RNA arm, so neither explains the contrast. | [52_enzyme_protein_vs_rna_universe.R](../scripts/workflows/52_enzyme_protein_vs_rna_universe.R) | [52_enzyme_protein_vs_rna_universe.md](workflow_plans/52_enzyme_protein_vs_rna_universe.md) |
| [53](#workflow-53) | Executable; run 29 December 2026 from committed inputs only. REPLICATED and AGREED. On the 6,008-gene three-layer universe the Astral wild-type arm gives a conditional odds ratio of 2.147 (Fisher p = 0.0036) and 1.831 once protein abundance is held fixed (p = 0.029), beside the TMT arm's 3.330 and 2.582 and the RNA arm's 1.263 (p = 0.41) and 1.096. The two proteomes' moderated t statistics correlate at Pearson r = +0.823 (p = 7.4e-16) over the 60 panel enzymes both quantify, 49 of 60 agreeing in sign and 37 of the 39 either calls at BH < 0.05. The formal in_panel x arm interaction against RNA is 2.638 (p = 0.0093) for the TMT arm and 1.700 (p = 0.154) for the smaller Astral arm, which is reported as it stands. The P4562 wild-type fit itself carries 8,263 proteins, 2,480 called at BH < 0.05. NEITHER protein arm separates gonadal from chromosomal sex and both are whole liver, so they report SEX bias; the gonadal attribution rests on the RNA arm. | [53_enzyme_protein_second_proteome.R](../scripts/workflows/53_enzyme_protein_second_proteome.R) | [53_enzyme_protein_second_proteome.md](workflow_plans/53_enzyme_protein_second_proteome.md) |
| [54](#workflow-54) | Executable; run 29 December 2026 from committed inputs only. At p < 0.05, 50 of 219 panel enzymes (22.8%) differ between men and women against 863 of 8,084 other proteins (10.7%), odds ratio 2.48 (95% CI 1.75-3.44), label-shuffle p = 0.034. | [54_human_liver_proteome.R](../scripts/workflows/54_human_liver_proteome.R) | [54_human_liver_proteome.md](workflow_plans/54_human_liver_proteome.md) |
| [55](#workflow-55) | Executable; run 30 December 2026 from committed inputs and the Workflow 50 crosswalk. Direction agreement with FCG: lipids 74-90% in seven cohorts, genes 73-93% and transcription factors 89-100% in seven, zonation 71-92% and its sex dependence 70-77%. Enzyme enrichment is significant in both proteomes and in one of six transcriptomes on the shared universe. | [55_cross_cohort_conservation.R](../scripts/workflows/55_cross_cohort_conservation.R) | [55_cross_cohort_conservation.md](workflow_plans/55_cross_cohort_conservation.md) |
| [56](#workflow-56) | Executable; run 30 December 2026. Observed at \|r\| >= 0.65: 1,176 gene-lipid pairs and 520 of 1,069 lipid species, reproducing the manuscript exactly. 10,000 permutations in 131 s: null mean 227.8 pairs (95% interval 102-511, p = 1.0e-3) and 166.8 lipids (88-278, p < 1e-4); empirical FDR 19.4% on pairs and 32.1% on lipid membership. | [56_gene_lipid_threshold_permutation_null.R](../scripts/workflows/56_gene_lipid_threshold_permutation_null.R) | [56_gene_lipid_threshold_permutation_null.md](workflow_plans/56_gene_lipid_threshold_permutation_null.md) |
| [57](#workflow-57) | Executable; run 1 January 2027. Donors aged 50 or younger, all 715 relabellings: 59.1% agreement against 35.7-62.3% in relabelled donors (two-sided p = 0.28); pericentral 65.2%, p = 0.15. Not significant at the level of the donor. | [57_human_donor_permutation.R](../scripts/workflows/57_human_donor_permutation.R) | [57_human_donor_permutation.md](workflow_plans/57_human_donor_permutation.md) |
| [58](#workflow-58) | Executable; run 2 January 2027. 1,525 long rows over 155 animals; 264 GDXHR rows; 40 inventory rows. The 2023-05-21 duplicate pair is identical in 6,881 compared cells. Hydroxyprogesterone is detected in 0 of 155 animals in every workbook. | [58_plasma_steroid_extraction.py](../scripts/workflows/58_plasma_steroid_extraction.py) | [58_plasma_steroid_extraction.md](workflow_plans/58_plasma_steroid_extraction.md) |
| [59](#workflow-59) | Executable; run 2 January 2027. Castration removes 30.1-fold of plasma testosterone (95% CI 8.1-112) and moves hepatocyte expression 0.706 of the sham span (0.587-0.821); ovariectomy removes 1.71-fold of estradiol (0.62-4.72) and moves it 0.093 (-0.006-0.177). At male sensitivity the female arm should have moved 0.111 (-0.103-0.370), so observed minus predicted is -0.018 (-0.296-0.213), p = 0.88. Every pump raised its own hormone and left the other unchanged. | [59_gdxhr_steroid_response.R](../scripts/workflows/59_gdxhr_steroid_response.R) | [59_gdxhr_steroid_response.md](workflow_plans/59_gdxhr_steroid_response.md) |
| [60](#workflow-60) | Executable; run 2 January 2027 on the 43 Four Core Genotypes animals (10/11/11/11). The raw bound is 2.50% of the ovaries-to-testes span per doubling of plasma testosterone, 16.6% over the 6.66 doublings observed. That bound divides by a span estimated from the same 43 animals that chose the genes, so split-half cross-fitting at equal sample size measures the inflation as 1.22. The number a document quotes is the corrected one: about 3.1% per doubling and about 20% over the observed range, that is about a fifth of the ovaries-to-testes difference. | [60_fcg_steroid_gradient_bound.R](../scripts/workflows/60_fcg_steroid_gradient_bound.R) | [60_fcg_steroid_gradient_bound.md](workflow_plans/60_fcg_steroid_gradient_bound.md) |

## Workflow 00

**Raw sci-RNA preprocessing reference — optional_external_inactive_reference**

Document raw import/QC/clustering/doublets, cell-type aggregation and historical two-marker zonation.

**Entry:** `scripts/workflows/00_snrnaseq_preprocessing.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 2A](../results/current_panels.md#fig2a), [Figure S3A](../results/current_panels.md#figs3a), [Figure S3B](../results/current_panels.md#figs3b), [Figure S3C](../results/current_panels.md#figs3c), [Figure S3D](../results/current_panels.md#figs3d), [Figure S3E](../results/current_panels.md#figs3e), [Figure S3F](../results/current_panels.md#figs3f), [Figure S3G](../results/current_panels.md#figs3g), [Figure S3H](../results/current_panels.md#figs3h).

**Supporting role** — Raw sci-RNA-seq reference and local pseudobulk preparation. The current score-based zone CSV transports are supplied separately. See [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** No CLI/validate-only/source guard. Both data-processing blocks are if(FALSE); loading still loads packages/defines helpers/prints.

**Writes / overwrite behavior:** If blocks are manually enabled, fixed HPC filenames can be overwritten and setwd changes session state.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Raw alignments and source sample workbooks<br>Nucleus-level original sequencing/preprocessing inputs. | `/omics/odcf/analysis/OE0538_projects/DO-0012/processed_data/20240524_36047_sx42b/36047/alignment/`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/processed_data/41064_gdxhr/41064/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/sci_metadata.xlsx`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdxhr_sci/sci_metadata.xlsx` | external<br>manually enabled processing | External / runtime-supplied<br>External DKFZ/HPC inputs, not a public-clone prerequisite; importer is an intentional stop placeholder. |
| Common annotation GTF<br>config$fcg$gtf_file is used by BOTH cohort imports. | `/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf` | external<br>manually enabled processing | External / runtime-supplied<br>External/HPC. |

| Output | Location | Mode |
| --- | --- | --- |
| Potential FCG intermediates/pseudobulks | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/*.rds` | manually enabled processing |
| Potential GDX intermediates/pseudobulks | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdxhr_sci/*.rds` | manually enabled processing |

**Command examples** (not executed by this documentation audit):

Loads packages and defines/prints reference workflow; disabled processing blocks do not run.

```sh
Rscript scripts/workflows/00_snrnaseq_preprocessing.R
```

**Important distinctions:**

- Does not produce the current expanded-marker transports.
- HPC pseudobulks_scc.rds is not automatically handed to01 as data/RNA/fcg_pseudobulks.rds.
- Requires reviewed importer, external data and cluster mapping before enabling.

**Code checked:** [scripts/workflows/00_snrnaseq_preprocessing.R](../scripts/workflows/00_snrnaseq_preprocessing.R).


## Workflow 00b

**FCG hepatocyte zonation preprocessing — optional_external_inactive_reference**

Import, QC, clustering, doublet removal and annotation of the FCG sci-RNA-seq cohort, then UCell zone assignment over the full marker panel and donor x zone pseudobulks (43 mice; XYT-WT excluded). A second entry point exports compact all-nucleus QC, cell-type and marker-expression tables from the annotated object for Workflow 19 --cohort=atlas.

**Entry:** `scripts/workflows/00b_fcg_zonation_preprocessing.R`; `scripts/workflows/00b_fcg_nucleus_exports.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S3A](../results/current_panels.md#figs3a), [Figure S3B](../results/current_panels.md#figs3b), [Figure S3C](../results/current_panels.md#figs3c), [Figure S3D](../results/current_panels.md#figs3d), [Figure S3E](../results/current_panels.md#figs3e), [Figure S3F](../results/current_panels.md#figs3f), [Figure S3G](../results/current_panels.md#figs3g), [Figure S3H](../results/current_panels.md#figs3h).

**Supporting role** — HPC producers of the FCG, GDX hormone-replacement, CF453, human and P14 cohort handoffs that Workflow 19 replays, including the FCG all-nucleus exports for S3. Recorded for method transparency; public reruns start from the handoff files. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** The zonation script has no CLI, validate-only mode or source guard: sourcing or Rscript executes every part from raw import onwards, and the public pipeline does not run it. The nucleus exporter recomputes the Y-linked list from the object's feature metadata, checks that the count matrix never exceeds the recorded UMI and gene totals, and compares its summed marker values with Seurat::DotPlot for the 25 S3G genes (tolerance 1e-10). It recomputes the S3G markers on the 43 FCG mice with figure_s5.R's FindAllMarkers settings and compares them with the executed all-nuclei table in marker_check.csv; --check-executed-markers also reruns FindAllMarkers on all nuclei, which reproduced the executed table to 4e-14 on 9 December 2026. --validate-only runs the checks without writing.

**Writes / overwrite behavior:** The zonation script writes fixed filenames under the cohort directory and overwrites them in place; override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere. The nucleus exporter writes only to a new --output directory, through a staging directory beside it.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG alignments and sample workbook<br>Raw sci-RNA-seq counts and mouse/genotype metadata for Part 0. | `/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20240524_36047_sx42b/36047/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/sci_metadata.xlsx` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |
| Zonation marker candidates<br>Marker panel scored with UCell. | `/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/gene_lists/Zonation_Genes.csv` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |
| Annotated FCG object, executed S3G marker table and Y-linked gene list<br>Inputs of 00b_fcg_nucleus_exports.R: the 466,412-nucleus annotated object written by Part 0, the all-nuclei FindAllMarkers table that figure_s5.R wrote (kept as the reference the 43-mouse markers are compared with) and the Y-linked gene list that figure_s4.R wrote. | `<fcg-object>/annotated.rds`<br>`<fcg-figure-sources>/FigS3G_celltype_markers.csv`<br>`<fcg-figure-sources>/genes_Y.csv` | external<br>nucleus_exports | External / runtime-supplied<br>Local HPC files, never committed; the object needs about 43 GB once loaded and the run about 85 GB in all. Pass each path with --object, --markers and --genes-y. Their hashes are in docs/provenance/fcg_nucleus_exports_20261209.csv. |

| Output | Location | Mode |
| --- | --- | --- |
| Nucleus objects and whole-cell pseudobulks | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/{imported,filtered,clustered,doubletless,annotated}.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_pseudobulks.rds` | all |
| Scored hepatocytes, zone pseudobulks, marker ledger and nucleus scores (handoff 1_fcg_zonation) | `<fcg-handoff>/pcppheps_score.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/fcg_zonation_pseudobulks_score.rds`<br>`<fcg-handoff>/zonation_score_marker_detection.csv`<br>`<fcg-handoff>/zonation_score_per_nucleus.csv.gz` | all |
| All-nucleus QC, cell-type and marker-expression exports for Workflow 19 --cohort=atlas | `<fcg-nucleus-exports>/fcg_all_nuclei.csv.gz`<br>`<fcg-nucleus-exports>/fcg_marker_expression_by_mouse.csv.gz`<br>`<fcg-nucleus-exports>/genes_Y.csv`<br>`<fcg-nucleus-exports>/FigS3G_celltype_markers.csv`<br>`<fcg-nucleus-exports>/FigS3G_celltype_markers_executed_all_nuclei.csv`<br>`<fcg-nucleus-exports>/marker_check.csv`<br>`<fcg-nucleus-exports>/dotplot_check.csv`<br>`<fcg-nucleus-exports>/count_matrix_check.csv` | nucleus_exports |
**Important distinctions:**

- Producer of all three 1_fcg_zonation handoff files that Workflow 19 --cohort=fcg reads (S14G, S13B, S13A, S14A, Table S22).
- Its counts are committed as data/RNA/cell_type_counts/fcg_cell_types, which Workflow 19 reads for S4C/S4D.
- Byte-identical to the handoff files recorded in docs/provenance/james_cohort_inputs_20261204.csv (SHA-256 checked 2026-12-09). Body unmodified from the run that produced them; only a provenance header was prepended.
- 00b_fcg_nucleus_exports.R supplies Workflow 19 --cohort=atlas (S3A–E, S3F, S3G, S3H). It exports all 466,412 nuclei, XYT-WT included; Workflow 19 selects the 43 FCG mice. The S3G markers are computed on the 43 FCG mice only; they select the same 25 genes as the executed all-nuclei table, with three stellate-cell markers in a different order. Its 9 December 2026 run is hashed in docs/provenance/fcg_nucleus_exports_20261209.csv and stays local.

**Code checked:** [scripts/workflows/00b_fcg_zonation_preprocessing.R](../scripts/workflows/00b_fcg_zonation_preprocessing.R), [scripts/workflows/00b_fcg_nucleus_exports.R](../scripts/workflows/00b_fcg_nucleus_exports.R).


## Workflow 00c

**GDX and hormone-replacement preprocessing — optional_external_inactive_reference**

Import, QC and annotation of the gonadectomy cohort with UCell zone assignment and animal x zone pseudobulks, then a re-processing of the full eight-group csb177 hormone-replacement cohort.

**Entry:** `scripts/workflows/00c_gdx_zonation_preprocessing.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S17C](../results/current_panels.md#figs17c).

**Supporting role** — HPC producers of the FCG, GDX hormone-replacement, CF453, human and P14 cohort handoffs that Workflow 19 replays, including the FCG all-nucleus exports for S3. Recorded for method transparency; public reruns start from the handoff files. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** No CLI, validate-only mode or source guard: sourcing or Rscript executes every part from raw import onwards. Not run by the public pipeline or by this registration.

**Writes / overwrite behavior:** Writes fixed filenames under the cohort directory and overwrites them in place. Override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| GDX alignments, workbook and annotation<br>Raw counts, mouse/pump metadata and the shared GTF. | `/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20261103_41064_gdxhr/41064/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/sci_metadata.xlsx`<br>`/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |
| Zonation marker candidates<br>Marker panel scored with UCell. | `/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/gene_lists/Zonation_Genes.csv` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |

| Output | Location | Mode |
| --- | --- | --- |
| Four-group nucleus objects, whole-cell and zone pseudobulks | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/{imported,annotated}.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/gdx_pseudobulks.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/pcppheps_score.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/gdx_zonation_pseudobulks_score.rds` | all |
| Eight-group hormone-replacement outputs (handoff 2_gdx_hormone_replacement) | `<gdx-handoff>/gdx_pseudobulks_8group.rds`<br>`<gdx-handoff>/mice_used_38.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gdx_sci/hormone_arms/{annotated_8group.rds,pcppheps_score_8group.rds,nuclei_per_mouse_celltype.csv}` | all |
**Important distinctions:**

- Of the 2_gdx_hormone_replacement handoff it produces only gdx_pseudobulks_8group.rds and mice_used_38.csv (written as hormone_arms/mice_used.csv). The roster, workbook and lipid files come from elsewhere.
- Its counts are committed as data/RNA/cell_type_counts/gdx_cell_types, which Workflow 19 reads for S4C/S4D.
- Byte-identical to the handoff files recorded in docs/provenance/james_cohort_inputs_20261204.csv (SHA-256 checked 2026-12-09). Body unmodified from the run that produced them; only a provenance header was prepended.

**Code checked:** [scripts/workflows/00c_gdx_zonation_preprocessing.R](../scripts/workflows/00c_gdx_zonation_preprocessing.R).


## Workflow 00d

**CF453 Western-diet hepatocyte zonation preprocessing — optional_external_inactive_reference**

Attach the upstream scANVI labels to the imported CF453 object, extract hepatocytes, assign zones with UCell and build cf453_id x zone pseudobulks. The labels come from the upstream preprocessing of this cohort, which is not in this repository. Figure 6 uses scripts/reports/cf453_reprocessing.R instead, which selects the hepatocytes from the counts without those labels and then runs the zonation section of this script.

**Entry:** `scripts/workflows/00d_wdsd_zonation_preprocessing.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S18D](../results/current_panels.md#figs18d), [Figure S18E](../results/current_panels.md#figs18e).

**Supporting role** — HPC producers of the FCG, GDX hormone-replacement, CF453, human and P14 cohort handoffs that Workflow 19 replays, including the FCG all-nucleus exports for S3. Recorded for method transparency; public reruns start from the handoff files. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** No CLI, validate-only mode or source guard: sourcing or Rscript executes every part from raw import onwards. Not run by the public pipeline or by this registration.

**Writes / overwrite behavior:** Writes fixed filenames under the cohort directory and overwrites them in place. Override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Imported CF453 object and scANVI labels<br>Raw-count Seurat import and per-nucleus scANVI cell-type labels. | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/wdsd_sci/imported.rds`<br>`<cf453-handoff>/cell_metadata.csv (not tracked here)` | external<br>all | External / runtime-supplied<br>Runtime-supplied; the label file is also in the 3_cf453_qc handoff and is no longer tracked here. Neither the import step for imported.rds nor the upstream code that made the labels is in this repository. |
| Zonation marker candidates<br>Marker panel scored with UCell. | `/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/gene_lists/Zonation_Genes.csv` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |

| Output | Location | Mode |
| --- | --- | --- |
| Hepatocyte objects, zone pseudobulks, marker ledger and nucleus scores | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/wdsd_sci/{wdsd_heps,wdsd_hep_pseudobulks,wdsd_heps_zonation_score,wdsd_zonation_pseudobulks_score}.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/wdsd_sci/zonation_score_marker_detection.csv`<br>`<cf453-handoff>/zonation_score_per_nucleus.csv.gz` | all |
**Important distinctions:**

- Of the 3_cf453_qc handoff it produces only zonation_score_per_nucleus.csv.gz; the scANVI label file is its input.
- Byte-identical to the handoff files recorded in docs/provenance/james_cohort_inputs_20261204.csv (SHA-256 checked 2026-12-09). Code unmodified from the run that produced them; only comments were added.
- The upstream scVI/scANVI code is not in this repository; what that route did, and the two things the current analysis still inherits from it, are recorded in the workflow plan. The archived run is the most likely source of the label file, not a verified one.

**Code checked:** [scripts/workflows/00d_wdsd_zonation_preprocessing.R](../scripts/workflows/00d_wdsd_zonation_preprocessing.R), [scripts/reports/cf453_reprocessing.R](../scripts/reports/cf453_reprocessing.R).


## Workflow 00e

**Human liver snRNA-seq (GSE210077) preprocessing and mouse comparison — optional_external_inactive_reference**

Process the Rahman et al. human liver cohort from per-sample matrices to hepatocytes, zones and donor x zone pseudobulks, resolve mouse-human orthologues, then fit per-donor sex contrasts and the mouse comparison.

**Entry:** `scripts/workflows/00e_human_snrnaseq_preprocessing.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Supporting role** — HPC producers of the FCG, GDX hormone-replacement, CF453, human and P14 cohort handoffs that Workflow 19 replays, including the FCG all-nucleus exports for S3. Recorded for method transparency; public reruns start from the handoff files. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** No CLI, validate-only mode or source guard: sourcing or Rscript executes every part from raw import onwards. Not run by the public pipeline or by this registration.

**Writes / overwrite behavior:** Writes fixed filenames under the cohort directory and overwrites them in place. Override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| GEO raw matrices and SOFT metadata<br>Public per-sample count matrices and donor sex, age and disease annotations. | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman/raw`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman/GSE210077_family.soft.gz` | external<br>all | External / runtime-supplied<br>Public GEO download (GSE210077) staged locally; not shipped. |
| Mouse comparison tables and orthologue table<br>Manuscript mouse tables S3, S8, S10 and S14 and an optional supplied orthologue map; babelgene fills the rest. | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman/{TableS3,TableS8,TableS10,TableS14}.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman/mouse_human_orthologs.tsv` | external<br>all | External / runtime-supplied<br>Local copies of manuscript supplementary tables; the orthologue table is optional. |

| Output | Location | Mode |
| --- | --- | --- |
| Handoff 5_human_snrnaseq files | `<human-handoff>/human_rahman_zone_pseudobulk.rds`<br>`<human-handoff>/human_rahman_orthologs_resolved.csv`<br>`<human-handoff>/human_rahman_cells.csv.gz`<br>`<human-handoff>/human_rahman_samples.csv` | all |
| Per-run fits and figures | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman/human_rahman_*_<run_tag>.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/human/rahman/human_rahman_figures_<run_tag>.pdf` | all |
**Important distinctions:**

- Produces four of the five 5_human_snrnaseq handoff files. human_rahman_fitted_donors.csv is listed in the script header but no line of this script writes it.
- Part I is skipped while human_rahman_cells.csv.gz and the zone pseudobulk exist; delete them or set rebuild <- TRUE to recompute.
- Byte-identical to the handoff files recorded in docs/provenance/james_cohort_inputs_20261204.csv (SHA-256 checked 2026-12-09). Body unmodified from the run that produced them; only a provenance header was prepended.

**Code checked:** [scripts/workflows/00e_human_snrnaseq_preprocessing.R](../scripts/workflows/00e_human_snrnaseq_preprocessing.R).


## Workflow 00f

**P14 liver sci-RNA-seq preprocessing — optional_external_inactive_reference**

Import the csb303 P14 liver experiment, merge its two sequencing batches, filter, cluster, remove doublets, annotate broad cell types, assign sex from expression and build pseudobulks; a final section checks zonation feasibility against the adult FCG scores.

**Entry:** `scripts/workflows/00f_p14_preprocessing.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Supporting role** — HPC producers of the FCG, GDX hormone-replacement, CF453, human and P14 cohort handoffs that Workflow 19 replays, including the FCG all-nucleus exports for S3. Recorded for method transparency; public reruns start from the handoff files. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** No CLI, validate-only mode or source guard: sourcing or Rscript executes every part from raw import onwards. Not run by the public pipeline or by this registration.

**Writes / overwrite behavior:** Writes fixed filenames under the cohort directory and overwrites them in place. Override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| P14 alignments, workbook and annotation<br>Raw counts for both batches, sample metadata and the shared GTF. | `/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20261129_44766/44766/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20261129_44847/44847/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/erc_synergy_sci/metadata.xlsx`<br>`/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |
| Adult FCG scored hepatocytes and marker candidates<br>Adult reference for the zonation feasibility section only. | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/fcg_sci/pcppheps_score.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/gene_lists/Zonation_Genes.csv` | 00b<br>zonation feasibility | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |

| Output | Location | Mode |
| --- | --- | --- |
| P14 objects, sex calls, QC and pseudobulks (handoff 4_p14) | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/p14_sci/{imported,filtered,clustered,doubletless,annotated}.rds`<br>`<p14-handoff>/p14_pseudobulks.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/p14_sci/sex_assignment.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/p14_sci/qc_summary.csv` | all |
| Zonation feasibility check | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/p14_sci/zonation_feasibility/` | zonation feasibility |
**Important distinctions:**

- Producer of p14_pseudobulks.rds, the single 4_p14 handoff file that Workflow 19 --cohort=p14 reads (S5A-B, Table S9).
- Byte-identical to the handoff files recorded in docs/provenance/james_cohort_inputs_20261204.csv (SHA-256 checked 2026-12-09). Body unmodified from the run that produced them; only a provenance header was prepended.

**Code checked:** [scripts/workflows/00f_p14_preprocessing.R](../scripts/workflows/00f_p14_preprocessing.R).


## Workflow 00g

**FACS-sorted 2n/4n liver nucleus sci-RNA-seq preprocessing — optional_external_inactive_reference**

Import the three sci-RNA-seq runs of FACS-sorted 2n and 4n liver nuclei from eight mice, merge them, filter, cluster, remove doublets, annotate broad cell types, assign sex from expression, score hepatocyte zonation with the published markers and report the pericentral share by sex within each ploidy fraction.

**Entry:** `scripts/workflows/00g_ploidy_sorted_preprocessing.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S14D](../results/current_panels.md#figs14d).

**Supporting role** — Preprocessing behind Figure S14D: sci-RNA-seq of 2n and 4n liver nuclei sorted by DNA content from eight standard-diet animals of the chronic Western diet cohort, scored with the published markers of Figure 4A. Among zone-assigned nuclei, 4n nuclei are the more pericentral ones (4n minus 2n +19.4 percentage points, 95% CI +8.7 to +30.2; +20.5 after depth matching), whereas inflation of the female share by binucleation needs 2n nuclei to be. Of all hepatocyte nuclei the difference is +28.9 points, most of it because 2n nuclei are left unassigned more often. The sort measures nuclear ploidy and not binucleation. Sorting was stopped per sample, so total nuclei per mouse are not comparable, and eight wells of 2n against four of 4n nuclei were loaded per mouse by design, so the sequenced 2n:4n share is not a result. Four animals per sex are too few to retest the sex difference of Figure 4A. The numbers recorded here before 25 December 2026 (+0.186) came from the run that commit 7ba95b5 corrected. See [section 04](../results/current_panels.md#section-04).

**Validation:** PLOIDY_STAGE selects import, main or all; there is no validate-only mode. The sex block stops the run if the expression call disagrees with the sorting record, if Xist fails to separate the sexes tenfold, if chrY fails to separate them threefold in the right direction, or if the two fractions or three runs of one animal disagree.

**Writes / overwrite behavior:** Writes fixed filenames under the cohort directory and overwrites them in place. Override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Sorted 2n/4n alignments, sorting workbook and annotation<br>Raw counts for the three runs, the sorting and husbandry record, and the shared GTF. | `/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20261109_45097_oskar/45097/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20261109_45144_oskar/45144/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20261109_45178_oskar/45178/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/oskar/20251103/metadata.xlsx`<br>`/omics/groups/OE0538/internal/users/j083d/sci-fcg/data/annotations/gencode.vM34.basic.annotation.gtf` | external<br>all | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT/FCGL_ROOT to point at a copy. |
| Published zonation marker list<br>The same published markers Figure S14G uses, so the per-fraction score is the Figure S14G metric. | `data/RNA/zonation/current/Zonation_Genes.csv` | curated<br>all | Shipped in Git<br>Shipped in Git; the script resolves it relative to the repository root, so run from there. |

| Output | Location | Mode |
| --- | --- | --- |
| Sorted-ploidy objects, sex calls, QC and per-fraction zonation | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/ploidy_sci/{imported_uncapped,imported,filtered,clustered,doubletless,annotated}.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/ploidy_sci/sex_assignment.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/ploidy_sci/sex_assignment_per_run.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/ploidy_sci/cell_type_by_library.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/ploidy_sci/ploidy_pseudobulks.rds` | all |
**Important distinctions:**

- Answers a Goldfarb et al. 2022 objection to Figure S14G by direction: 4n nuclei are the more pericentral ones (4n minus 2n +19.4 percentage points of zone-assigned nuclei, 95% CI +8.7 to +30.2, primary score space), whereas inflation by binucleation would need 2n nuclei to be. The difference is clear in males (+29.7) and smaller in females (+9.2, p = 0.12). Of all hepatocyte nuclei it is +28.9, most of it because 2n nuclei are left unassigned more often (35.7% against 11.1%).
- Sorting was stopped per sample, so total nuclei per mouse are not comparable; within a sample the 2n:4n proportion is unbiased at the sorter. The sequenced nuclei do not keep it, because eight wells of 2n and four of 4n nuclei were loaded per mouse by design, so no 2n:4n share is reported.
- Does NOT measure binucleation. FACS on DNA content sorts nuclear ploidy: a binucleated hepatocyte contributes two 2n nuclei and a mononuclear polyploid hepatocyte one 4n nucleus, and this sort does not distinguish them. The binucleation hypothesis itself is addressed by the cell-level Xenium data of Workflow 44.
- Eight mice, four per sex, the standard-diet animals cf453-2 to -5, -15 and -19 to -21, and not the 43 Figure S14G animals; underpowered for the published per-animal difference. Supporting evidence about the behaviour of the measure, never a re-analysis of Figure S14G.
- The chrY separation threshold is threefold here, not the tenfold of 00F, because these sixteen libraries are combinatorially indexed together and every library sits on ambient cDNA pooled from all sixteen; Xist escapes that floor and keeps the tenfold test. The reasoning is recorded at the assertion.
- The per-nucleus calls, the per-animal table, the marker detection and the sex assignment are tracked in data/cohorts/ploidy_sorted/; Workflow 29 --nuclear-ploidy reads them and draws Figure S14D.

**Code checked:** [scripts/workflows/00g_ploidy_sorted_preprocessing.R](../scripts/workflows/00g_ploidy_sorted_preprocessing.R), [scripts/reports/cf453_unsorted_zonation_reference.R](../scripts/reports/cf453_unsorted_zonation_reference.R).


## Workflow 00h

**Pnpla3-knockout adult liver sci-RNA-seq preprocessing — optional_external_inactive_reference**

Import the two sci-RNA-seq alignment runs of the csb264 Pnpla3-knockout liver cohort, merge them, filter, cluster, remove doublets, annotate broad cell types, assign sex from expression, check Pnpla3 against the recorded genotype, score hepatocyte zonation with the published markers and report the hepatocyte sex contrast in the control animals.

**Entry:** `scripts/workflows/00h_pnpla3_zonation_preprocessing.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S13G](../results/current_panels.md#figs13g).

**Validation:** PNPLA3_STAGE selects import, main, zonation or all; there is no validate-only mode. The run stops if an animal is missing from both runs, if the two runs share a barcode, if Xist fails to separate the sexes tenfold or chrY threefold, if Pnpla3 is not lower in the knockout animals, or if the control contrast does not hold seven females and five males. A sex call that disagrees with the record is a warning.

**Writes / overwrite behavior:** Writes fixed filenames under the cohort directory and overwrites them in place. Override DO_ROOT and FCGL_ROOT to direct a rerun elsewhere.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Pnpla3 alignments, workbook and annotation<br>Raw counts for both runs, the recorded sex and genotype of each animal, and the shared GTF. | `/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20270101_42888/42888/alignment`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/processed_sci-seq_data/20270101_44767/44767/alignment`<br>`<FCGL_MISC_ROOT>/pnpla3ko_sci/metadata_pnpla3ko_sci.xlsx`<br>`<FCGL_GTF_VM34>` | external<br>import | External / runtime-supplied<br>External DKFZ/HPC input, not a public-clone prerequisite. Override DO_ROOT, FCGL_MISC_ROOT and FCGL_GTF_VM34 to point at copies. |
| Published zonation marker list<br>The same published markers Figure S14G uses. | `data/RNA/zonation/current/Zonation_Genes.csv` | curated<br>zonation | Shipped in Git<br>Shipped in Git; the script resolves it relative to the repository root, so run from there. |

| Output | Location | Mode |
| --- | --- | --- |
| Pnpla3 objects, sex calls, genotype check, QC and pseudobulks | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/{imported,filtered,clustered,doubletless,annotated,pnpla3_pseudobulks}.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/sex_assignment.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/genotype_check.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/qc_summary.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/cell_type_by_sample.csv` | import, main |
| Hepatocyte zonation and control-only sex contrasts | `/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/{pcppheps_score,pnpla3_zonation_pseudobulks_score}.rds`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/zonation_score_marker_detection.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/zonation_score_per_nucleus.csv.gz`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/per_mouse_zonation.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/sex_contrast_controls_hepatocytes.csv`<br>`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data/pnpla3_sci/sex_contrast_controls_by_zone.csv` | zonation |
**Important distinctions:**

- 21 animals: seven female controls, nine female knockouts and five male controls. There are no male knockouts, so sex is contrasted in controls only and genotype in females only.
- Each run aligned 17 of the 21 libraries; together they cover all 21. Thirteen animals have nuclei from both runs and eight from one, which is recorded per animal and not corrected for.

**Code checked:** [scripts/workflows/00h_pnpla3_zonation_preprocessing.R](../scripts/workflows/00h_pnpla3_zonation_preprocessing.R).


## Workflow 01

**Local pseudobulk preparation and QC — local_preparation_not_public_prerequisite**

Convert original whole-cell-type pseudobulks to main split CSVs; optional current FCG zonation and legacy GDX conversions.

**Entry:** `scripts/workflows/01_data_preparation_qc.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 1B](../results/current_panels.md#fig1b), [Figure 2A](../results/current_panels.md#fig2a), [Figure 2B](../results/current_panels.md#fig2b), [Figure S1A](../results/current_panels.md#figs1a), [Figure S4F](../results/current_panels.md#figs4f), [Table S8](../results/current_panels.md#tables8).

**Supporting role** — Raw sci-RNA-seq reference and local pseudobulk preparation. The current score-based zone CSV transports are supplied separately. See [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** No CLI/source guard/validate-only. Whole body executes; optional sections cannot bypass earlier mandatory main RDS. DATASETS source validation is a separate helper, not entry dry-run.

**Writes / overwrite behavior:** Writes fixed data/RNA and results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc paths and can overwrite curated inputs; use isolated checkout/copy.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Main FCG pseudobulk object<br>Mandatory first input of complete script. | `data/RNA/fcg_pseudobulks.rds` | external<br>default full body | Local-only; restore or regenerate<br>Ignored local Seurat object; public scientific reruns use already supplied CSVs instead. |
| Overview workbook<br>Metadata/PCA merge. | `data/Suppl_Table_1_OverviewData.xlsx` | curated<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Current FCG transport<br>Optional section11 current scale.data/typed profile metadata source. | `data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`<br>`registry:current_fcg_zonation_transport → data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json` | curated<br>section11 if manifest exists | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Legacy whole-cell-type GDX pseudobulk object<br>Optional section12 source for02 GDX RNA validation. | `data/RNA/gdx_pseudobulks.rds` | external<br>section12 if local RDS exists | Local-only; restore or regenerate<br>Ignored local object. Workflow 05 uses the separate paired-zone GDX source. |

| Output | Location | Mode |
| --- | --- | --- |
| Main RNA inputs | `data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv`<br>`data/RNA/meta_data_df.csv` | default |
| Preparation QC | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/data_quality_report.txt`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/pseudobulk_per_biosample.pdf`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/pseudobulk_per_celltype.pdf`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/sample_celltype_design.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/experimental_design.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/PCA_*.pdf` | default |
| Current FCG compatibility CSVs | `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`data/RNA/zonation/current/fcg/meta_data_df_zonation.csv`<br>`registry:current_fcg_zonation_csv → data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`registry:current_fcg_zonation_metadata → data/RNA/zonation/current/fcg/meta_data_df_zonation.csv` | optional section11 |
| Legacy GDX RNA validation CSVs | `data/RNA/scaled_RNA_gdxhr_1.csv`<br>`data/RNA/scaled_RNA_gdxhr_2.csv`<br>`data/RNA/scaled_RNA_gdxhr_3.csv`<br>`data/RNA/meta_data_df_gdxhr.csv` | optional section12 |

**Command examples** (not executed by this documentation audit):

Executes full local preparation with fixed-path writes; needs ignored main RDS.

```sh
Rscript scripts/workflows/01_data_preparation_qc.R
```

**Important distinctions:**

- Main CSVs feed02/04; main RNA metadata also filters03 cohort.
- Only02 consumes the GDX RNA CSVs;03 GDX lipid analysis reads its own experimental CSV.
- Section11 can regenerate the optional FCG compatibility pair. Workflow 05 defaults to the current transport.
- DATASETS does not redirect hardcoded whole-FCG/GDX RDS paths.

**Code checked:** [scripts/workflows/01_data_preparation_qc.R](../scripts/workflows/01_data_preparation_qc.R), [scripts/config/datasets.R](../scripts/config/datasets.R), [scripts/core/pseudobulk_csv.R](../scripts/core/pseudobulk_csv.R).


## Workflow 02

**FCG RNA differential analysis — public_science_fixed_output**

Fit main cell-type RNA contrasts, pathway/TF activities and optional validation displays.

**Entry:** `scripts/workflows/02_fcg_pseudobulk_analysis.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 2A](../results/current_panels.md#fig2a), [Figure 2F](../results/current_panels.md#fig2f), [Figure 3K](../results/current_panels.md#fig3k), [Figure S2F](../results/current_panels.md#figs2f), [Figure S3I](../results/current_panels.md#figs3i), [Figure S4A](../results/current_panels.md#figs4a), [Figure S4B](../results/current_panels.md#figs4b), [Figure S4C](../results/current_panels.md#figs4c), [Figure S4D](../results/current_panels.md#figs4d), [Figure S4E](../results/current_panels.md#figs4e), [Figure S4F](../results/current_panels.md#figs4f), [Figure S5A](../results/current_panels.md#figs5a), [Figure S5B](../results/current_panels.md#figs5b), [Figure S5C](../results/current_panels.md#figs5c), [Figure S5E](../results/current_panels.md#figs5e), [Figure S6A](../results/current_panels.md#figs6a), [Figure S6B](../results/current_panels.md#figs6b), [Figure S6C](../results/current_panels.md#figs6c), [Figure S6D](../results/current_panels.md#figs6d), [Figure S6E](../results/current_panels.md#figs6e), [Figure S6F](../results/current_panels.md#figs6f), [Figure S6G](../results/current_panels.md#figs6g), [Figure S6H](../results/current_panels.md#figs6h), [Figure S7B](../results/current_panels.md#figs7b), [Figure S14C](../results/current_panels.md#figs14c), [Figure S14F](../results/current_panels.md#figs14f), [Figure S20B](../results/current_panels.md#figs20b), [Figure S21C](../results/current_panels.md#figs21c), [Figure S7A](../results/current_panels.md#figs7a), [Figure S7E](../results/current_panels.md#figs7e), [Figure S7F](../results/current_panels.md#figs7f), [Figure S7G](../results/current_panels.md#figs7g), [Table S4](../results/current_panels.md#tables4), [Table S6](../results/current_panels.md#tables6), [Table S7](../results/current_panels.md#tables7), [Table S8](../results/current_panels.md#tables8), [Table S9](../results/current_panels.md#tables9), [Table S10](../results/current_panels.md#tables10), [Table S11](../results/current_panels.md#tables11), [Table S12](../results/current_panels.md#tables12), [Table S14](../results/current_panels.md#tables14), [Table S15](../results/current_panels.md#tables15), [Table S32](../results/current_panels.md#tables32).

**Validation:** No CLI/source guard/validate-only; source or Rscript executes all sections. vsn is loaded even if proteomics input is absent.

**Writes / overwrite behavior:** Overwrites fixed results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk paths; use isolated checkout/copy.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Main FCG RNA CSVs and profile metadata<br>Supplied main pseudobulk expression and annotation; no need to rerun01. | `data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv`<br>`data/RNA/meta_data_df.csv` | 01<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Mouse overview<br>RNA sample-name-to-group/allosome merge. | `data/Suppl_Table_1_OverviewData.xlsx` | curated<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Pathway and TF resources<br>GO ULM minsize5; TF ULM minsize20. | `support/m5.all.v2023.2.Mm.symbols.gmt`<br>`support/TF_regulons.RData`<br>`support/Gonadal_Hormone_Genes.csv` | curated<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Legacy GDX RNA validation<br>Independent legacy GDX RNA comparisons, not17 paired-zone GDX. | `data/RNA/scaled_RNA_gdxhr_1.csv`<br>`data/RNA/scaled_RNA_gdxhr_2.csv`<br>`data/RNA/scaled_RNA_gdxhr_3.csv`<br>`data/RNA/meta_data_df_gdxhr.csv` | 01<br>optional when all four files exist | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Xenium gene panel<br>Select genes from FCG DE for a panel-restricted volcano; no Xenium measurement read. | `support/FCGL_Xenium_Panel.csv` | curated<br>optional if file exists | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| WT bulk proteomics<br>Optional bulk proteomics normalization/DE validation. | `data/proteomics/wt_liver_proteomics.csv` | curated<br>optional when the file exists | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Main RNA DE/statistics | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/tval_full_df.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/tval_full_df.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | default |
| RNA enrichment | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/pathway_scores_df_all.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/tf_scores_df_all.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/*.pdf` | default |
| RNA figures | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pca/*.pdf`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/volcanos/*.pdf` | default |
| Legacy GDX results | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/gdxrh/gdhxr_groups_ttop_list.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/gdxrh/gdhxr_groups_tval_df.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/gdx_validation_comparison.pdf` | optional GDX |
| Optional validation displays and proteomics source tables | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/xenium_validation_volcano.pdf`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteo_validation_comparison.pdf`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv` | optional panel/proteomics |

**Command examples** (not executed by this documentation audit):

Runs RNA analyses and available optional branches; writes fixed result paths.

```sh
Rscript scripts/workflows/02_fcg_pseudobulk_analysis.R
```

**Important distinctions:**

- Current04/05 do not consume02 DE.
- PCA checked group metadata is used by independent11/frozen-reference consumers; optional09 uses its separately curated hepatocyte signature.
- Xenium panel restriction is not independent spatial validation or a10 output dependency.

**Code checked:** [scripts/workflows/02_fcg_pseudobulk_analysis.R](../scripts/workflows/02_fcg_pseudobulk_analysis.R), [scripts/core/data_loading.R](../scripts/core/data_loading.R).


## Workflow 03

**FCG lipid differential analysis — public_science_fixed_output**

Fit lipid mean-abundance contrasts, class enrichment, optional GDX lipid comparison, network and bubble displays.

**Entry:** `scripts/workflows/03_fcg_lipidomic_analysis.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 1A](../results/current_panels.md#fig1a), [Figure 1B](../results/current_panels.md#fig1b), [Figure 1C](../results/current_panels.md#fig1c), [Figure 1D](../results/current_panels.md#fig1d), [Figure 1E](../results/current_panels.md#fig1e), [Figure 1F](../results/current_panels.md#fig1f), [Figure 1G](../results/current_panels.md#fig1g), [Figure 1H](../results/current_panels.md#fig1h), [Figure 1I](../results/current_panels.md#fig1i), [Figure 1J](../results/current_panels.md#fig1j), [Figure 1K](../results/current_panels.md#fig1k), [Figure 3B](../results/current_panels.md#fig3b), [Figure 3C](../results/current_panels.md#fig3c), [Figure S1A](../results/current_panels.md#figs1a), [Figure S1B](../results/current_panels.md#figs1b), [Figure S1C](../results/current_panels.md#figs1c), [Figure S1D](../results/current_panels.md#figs1d), [Figure S1E](../results/current_panels.md#figs1e), [Figure S1F](../results/current_panels.md#figs1f), [Figure S1G](../results/current_panels.md#figs1g), [Figure S1H](../results/current_panels.md#figs1h), [Figure S2A](../results/current_panels.md#figs2a), [Figure S2B](../results/current_panels.md#figs2b), [Figure S2C](../results/current_panels.md#figs2c), [Figure S2D](../results/current_panels.md#figs2d), [Figure S2E](../results/current_panels.md#figs2e), [Figure S5D](../results/current_panels.md#figs5d), [Figure S5G](../results/current_panels.md#figs5g), [Figure S5H](../results/current_panels.md#figs5h), [Figure S5I](../results/current_panels.md#figs5i), [Figure S8A](../results/current_panels.md#figs8a), [Figure S8B](../results/current_panels.md#figs8b), [Figure S8C](../results/current_panels.md#figs8c), [Figure S12A](../results/current_panels.md#figs12a), [Figure S19A](../results/current_panels.md#figs19a), [Figure S19B](../results/current_panels.md#figs19b), [Figure S19C](../results/current_panels.md#figs19c), [Figure S19E](../results/current_panels.md#figs19e), [Figure S19G](../results/current_panels.md#figs19g), [Figure S19K](../results/current_panels.md#figs19k), [Figure S19L](../results/current_panels.md#figs19l), [Figure S19M](../results/current_panels.md#figs19m), [Figure S20B](../results/current_panels.md#figs20b), [Figure 5C](../results/current_panels.md#fig5c), [Table S1](../results/current_panels.md#tables1), [Table S2](../results/current_panels.md#tables2), [Table S3](../results/current_panels.md#tables3), [Table S4](../results/current_panels.md#tables4), [Table S5](../results/current_panels.md#tables5), [Table S10](../results/current_panels.md#tables10).

**Validation:** No CLI/source guard/validate-only; source/Rscript executes body.

**Writes / overwrite behavior:** Fixed results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic outputs can be overwritten; isolated checkout/copy required to preserve curated outputs.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Curated main lipid data and mouse overview<br>Log2 lipid data and experimental groups. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`<br>`data/Suppl_Table_1_OverviewData.xlsx` | 49<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Main RNA mouse roster<br>Restrict main lipid models to RNA-shared mice; no02 DE needed. | `data/RNA/meta_data_df.csv` | 01<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| GDX lipid validation<br>Read original lipid experimental measurements directly. | `data/metabolomics/gdx_hormone_csb177_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>optional if file exists | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| LINEX2 adjacency<br>Significant lipid-reaction subnetwork. | `support/linex2_adjacency_matrix_OT.csv` | curated<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Main lipid DE | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv` | default |
| Class enrichment | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_scores.RData`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_plot.pdf` | default |
| Lipid figures/network | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/pca/*.pdf`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/volcanos/*.pdf`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/network/significant_lipids_network_SIF.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/network/significant_lipids_network_ATT.csv` | default |
| GDX lipid results | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gdxhr_t_table.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gdxhr_ttop_list.RData`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation.pdf`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation_by_sex.pdf`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation_source.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation_statistics.csv` | optional GDX |

**Command examples** (not executed by this documentation audit):

Runs main and available GDX lipid analysis, class/network/bubble displays.

```sh
Rscript scripts/workflows/03_fcg_lipidomic_analysis.R
```

**Important distinctions:**

- 03 intersects to43 RNA-shared FCG mice in supplied data; 08 also uses the 43 FCG mice (excludes XYT-WT).
- Feeds05 lipid DE/enrichment and06 structural input.
- No dependency on02 DE or02 GDX RNA results.

**Code checked:** [scripts/workflows/03_fcg_lipidomic_analysis.R](../scripts/workflows/03_fcg_lipidomic_analysis.R).


## Workflow 04

**MOFA integration and global networks — public_science_with_retained_model_cache**

Integrate main cell-type RNA/lipids, reuse/train factor models, extract weights/activity and global correlation networks.

**Entry:** `scripts/workflows/04_mofa_integration.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 3A](../results/current_panels.md#fig3a), [Figure 3B](../results/current_panels.md#fig3b), [Figure 3C](../results/current_panels.md#fig3c), [Figure 3F](../results/current_panels.md#fig3f), [Figure 3G](../results/current_panels.md#fig3g), [Figure S5E](../results/current_panels.md#figs5e), [Figure S9A](../results/current_panels.md#figs9a), [Figure S9C](../results/current_panels.md#figs9c), [Figure S9E](../results/current_panels.md#figs9e), [Figure S12A](../results/current_panels.md#figs12a), [Figure S12C](../results/current_panels.md#figs12c), [Figure S19K](../results/current_panels.md#figs19k), [Figure S19L](../results/current_panels.md#figs19l), [Figure S19M](../results/current_panels.md#figs19m), [Figure 4D](../results/current_panels.md#fig4d), [Table S16](../results/current_panels.md#tables16), [Table S18](../results/current_panels.md#tables18).

**Validation:** Reuse-only mode verifies the eleven exact saved models before any writes. No standalone validate-only mode. MOFA2 is required.

**Writes / overwrite behavior:** Overwrites prepared input, weights, factor/network outputs; skips existing individual HDF5 training files. Use isolated checkout/copy.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Main RNA inputs<br>Supplied main cell-type pseudobulk CSVs; no need to rerun01. | `data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv` | 01<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Lipid input<br>Whole-liver lipid vector, sample-intersected with RNA for six-view MOFA input. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Overview and regulatory resources<br>Factor group association and lipid-metabolism/TF annotations. | `data/Suppl_Table_1_OverviewData.xlsx`<br>`support/m5.all.v2023.2.Mm.symbols.gmt`<br>`support/TF_regulons.RData`<br>`support/Gonadal_Hormone_Genes.csv` | curated<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Pretrained model set<br>At least11 regex matches skip training; selects12factor model. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/RNA/mofa_res_*factor.hdf5` | frozen<br>default retained-cache mode | Shipped in Git<br>All11 factor5-15 models exist and are unignored in supplied public tree; MOFA2 R package required. |
| Fallback weights<br>Later fallback if model unavailable; does not bypass earlier training gate or unconditional MOFA2 helper import. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/main_model_RNA_lipid_weight.RData` | frozen<br>model unavailable | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Python trainer<br>Python mofapy2 training command with GPU then CPU retry. | `scripts/mofa/mofa2.py` | curated<br>automatic if fewer than11 matching HDF5 files | Shipped in Git<br>Python/mofapy2 needed only in training contingency. |

| Output | Location | Mode |
| --- | --- | --- |
| Prepared integration input | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/MOFA_data.RData` | default |
| Training input/models | `data/mofa/MOFA_RNA_data.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/RNA/mofa_res_*factor.hdf5` | automatic missing-cache training |
| Weight/factor products | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/main_model_RNA_lipid_weight.RData`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/factor_analysis/factor_enrichment_gonadal.RData`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/factor_analysis/*.pdf` | default |
| Global network products | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/gene_lipid_correlations_factor1.RData`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/gene_lipid_correlations_factor1.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_compressed_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_compressed_ATT.csv` | default |

**Command examples** (not executed by this documentation audit):

Full integration analysis; normally reuse retained11models, otherwise automatically train missing factors.

```sh
Rscript scripts/workflows/04_mofa_integration.R
```

Requires exactly the named models for factor counts 5–15 before writing and skips training. Use the parallel replay for a separate output tree.

```sh
Rscript scripts/workflows/04_mofa_integration.R --reuse-models-only --model-dir=results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/RNA
```

**Important distinctions:**

- Global07 uses permissive gene-lipid full network;12 pooled uses separately frozen sparse TF-gene-lipid branch/precursor.
- Current05/06 do not depend on04.
- Active MOON uses frozen precision inputs historically derived from04, not an automatic04 rerun.
- Generic MOFA_SETTINGS does not control this entry hardcoded factor loop/trainer options.
- Read-only --model-dir is available in --reuse-models-only mode. A missing model stops the run before result writes.

**Code checked:** [scripts/workflows/04_mofa_integration.R](../scripts/workflows/04_mofa_integration.R), [scripts/core/multiomics.R](../scripts/core/multiomics.R).


## Workflow 05

**Current FCG and paired gonadectomy zonation — current_component_public_CSV_inputs**

Run the FCG zonation models, networks and panels, or the paired gonadectomy model, from the current expanded-marker profiles.

**Entry:** `scripts/workflows/05_zonation_analysis.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S6E](../results/current_panels.md#figs6e), [Figure S6F](../results/current_panels.md#figs6f), [Figure S6G](../results/current_panels.md#figs6g), [Figure S6H](../results/current_panels.md#figs6h), [Figure S13A](../results/current_panels.md#figs13a), [Figure S13B](../results/current_panels.md#figs13b), [Figure S13G](../results/current_panels.md#figs13g), [Figure S14A](../results/current_panels.md#figs14a), [Figure S14B](../results/current_panels.md#figs14b), [Figure S14C](../results/current_panels.md#figs14c), [Figure S14F](../results/current_panels.md#figs14f), [Figure S14G](../results/current_panels.md#figs14g), [Figure S15H](../results/current_panels.md#figs15h), [Figure S17B](../results/current_panels.md#figs17b), [Figure S17C](../results/current_panels.md#figs17c), [Figure S17F](../results/current_panels.md#figs17f), [Figure S17G](../results/current_panels.md#figs17g), [Figure S17I](../results/current_panels.md#figs17i), [Figure S19G](../results/current_panels.md#figs19g), [Figure S19N](../results/current_panels.md#figs19n), [Figure S19O](../results/current_panels.md#figs19o), [Figure S19P](../results/current_panels.md#figs19p), [Figure 5A](../results/current_panels.md#fig5a), [Figure 5B](../results/current_panels.md#fig5b), [Figure 5C](../results/current_panels.md#fig5c), [Figure 5D](../results/current_panels.md#fig5d), [Figure 5F](../results/current_panels.md#fig5f), [Table S14](../results/current_panels.md#tables14), [Table S22](../results/current_panels.md#tables22), [Table S23](../results/current_panels.md#tables23), [Table S24](../results/current_panels.md#tables24), [Table S27](../results/current_panels.md#tables27), [Table S28](../results/current_panels.md#tables28), [Table S29](../results/current_panels.md#tables29).

**Supporting role** — Paired gonadectomy mode supplies a separate within-mouse RNA comparison. Saved outputs are in the section 04 gdx_zonation folder. See [section 04](../results/current_panels.md#section-04).

**Validation:** --validate-only checks the selected transport and pairing. FCG validates packages and runtime syntax using temporary compatibility files. GDX checks the paired profiles and limma.

**Writes / overwrite behavior:** Use a fresh --output outside the published and legacy roots. A completed FCG05 checkpoint or GDX result cache blocks repeating that cohort in the selected root. Files from partial runs can be rewritten.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Current FCG compatibility CSV pair<br>Compatibility matrix and metadata. Workflow 01 section 11 can regenerate this pair. | `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`data/RNA/zonation/current/fcg/meta_data_df_zonation.csv`<br>`registry:current_fcg_zonation_csv → data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`registry:current_fcg_zonation_metadata → data/RNA/zonation/current/fcg/meta_data_df_zonation.csv` | curated<br>FCG with explicit --input=DIR | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Current FCG transport<br>Workflow 05 verifies the manifest and materializes the engine's input pair from the supplied scale.data layer and profile metadata. | `data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_fcg_zonation/*.csv`<br>`registry:current_fcg_zonation_transport → data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json` | curated<br>default FCG | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Current GDX transport<br>Workflow 05 verifies the transport and uses the scaled RNA and counts for the paired sex-by-surgery-by-zone fit and gene eligibility. | `data/RNA/pseudobulk_csv/current_gdx_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_gdx_zonation/*.csv`<br>`registry:current_gdx_zonation_transport → data/RNA/pseudobulk_csv/current_gdx_zonation/manifest.json` | curated<br>--cohort=gdx | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Lipid and support data<br>Whole-liver associations; GO/TF annotation. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`<br>`support/m5.all.v2023.2.Mm.symbols.gmt`<br>`support/TF_regulons.RData`<br>`support/Gonadal_Hormone_Genes.csv` | 49<br>FCG | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Lipid DE and class enrichment<br>Class direction/order and lipid association presentation. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_scores.RData` | 03<br>FCG | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Frozen implementation engine<br>Read as text and adapted, not directly sourced. | `scripts/core/engines/05_zonation_analysis_legacy.R`<br>`registry:engine_fcg05 → scripts/core/engines/05_zonation_analysis_legacy.R` | frozen<br>FCG | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Current model/network results | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/fcg05_checkpoint.rds`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/zonation_ttop_list.RData`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/ttop_full_long.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/optimal_threshold_metrics.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/*.csv`<br>`registry:current_root → results/current` | default: generated below selected fresh --output; current_root paths identify the saved approved release only |
| FCG pathway, panel and runtime records | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/pathway_enrichment.RData`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/pathway_enrichment_fresh.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panels/`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/`<br>`results/runs/NAME/fcg_panel_manifest.csv`<br>`results/runs/NAME/runtime/05_zonation_analysis_versioned.R`<br>`results/runs/NAME/inputs/fcg/input_provenance.csv`<br>`registry:current_root → results/current` | FCG, with input provenance generated for direct transport input |
| Paired GDX contrasts, eligibility and result cache | `results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_zonation/new_results.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_zonation/new_summary.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_zonation/new_eligibility.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_zonation/gdx_paired_analysis.rds`<br>`registry:current_root → results/current` | --cohort=gdx: generated under the selected fresh --output |
| Figure S17G: Cers6 by gonadal sex inside each zone, with its tables | `results/current/04_pericentral_and_periportal_hepatocyte_bias/enzyme_zone_by_sex/`<br>`registry:current_root → results/current` | scripts/reports/enzyme_zone_by_sex.R --output=FRESH_DIR, after this workflow; reads the saved FCG contrasts and refits nothing |
| Figure S15H: Elovl3, Cers6, Mtmr11 and Fads2 by gonadal sex, with its tables | `results/current/04_pericentral_and_periportal_hepatocyte_bias/lipid_enzyme_zonation/`<br>`registry:current_root → results/current` | scripts/reports/zonation_lipid_enzymes.R --output=FRESH_DIR; reads the FCG zonation pseudobulk counts |
| Figure S17I: every gene zonated in opposite directions in the two gonadal sexes | `results/figure_panels/FigureS17/FigureS17I.pdf` | scripts/reports/zonation_inversions.R [--output=DIR]; reads the published all-gene zonation t statistics and refits nothing |

**Command examples** (not executed by this documentation audit):

Validate the current FCG inputs and runtime without saving results.

```sh
Rscript scripts/workflows/05_zonation_analysis.R --validate-only
```

Fit FCG, write the networks and panels and save the checkpoint for zonal Workflow 07.

```sh
Rscript scripts/workflows/05_zonation_analysis.R --output=results/runs/fcg_zonation_reproduction
```

Run the current paired gonadectomy zonation fit independently.

```sh
Rscript scripts/workflows/05_zonation_analysis.R --cohort=gdx --output=results/runs/gdx_zonation_reproduction
```

**Important distinctions:**

- The released FCG and GDX transports contain the supplied expanded-marker assignments.
- FCG fits retain explicit condition order, fresh ULM minsize15 and absent-category scalar handling.
- Workflow 07 uses the expanded-marker FCG result. Workflow 17 offers a batch run.
- Retrospective comparisons and Workflows 12/13 use explicit archive references.

**Code checked:** [scripts/workflows/05_zonation_analysis.R](../scripts/workflows/05_zonation_analysis.R), [scripts/core/zonation_inputs.R](../scripts/core/zonation_inputs.R), [scripts/core/zonation_update_fcg.R](../scripts/core/zonation_update_fcg.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R), [scripts/core/zonation_update_gdx.R](../scripts/core/zonation_update_gdx.R), [scripts/reports/enzyme_zone_by_sex.R](../scripts/reports/enzyme_zone_by_sex.R), [scripts/reports/zonation_lipid_enzymes.R](../scripts/reports/zonation_lipid_enzymes.R), [scripts/reports/zonation_inversions.R](../scripts/reports/zonation_inversions.R).


## Workflow 06

**Lipid-only structural regression — public_science_fixed_output**

Parse main lipid DE structures and fit class-specific logFC ~ chain_length + db_position + interaction.

**Entry:** `scripts/workflows/06_structural_analysis.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Manuscript references** — [Figure 1E](../results/current_panels.md#fig1e), [Figure 1F](../results/current_panels.md#fig1f), [Figure 1G](../results/current_panels.md#fig1g), [Figure 1H](../results/current_panels.md#fig1h), [Figure S8A](../results/current_panels.md#figs8a), [Figure S8B](../results/current_panels.md#figs8b).

**Supporting role** — Additional lipid structural and knockdown structural-consistency results support interpretation and review. See [section 01](../results/current_panels.md#section-01), [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** No CLI/source guard/validate-only. Parses nested03 result with structural helper.

**Writes / overwrite behavior:** Overwrites fixed structural root. The three significant-term CSVs are always written, header only when no class qualifies. Use isolated checkout/copy.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Main lipid DE archive<br>Nested Testes vs Ovaries result table; active workflow has no RNA/MOFA input. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Structural features and regressions | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipids_with_structure.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_class_coefficients.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_class_summaries.csv` | default |
| Conditional significant terms | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_chain_length_effects.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_db_position_effects.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_interaction_effects.csv` | default; header only when no class qualifies |
| Structural figures | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_summary_heatmap.pdf`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_plots/*_structural_effects.pdf` | default |

**Command examples** (not executed by this documentation audit):

Runs lipid-only structural models/figures on current03 DE.

```sh
Rscript scripts/workflows/06_structural_analysis.R
```

**Important distinctions:**

- Both07modes use lipids_with_structure.csv for shared structural axes.
- Older gene-lipid/MOFA structural concept in header is not active.
- Focus classes SM/BMP/PG/TG and paths are hardcoded despite sourced configs.

**Code checked:** [scripts/workflows/06_structural_analysis.R](../scripts/workflows/06_structural_analysis.R), [scripts/core/structural_analysis.R](../scripts/core/structural_analysis.R).


## Workflow 07

**siRNA global/current-zonal validation — source_safe_three_mode_component**

Validate original gene-lipid predictions with unchanged KD data, with separate global-refit and current-zonal modes.

**Entry:** `scripts/workflows/07_validation_experiments.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 2G](../results/current_panels.md#fig2g), [Figure 2H](../results/current_panels.md#fig2h), [Figure 3I](../results/current_panels.md#fig3i), [Figure 3J](../results/current_panels.md#fig3j), [Figure 3K](../results/current_panels.md#fig3k), [Figure S7D](../results/current_panels.md#figs7d), [Figure S8C](../results/current_panels.md#figs8c), [Figure S8D](../results/current_panels.md#figs8d), [Figure S9B](../results/current_panels.md#figs9b), [Figure S9C](../results/current_panels.md#figs9c), [Figure S9D](../results/current_panels.md#figs9d), [Figure S9E](../results/current_panels.md#figs9e), [Figure S10A](../results/current_panels.md#figs10a), [Figure S10B](../results/current_panels.md#figs10b), [Figure S10C](../results/current_panels.md#figs10c), [Figure S10D](../results/current_panels.md#figs10d), [Figure S11D](../results/current_panels.md#figs11d), [Figure S11E](../results/current_panels.md#figs11e), [Figure S11F](../results/current_panels.md#figs11f), [Figure S12B](../results/current_panels.md#figs12b), [Figure S17D](../results/current_panels.md#figs17d), [Figure S17E](../results/current_panels.md#figs17e), [Figure S17H](../results/current_panels.md#figs17h), [Figure S20D](../results/current_panels.md#figs20d), [Figure S20G](../results/current_panels.md#figs20g), [Figure 5E](../results/current_panels.md#fig5e), [Figure 5F](../results/current_panels.md#fig5f), [Table S15](../results/current_panels.md#tables15), [Table S18](../results/current_panels.md#tables18), [Table S19](../results/current_panels.md#tables19), [Table S20](../results/current_panels.md#tables20), [Table S29](../results/current_panels.md#tables29), [Table S31](../results/current_panels.md#tables31).

**Supporting role** — Additional lipid structural and knockdown structural-consistency results support interpretation and review. See [section 01](../results/current_panels.md#section-01), [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** Default --validate-only checks the selected 05 checkpoint, adjacent networks, KD table/fit and packages. --global-only --validate-only checks raw/global/structural inputs and runtime syntax. --fig3fg-only --validate-only checks the saved table, reference matches and matched-only ULM in memory. --enzyme-kd-only --validate-only checks the roster against both ion-mode headers, the merge counts (758 lipids) and fits in memory. --lipid-treatment-only --validate-only does the same for CSB335 (700 lipids) and checks that every applied species except LPS(18:0) is found. Source-safe.

**Writes / overwrite behavior:** The shared guard protects approved and legacy output roots. An existing fcg07 checkpoint protects a complete zonal run. The independent modes require explicit empty or fresh output directories.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Selected current FCG reference<br>Paired current FCG reference and candidate networks. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/fcg05_checkpoint.rds`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv`<br>`registry:current_root → results/current` | 05<br>default zonal | Mixed: some files are local-only<br>Run Workflow 05 for FCG into the same output root or pass --parent= to the checkpoint from another run. Generated checkpoints are ignored in Git. |
| Unchanged canonical KD fit/table<br>Table is scored; fit RData is additionally checked by the public wrapper. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_ttop_list.RData` | frozen<br>default zonal | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Saved siRNA t-statistics for Figures S9C and S9E<br>Original moderated t-statistics for the matched-lipid plots and ULM. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` | frozen<br>--fig3fg-only | Shipped in Git<br>Public tracked/nonignored file with the required software environment. |
| Structural reference<br>Axis reference for structural consistency; required by both modes. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipids_with_structure.csv` | 06<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Original siRNA lipid measurements<br>Refit original KD effects. | `data/metabolomics/transfections_hepatocytes_20250423_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>--global-only | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Global full correlation network<br>Permissive original global reference. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>--global-only and --fig3fg-only | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Frozen validation engine<br>Extract sections8/9/11 for zonal,1-7/10-11 forglobal. | `scripts/core/engines/07_validation_experiments_legacy.R`<br>`registry:engine_validation07 → scripts/core/engines/07_validation_experiments_legacy.R` | frozen<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| CSB334 enzyme-knockdown lipidomics<br>Curated MS-DIAL TIC exports (24 wells, 9 QCs per ion mode) and the well roster: siRNA, replicate block, injection order. | `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`<br>`data/metabolomics/enzyme_kd_csb334_exp2_20261111_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>--enzyme-kd-only | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| FCG gonadal lipid fit<br>Testes vs Ovaries t statistics that Figure S8C scores each knockdown against. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>--enzyme-kd-only | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| CSB335 lipid-treatment lipidomics<br>Curated MS-DIAL TIC exports (28 wells, 10 QCs per ion mode) and the well roster: treatment, applied compound, replicate block, injection order. | `data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv`<br>`data/metabolomics/lipid_treatment_csb335_exp3_20261113_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>--lipid-treatment-only | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Current zonal validation | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/fcg07_checkpoint.rds`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_prespecified_ULM.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_prespecified_source.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_ULM_background_source.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Fig5F_Mtmr11_male_PP_prespecified.pdf`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/structural_consistency/*`<br>`results/runs/NAME/fcg07/reference_provenance.csv`<br>`results/runs/NAME/fcg07/panel_manifest.csv`<br>`registry:current_root → results/current` | default zonal: generated below selected fresh --output; current_root paths identify the saved approved release only |
| Independent global refit and validation | `results/runs/global_validation_reproduction/knockdown_t_table.csv`<br>`results/runs/global_validation_reproduction/knockdown_ttop_list.RData`<br>`results/runs/global_validation_reproduction/global_network_validation_scores.csv`<br>`results/runs/global_validation_reproduction/validation_summary.csv`<br>`results/runs/global_validation_reproduction/structural_consistency/*` | --global-only explicit fresh output |
| Matched-lipid Figures S9C and S9E | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/`<br>`results/runs/fig3fg_matched/cyp2d9_validation_scatter.pdf`<br>`results/runs/fig3fg_matched/cyp2c38_validation_scatter.pdf`<br>`results/runs/fig3fg_matched/Fig4F-G_matched.pdf`<br>`results/runs/fig3fg_matched/Fig3FG_matched_lipids.csv`<br>`results/runs/fig3fg_matched/Fig3FG_matched_ULM.csv` | --fig3fg-only and --global-only write fresh outputs. The published copy was rendered with --fig3fg-only. |
| Enzyme-knockdown lipid effects and the pages behind Figures S8C and S8D | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/`<br>`results/runs/workflow07_enzyme_kd/tables/TableS15_enzyme_knockdown_lipid_effects.csv`<br>`results/runs/workflow07_enzyme_kd/tables/prespecified_chain_tests.csv`<br>`results/runs/workflow07_enzyme_kd/tables/fcg_gonadal_effect_spearman.csv`<br>`results/runs/workflow07_enzyme_kd/tables/feature_ledger.csv`<br>`results/runs/workflow07_enzyme_kd/panels/FigureS8C.pdf`<br>`results/runs/workflow07_enzyme_kd/panels/enzyme_knockdown_class_survey.pdf` | --enzyme-kd-only explicit fresh output. The published copy is the run of 11 December 2026. |
| Lipid-treatment lipid effects (Table S31) and applied-species uptake | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/`<br>`results/runs/workflow07_lipid_treatment/tables/TableS31_lipid_treatment_lipid_effects.csv`<br>`results/runs/workflow07_lipid_treatment/tables/applied_species_uptake.csv`<br>`results/runs/workflow07_lipid_treatment/tables/lipids_changed_per_treatment.csv`<br>`results/runs/workflow07_lipid_treatment/tables/feature_ledger.csv` | --lipid-treatment-only explicit fresh output. The published copy is the run of 12 December 2026. |
| Cell death and stress scoring of every in vitro arm (Figure S17E) | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cell_health/tables/cell_health_gene_set_scores.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cell_health/tables/FigureS17E_points.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cell_health/tables/FigureS17E_saturated_cells.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cell_health/tables/cell_death_marker_genes.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/cell_health/tables/manuscript_numbers.txt`<br>`results/figure_panels/FigureS17/FigureS17E.pdf` | scripts/reports/invitro_cell_health.R, fixed output paths |

**Command examples** (not executed by this documentation audit):

Check the saved zonal prerequisites for the selected FCG checkpoint.

```sh
Rscript scripts/workflows/07_validation_experiments.R --validate-only
```

Run zonal validation after Workflow 05 in the same root and add Figure 5F to its panel manifest.

```sh
Rscript scripts/workflows/07_validation_experiments.R --output=results/runs/fcg_zonation_reproduction
```

Use the selected FCG checkpoint and its adjacent networks, with validation outputs in a separate directory.

```sh
Rscript scripts/workflows/07_validation_experiments.R --parent=results/runs/fcg_zonation_reproduction/fcg05/fcg05_checkpoint.rds --output=results/runs/fcg_zonal_validation
```

Read-only independent global setup check.

```sh
Rscript scripts/workflows/07_validation_experiments.R --global-only --validate-only
```

Refit global validation and structural results and render matched F–G into a fresh directory.

```sh
Rscript scripts/workflows/07_validation_experiments.R --global-only --output=results/runs/global_validation_reproduction
```

Render Figures S9C and S9E and export the matched points and scores using the saved knockdown and global network tables.

```sh
Rscript scripts/workflows/07_validation_experiments.R --fig3fg-only --output=results/runs/fig3fg_matched
```

Read-only check of the CSB334 enzyme-knockdown intake, merge and fits.

```sh
Rscript scripts/workflows/07_validation_experiments.R --enzyme-kd-only --validate-only
```

Fit the CSB334 enzyme knockdowns and write the pages behind Figures S8C and S8D, the Table S15 knockdown component and the stated chain tests.

```sh
Rscript scripts/workflows/07_validation_experiments.R --enzyme-kd-only --output=results/runs/workflow07_enzyme_kd
```

Read-only check of the CSB335 lipid-treatment intake, merge, fits and applied species.

```sh
Rscript scripts/workflows/07_validation_experiments.R --lipid-treatment-only --validate-only
```

Fit the six CSB335 lipid treatments against vehicle and write Table S31, the applied-species uptake table and the per-arm counts.

```sh
Rscript scripts/workflows/07_validation_experiments.R --lipid-treatment-only --output=results/runs/workflow07_lipid_treatment
```

Fit every primary-hepatocyte experiment against its own control and the three salmon-quantified control arms against freshly isolated hepatocytes, score the hallmark and Reactome death and stress sets, and write Figure S17E.

```sh
Rscript scripts/reports/invitro_cell_health.R
```

**Important distinctions:**

- Default zonal mode uses the selected expanded-marker FCG reference. Both independent modes use the global MOFA network.
- F–G use one row per exact matched lipid for the plot and the native ULM. Display capping at ±10 applies to the plotted points.
- Stated Mtmr11 malePP is separate from adaptive best context; ULM fullKDbackground differs from matchedscatter universe.
- Workflow11 in-vivoKO is independent;07b/07c are compatibility phase entries for11.
- --enzyme-kd-only fits log2 TIC with one coefficient per siRNA plus the four-replicate-set block of the paired CSB334 RNA fit; the unblocked fit is reported as a sensitivity. The Elovl1 arm is in the tables and not in these panels.
- --lipid-treatment-only reuses the CSB334 reader, merge and chain annotation with the CSB335 expected counts, fits each lipid arm against vehicle with the same four-replicate-set block, and looks up each applied species by canonical name. LPS(18:0) is carried only as the tentative negative-mode annotation LPS 18:0* and does not rise significantly, so uptake is not confirmed.

**Code checked:** [scripts/workflows/07_validation_experiments.R](../scripts/workflows/07_validation_experiments.R), [scripts/core/zonation_update_fcg.R](../scripts/core/zonation_update_fcg.R), [scripts/core/validation_global.R](../scripts/core/validation_global.R), [scripts/core/validation_fig3fg.R](../scripts/core/validation_fig3fg.R), [scripts/core/validation_enzyme_kd.R](../scripts/core/validation_enzyme_kd.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R), [scripts/core/validation_lipid_treatment.R](../scripts/core/validation_lipid_treatment.R), [scripts/reports/c22_ceramide_chain_specificity.R](../scripts/reports/c22_ceramide_chain_specificity.R), [scripts/reports/c22_sex_biased_gene_response.R](../scripts/reports/c22_sex_biased_gene_response.R), [scripts/reports/invitro_cell_health.R](../scripts/reports/invitro_cell_health.R), [scripts/core/engines/07_validation_experiments_legacy.R](../scripts/core/engines/07_validation_experiments_legacy.R).


## Workflow 08

**Whole-liver lipid variability — independent_public_science_fixed_output**

Compare log2-lipid CV/Brown-Forsythe variability between gonad groups and class means.

**Entry:** `scripts/workflows/08_variance_analysis.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01)

**Supporting role** — Auxiliary whole-liver lipid variability. Saved variance analyses support this Results section. See [section 01](../results/current_panels.md#section-01).

**Validation:** No CLI/source guard/validate-only; direct full body.

**Writes / overwrite behavior:** Fixed output files can be overwritten; use isolated checkout/copy.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Whole-liver lipid matrix and mouse overview<br>The 43 FCG mice: load_metadata(exclude_wt = TRUE) drops the five XYT-WT males, reserved for Figure S1E. No RNA input. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`<br>`data/Suppl_Table_1_OverviewData.xlsx` | 49<br>default | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Variance tables | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/variance_analysis_results.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/significant_differential_variance_lipids.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/variance_analysis_by_class.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/variance_analysis_summary.csv` | default |
| Variance figures | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/cv_difference_volcano.pdf`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/cv_difference_volcano_by_class.pdf` | default |

**Command examples** (not executed by this documentation audit):

Run independent lipid-variability models/plots with fixed output paths.

```sh
Rscript scripts/workflows/08_variance_analysis.R
```

**Important distinctions:**

- Supplied roster48mice includes21ovaries,22FCGtestes and5WTtestes;03 intersects to43 instead.
- No03result, RNAzonation, MOFA or17 requirement.
- Global pairedtests pairfeature-level CVmetrics, notmatchedmice; classvalues average supplied log2 species values.

**Code checked:** [scripts/workflows/08_variance_analysis.R](../scripts/workflows/08_variance_analysis.R), [scripts/core/data_loading.R](../scripts/core/data_loading.R).


## Workflow 09

**Historical human bulk-liver comparison — Archived analysis of the earlier bulk-liver cohort; external inputs for replay.**

Compare a whole-hepatocyte mouse gonad signature with human bulk-liver sex/age expression.

**Entry:** `miscellaneous/older_code/retired_20261203/workflows/09_human_analysis.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Supporting role** — Archived human bulk liver workflow for reproducing the earlier cohort comparison. Revised old Figure 2I–K use human single-nucleus profiles. See [section 02](../results/current_panels.md#section-02).

**Validation:** CLI help after base package imports. The explicit DE-only mode bypasses pypath. Full scoring checks for a nonempty mouse-to-human map. No validate-only mode.

**Writes / overwrite behavior:** Explicit --output requires an empty destination. The historical default HPC path can overwrite its named files.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Human read/TPM/SOFT files<br>Counts, normalized comparison layer and sample sex/age/title metadata | `<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/data/bulk/zhou/GSE179250_gene_reads.txt`<br>`<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/data/bulk/zhou/GSE179250_gene_tpm_normalized.txt`<br>`<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/data/bulk/zhou/GSE179250_family.soft.gz` | external<br>full run | External / runtime-supplied<br>External absolute HPC DATA_DIR; not shipped. |
| Mouse signature seed and provisioned copy<br>ID,t_Hepatocytes signature | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/hepa_gonad_signature.csv`<br>`<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/data/hepa_gonad_signature.csv` | frozen<br>full run | Shipped in Git; also runtime/external paths<br>Repository seed ships, but script reads a manually provisioned external copy. Its biological definition is the02gonadcontrast, but02doesnotwrite/copythisnamedseed. |
| Full mouse DE table<br>ID,t_Hepatocytes,adj.P.Val,logFC table | `<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/data/male_vs_female_DA_res.csv` | external<br>ranked concordance stage | External / runtime-supplied<br>Separate required external copy; not produced by09. |
| Orthology resources<br>Live package-resource/cache orthology lookup | `resource:Live package-resource/cache orthology lookup` | external<br>full run | External package/resource<br>Compatible pypath resource/cache or network access; frozen support/ortholog_resource.RData is not read. |

| Output | Location | Mode |
| --- | --- | --- |
| Analysis output | `<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/results/bulk_manuscript/adata_processed.h5ad`<br>`<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/results/bulk_manuscript/*.csv`<br>`<collaborator home>/sds-hd/sd22b002/projects/sexdifferences_humanliver/results/bulk_manuscript/*.pdf` | external configured output |
| Retained study artifacts | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human/` | saved outputs; not the script default destination |

**Command examples** (not executed by this documentation audit):

Runs full analysis after external paths/data/packages are provisioned; not a preflight.

```sh
python3 miscellaneous/older_code/retired_20261203/workflows/09_human_analysis.py
```

Recompute all three human DE contrasts without mouse orthology or signature scoring.

```sh
python3 miscellaneous/older_code/retired_20261203/workflows/09_human_analysis.py --data-dir HUMAN_INPUTS --output results/runs/human_replay --de-only
```

**Important distinctions:**

- Independent of17 expanded-marker and diet inputs.
- Use --data-dir and --output to override the historical external HPC paths.
- Male−female DE uses female reference. Female age contrast is ≥50 versus12–49.

**Code checked:** [miscellaneous/older_code/retired_20261203/workflows/09_human_analysis.py](../miscellaneous/older_code/retired_20261203/workflows/09_human_analysis.py), [docs/workflow_plans/09_human_analysis.md](../docs/workflow_plans/09_human_analysis.md).


## Workflow 10

**Xenium spatial transcriptomics of wild-type female and male liver — Executable; verified rerun 9 December 2026**

Rebuild the Xenium differential-expression workbooks behind Table S25 and Figures 2D and 4A, and write Table S13, from the public BioImage Archive deposit S-BIAD3448; check every sheet against the retained collaborator workbooks. Place the Xenium Explorer exports of Figures 2E, 4D, S13C, S13D and S17D.

**Entry:** `scripts/workflows/10_xenium_analysis.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Manuscript references** — [Figure 2C](../results/current_panels.md#fig2c), [Figure 2D](../results/current_panels.md#fig2d), [Figure 2E](../results/current_panels.md#fig2e), [Figure S13C](../results/current_panels.md#figs13c), [Figure S13D](../results/current_panels.md#figs13d), [Figure S13E](../results/current_panels.md#figs13e), [Figure S13F](../results/current_panels.md#figs13f), [Figure S13G](../results/current_panels.md#figs13g), [Figure 4A](../results/current_panels.md#fig4a), [Figure 4B](../results/current_panels.md#fig4b), [Figure 4C](../results/current_panels.md#fig4c), [Table S13](../results/current_panels.md#tables13), [Table S25](../results/current_panels.md#tables25).

**Supporting role** — Xenium tables rebuilt from the public BioImage Archive deposit S-BIAD3448 and checked against the retained assay exports. The tissue images (Figures 2E, 4C, S13C, S13D, S13E, S17D) are Xenium Explorer exports placed by script. See [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 05](../results/current_panels.md#section-05).

**Validation:** --validate-only checks the six bundle files and their sizes, the repository inputs and the Python packages, and writes nothing. A full run hashes the bundle against the snapshot, stops unless Xist separates the five female from the five male cores and the merged pairs match the annotation, and stops if any rebuilt sheet differs from the retained workbook.

**Writes / overwrite behavior:** Refuses a non-empty output directory; writes only inside --output. Each of the two image-panel scripts overwrites its three canonical panels and their log unless --output is given.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Xenium output files (BioImage Archive S-BIAD3448)<br>Counts, cell centroids and nucleus outlines of one run on a ten-core microarray, five female and five male wild-type livers. | `<bundle>/cell_feature_matrix.h5`<br>`<bundle>/cells.csv.gz`<br>`<bundle>/nucleus_boundaries.csv.gz`<br>`<bundle>/experiment.xenium`<br>`<bundle>/gene_panel.json`<br>`<bundle>/metrics_summary.csv` | external<br>all (--bundle) | External / runtime-supplied<br>Public; --fetch downloads the six files (50 MB) and checks them against docs/provenance/xenium_s_biad3448_snapshot.json. |
| Deposit snapshot<br>File list, sizes and SHA-256 of the six files read; run and design metadata. | `docs/provenance/xenium_s_biad3448_snapshot.json` | curated<br>all | Shipped in Git<br> |
| Panel design and frozen cell-type annotation<br>Reason each panel gene was chosen (gdg, xci, cell-type marker); cell type of each of the 237,377 cells after merging, from the collaborator's manual mapping of Leiden clusters. | `support/FCGL_Xenium_Panel.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/cell_type_annotations.csv` | curated<br>all | Shipped in Git<br> |
| Retained collaborator workbooks<br>Reference that every rebuilt sheet is compared with; the run stops if any sheet differs. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_sex_per_celltype_results.xlsx`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_hepatocytes_results.xlsx`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_Doublets_results.xlsx` | curated<br>check | Shipped in Git<br> |
| Xenium Explorer exports of Figures 2E, 4E, S13E and S13F and their placement<br>Twelve original exports of the S-BIAD3448 run, and per tile its gene, sex, core, slide position, crop and rotation. | `data/Xenium/image_panels/source_images`<br>`data/Xenium/image_panels/panel_data/main_figure_tiles.csv` | curated<br>main-figure image panels | Shipped in Git<br> |
| Xenium Explorer exports and their placement<br>Eight exports of the S-BIAD3448 run, their registered slide fields, and the cell outlines and zonal calls of the two Figure S13D fields. | `data/Xenium/image_panels/source_images`<br>`data/Xenium/image_panels/panel_data/coarse_registration.json`<br>`data/Xenium/image_panels/panel_data/export_registration.csv`<br>`data/Xenium/image_panels/panel_data/s13d_cells.csv.gz` | curated<br>image panels | Shipped in Git<br> |

| Output | Location | Mode |
| --- | --- | --- |
| Workbooks in the collaborator's format | `<output>/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_sex_per_celltype_results.xlsx`<br>`<output>/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx`<br>`<output>/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_hepatocytes_results.xlsx`<br>`<output>/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_Doublets_results.xlsx` | all; read by render_saved_manuscript_panels.R --input-root=<output> for Figures 2D and 4A |
| Table S13 | `<output>/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/TableS13_xenium_sex_by_cell_type.xlsx` | all |
| Published 9 December 2026 Table S13 and statistics; 25 December 2026 core-level control | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/checks/sex_by_core_level_control.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/TableS13_xenium_sex_by_cell_type.xlsx`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/xenium_manuscript_statistics.csv` | promoted copy |
| Contrasts, cells and manuscript statistics | `<output>/xenium_differential_expression.csv.gz`<br>`<output>/xenium_cells.csv.gz`<br>`<output>/xenium_manuscript_statistics.csv` | all |
| Checks and run record | `<output>/checks/retained_workbooks_vs_rerun.csv`<br>`<output>/checks/sex_by_core_xist.csv`<br>`<output>/checks/sex_by_core_level_control.csv`<br>`<output>/run_info.json` | all |
| Figures S13C, S13D and S17D | `results/figure_panels/FigureS13/FigureS13C.pdf`<br>`results/figure_panels/FigureS13/FigureS13D.pdf`<br>`results/figure_panels/FigureS17/FigureS17D.pdf`<br>`data/Xenium/image_panels/panel_data/panel_log.csv` | image panels; --output=DIR writes them elsewhere |
| Figures 2E and 4E | `results/figure_panels/Figure2/Figure2E.pdf`<br>`results/figure_panels/Figure4/Figure4E.pdf`<br>`data/Xenium/image_panels/panel_data/main_figure_log.csv`<br>`data/Xenium/image_panels/panel_data/main_figure_check.csv` | main-figure image panels; --output=DIR writes the panels and log elsewhere, --check rewrites the check table |

**Command examples** (not executed by this documentation audit):

Downloads and checks the six files of S-BIAD3448 that the analysis reads.

```sh
python -s scripts/workflows/10_xenium_analysis.py --fetch=XENIUM_DIR
```

Checks inputs and the environment; writes nothing.

```sh
python -s scripts/workflows/10_xenium_analysis.py --bundle=XENIUM_DIR --validate-only
```

Full run in the scripts/core/xenium/environment.yml environment; about a minute on one core.

```sh
python -s scripts/workflows/10_xenium_analysis.py --bundle=XENIUM_DIR --output=results/runs/workflow10_xenium_DATE
```

Draws Figures 2D and 4A from the rebuilt workbooks.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --input-root=results/runs/workflow10_xenium_DATE --panels=2D,xenium_sex_against_zonation --output=results/runs/workflow10_panels_DATE
```

Draws Figures S13C, S13D and S17D from the Xenium Explorer exports; seconds, same environment, Arial installed.

```sh
python -s scripts/core/xenium/xenium_image_panels.py
```

Draws Figures 2E and 4E from the Xenium Explorer exports; seconds, same environment, Arial installed.

```sh
python -s scripts/core/xenium/xenium_main_figure_panels.py
```

Tests the placement and the vessel outlines of Figures 2E, S13E and S13F on the transcripts of S-BIAD3448; needs pyarrow.

```sh
python -s scripts/core/xenium/xenium_main_figure_panels.py --check=transcripts.parquet
```

**Important distinctions:**

- The collaborator's sex labels for the two columns of cores were swapped; the workbooks keep the collaborator's sheet names and signs, documented in the plan.
- The cell-type annotation is frozen; the Leiden clustering behind it does not reproduce across library versions.
- Figures 2E and 4E are the original Xenium Explorer exports placed by script; the vessel outlines are the artwork's, checked against the transcripts (main_figure_check.csv).
- Checked against the transcripts on 24 December 2026: the S13C outlines, the Aox3 colour-scale numbers and the Aox3 inversion in all ten cores (data/Xenium/image_panels/README.md).
- Supersedes the collaborator's four notebook-style scripts, archived in miscellaneous/older_code/xenium_collaborator_superseded_20261209/.

**Code checked:** [scripts/workflows/10_xenium_analysis.py](../scripts/workflows/10_xenium_analysis.py), [scripts/core/xenium/environment.yml](../scripts/core/xenium/environment.yml), [scripts/core/xenium/xenium_image_panels.py](../scripts/core/xenium/xenium_image_panels.py), [scripts/core/xenium/xenium_image_panels_prepare.py](../scripts/core/xenium/xenium_image_panels_prepare.py), [scripts/core/xenium/xenium_image_panels_register.py](../scripts/core/xenium/xenium_image_panels_register.py), [scripts/core/xenium/xenium_main_figure_panels.py](../scripts/core/xenium/xenium_main_figure_panels.py), [data/Xenium/image_panels/README.md](../data/Xenium/image_panels/README.md), [docs/provenance/xenium_s_biad3448_snapshot.json](../docs/provenance/xenium_s_biad3448_snapshot.json).


## Workflow 11

**Cyp2c38 in-vivo validation (WP1) — active independent extension**

Independent KO differential models, fixed-reference concordance, native ULM/null bootstrap and calibration, the per-mouse P4562 protein-lipid dose-response, and the CYP2C38 protein levels and arachidonate-pathway compensation behind the saturation reading

**Entry:** `scripts/workflows/11_cyp2c38_in_vivo_validation.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b)

**Manuscript references** — [Figure 3D](../results/current_panels.md#fig3d), [Figure 3E](../results/current_panels.md#fig3e), [Figure 3F](../results/current_panels.md#fig3f), [Figure 3G](../results/current_panels.md#fig3g), [Figure S11A](../results/current_panels.md#figs11a).

**Supporting role** — Per-mouse P4562 protein-lipid pairing for Figures 3E to 3G. Each CSB327 mouse's own CYP2C38 protein is regressed against its KO lipidome, and the slopes are scored on the FCG Cyp2c38 network with an animal-level permutation null. Also measures the CYP2C38 level of each group and screens an arachidonate-pathway protein panel, which together test the saturation premise stated in the text on Figures 3E and 3G: female heterozygotes stay above the wild-type male level and nothing compensates. Supporting analysis; no panel. See [section 03](../results/current_panels.md#section-03).

**Validation:** --validate-only reconstructs intake/reference, fits observed weighted KO model, and checks the CSB327 key, P4562 normalisation, lipid join, observed dose-response fit and the CYP2C38 cross-sex level summary; no saved WP1 cache, resampling, figures or output writes required.

**Writes / overwrite behavior:** Full phases reject nonempty destinations; default is completed lookup root, use fresh --output.

**Invokes other entries/phases:** `07b`, `07c`. These are control-flow calls, not additional cohorts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Cyp2c38 in-vivo KO lipid input<br>required | `data/metabolomics/cyp2c38ko_liver_20260609_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original whole-hepatocyte RNA and metadata<br>required | `data/RNA/scaled_RNA_[123].csv`<br>`data/RNA/meta_data_df.csv` | 01<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original FCG group/PCA roster<br>required | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | 02<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original full-network Cyp2c38 selection<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Overview workbook recorded in production hashes<br>production provenance dependency | `data/Suppl_Table_1_OverviewData.xlsx` | curated<br>full | Shipped in Git<br>Shipped current artifact or source input |
| P4562 Cyp2c38 hetKO proteomics and CSB327 sample key<br>required for phase 4 protein-lipid pairing and its validation | `data/proteomics/cyp2c38ko_liver_proteomics.csv`<br>`data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |

| Output | Location | Mode |
| --- | --- | --- |
| Complete WP1 package | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/ulm_followup/` | full |
| P4562 protein-lipid pairing, CYP2C38 dose-response, group protein levels and arachidonate panel | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/protein_lipid_pairing/` | full or --pairing-only |

**Command examples** (not executed by this documentation audit):

Observed-data/reference validation without output

```sh
Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --validate-only
```

All phases in fresh root

```sh
Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --output=results/runs/wp1
```

Phase 4 protein-lipid pairing only, into results/runs/wp1/protein_lipid_pairing/

```sh
Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --pairing-only --output=results/runs/wp1
```

**Important distinctions:**

- No dependency on zonation05/17 or source Seurat objects.
- Default base B999/seed20261006; followup B4999/seed20261007. Shared B/P options affect both unless base override; --seed controls followup, --base-seed base.
- No report-only mode; PDF builder separate.
- Phase 4 pairing: 1999 within-sex and 1999 within-sex-and-genotype CYP2C38 permutations, seed 20261209; --pairing-permutations (else --permutations) and --pairing-seed override.
- The proteomics and the lipidomics name each sample by its mouse; cyp2c38ko_liver_samples.csv holds sex and genotype.
- Phase 4 also reports CYP2C38 by group with four cross-sex comparisons (Welch and Wilcoxon) and an arachidonate-pathway panel of 37 proteins; these test the saturation premise of the text on Figures 3E to 3G and are exploratory.
- limma prints 'Partial NA coefficients for 27 probes' in the arachidonate panel: proteins detected in only one sex, such as the male-specific Cyp4a12 proteins, are left as NA instead of imputed.

**Code checked:** [scripts/core/wp1_workflow.R](../scripts/core/wp1_workflow.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R), [scripts/core/cyp2c38_reference.R](../scripts/core/cyp2c38_reference.R), [scripts/core/cyp2c38_sex_networks.R](../scripts/core/cyp2c38_sex_networks.R), [scripts/core/cyp2c38_protein_pairing.R](../scripts/core/cyp2c38_protein_pairing.R).


## Workflow 12

**Frozen pooled and zonation network comparison (WP2) — Archived historical-definition comparison; saved results retained.**

Original Figure3/5 conservation versus CF453 SD and descriptive WD-SD changes

**Entry:** `miscellaneous/older_code/retired_20261231/workflows/12_wdsd_network_comparison.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Archived two-marker diet comparisons with their original inputs. Revised Figure 6 uses the standalone CF453 models. See [section 05](../results/current_panels.md#section-05).

**Validation:** --validate-only runs both actual intake/reference phases without saved WP2 result caches, resampling or writes; historical FCG reference payloads are still required.

**Writes / overwrite behavior:** Complete full run rejects any nonempty root; explicit report-only rewrites saved combined Markdown.

**Invokes other entries/phases:** `05c`, `05b`. These are control-flow calls, not additional cohorts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CF453 whole-hepatocyte pseudobulk transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`registry:wdsd_hepatocytes_transport → data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| CF453 lipid measurements<br>required | `data/metabolomics/cf453_liver_diet_20260617_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original CF453 zone transport<br>required | `data/RNA/pseudobulk_csv/historical_wdsd_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/historical_wdsd_zonation/*.csv`<br>`registry:historical_wdsd_zonation_transport → data/RNA/pseudobulk_csv/historical_wdsd_zonation/manifest.json` | frozen<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen whole-hepatocyte Figure3 networks and precursor<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_compressed_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/gene_lipid_correlations_factor1.csv` | 04<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original raw lipid annotations<br>required | `data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original whole-hepatocyte RNA and metadata<br>required | `data/RNA/scaled_RNA_[123].csv`<br>`data/RNA/meta_data_df.csv` | 01<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original FCG group/PCA roster<br>required | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | 02<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original FCG zone matrices<br>required | `miscellaneous/older_inputs/two_marker_zonation/RNA/scaled_RNA_zonation.csv`<br>`miscellaneous/older_inputs/two_marker_zonation/RNA/meta_data_df_zonation.csv`<br>`registry:historical_fcg_zonation_csv → miscellaneous/older_inputs/two_marker_zonation/RNA/scaled_RNA_zonation.csv`<br>`registry:historical_fcg_zonation_metadata → miscellaneous/older_inputs/two_marker_zonation/RNA/meta_data_df_zonation.csv` | frozen<br>all | Local-only; restore or regenerate<br>Retained local archive; payloads excluded from ordinary Git; restore through migration/recovery ledger |
| Four frozen Figure5 context references<br>required | `miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_portal_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_portal_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_portal_full_ATT.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_central_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_central_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_central_full_ATT.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_Ovaries_portal_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_Ovaries_portal_full_ATT.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_ova_central_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_ova_central_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_ova_central_full_ATT.csv`<br>`registry:historical_fcg05 → miscellaneous/older_results/zonation_two_marker` | frozen<br>all | Local-only; restore or regenerate<br>Retained local archive; numerical payloads mostly ignored; restore original selected SIF/full-SIF/full-ATT, not current expanded-marker networks |

| Output | Location | Mode |
| --- | --- | --- |
| Pooled-first package | `miscellaneous/comparisons/wdsd_network_comparison/`<br>`miscellaneous/comparisons/wdsd_network_comparison/followup/`<br>`registry:historical_wf12 → miscellaneous/comparisons/wdsd_network_comparison` | full |
| Report refresh | `miscellaneous/comparisons/wdsd_network_comparison/README.md`<br>`registry:historical_wf12 → miscellaneous/comparisons/wdsd_network_comparison` | --report-only |

**Command examples** (not executed by this documentation audit):

Validate frozen pooled and zonation prerequisites

```sh
Rscript miscellaneous/older_code/retired_20261231/workflows/12_wdsd_network_comparison.R --validate-only
```

Pooled then zonal phases into fresh root

```sh
Rscript miscellaneous/older_code/retired_20261231/workflows/12_wdsd_network_comparison.R --output=results/runs/wp2
```

Saved report refresh at historical default root

```sh
Rscript miscellaneous/older_code/retired_20261231/workflows/12_wdsd_network_comparison.R --report-only
```

**Important distinctions:**

- No MOFA refit. Pooled phase still loads CF453 historical zones through shared intake even though pooled coefficients use whole hepatocytes.
- Report-only needs root network_analysis.rds and followup/pooled_analysis.rds plus companion CSVs/linked artifacts; these caches are ignored.
- Public transports do not provide original FCG two-marker selection/matrices; restore archive for complete12.

**Code checked:** [scripts/core/wp2_workflow.R](../scripts/core/wp2_workflow.R), [scripts/core/wdsd_reference.R](../scripts/core/wdsd_reference.R), [scripts/core/wdsd_pooled_reference.R](../scripts/core/wdsd_pooled_reference.R), [scripts/core/wdsd_lipid_overlap_audit.R](../scripts/core/wdsd_lipid_overlap_audit.R), [scripts/core/wp2_report.R](../scripts/core/wp2_report.R).


## Workflow 14

**CF453 standalone models and legacy complete presentation — current upstream model stage; full presentation alternative**

Fit current diet models directly from the expanded-marker zone profiles and liver lipid measurements. The full mode also produces the legacy presentation.

**Entry:** `scripts/workflows/14_cf453_standalone_figure6.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S18A](../results/current_panels.md#figs18a), [Figure S18B](../results/current_panels.md#figs18b), [Figure S18C](../results/current_panels.md#figs18c), [Figure S19A](../results/current_panels.md#figs19a), [Figure S19B](../results/current_panels.md#figs19b), [Figure S19D](../results/current_panels.md#figs19d), [Figure S19E](../results/current_panels.md#figs19e), [Figure S19F](../results/current_panels.md#figs19f), [Figure S19G](../results/current_panels.md#figs19g), [Figure S19H](../results/current_panels.md#figs19h), [Figure S19I](../results/current_panels.md#figs19i), [Figure S19J](../results/current_panels.md#figs19j), [Figure S19L](../results/current_panels.md#figs19l), [Figure S19M](../results/current_panels.md#figs19m), [Figure S19O](../results/current_panels.md#figs19o), [Figure S19P](../results/current_panels.md#figs19p), [Figure S20A](../results/current_panels.md#figs20a), [Figure S20B](../results/current_panels.md#figs20b), [Figure S20C](../results/current_panels.md#figs20c), [Figure S20D](../results/current_panels.md#figs20d), [Figure S20E](../results/current_panels.md#figs20e), [Figure S20F](../results/current_panels.md#figs20f), [Figure S20G](../results/current_panels.md#figs20g), [Figure 6A](../results/current_panels.md#fig6a), [Figure 6B](../results/current_panels.md#fig6b), [Figure 6C](../results/current_panels.md#fig6c), [Figure 6D](../results/current_panels.md#fig6d), [Figure 6E](../results/current_panels.md#fig6e), [Figure 6F](../results/current_panels.md#fig6f), [Figure 6G](../results/current_panels.md#fig6g), [Figure 6H](../results/current_panels.md#fig6h), [Figure 6I](../results/current_panels.md#fig6i), [Table S33](../results/current_panels.md#tables33).

**Supporting role** — Model caches and direct factorial tests for the diet section. Their full presentation modes preserve earlier analyses and layouts. See [section 06](../results/current_panels.md#section-06).

**Validation:** No --validate-only. Source guard defines functions; use intake tests or17 validation for no-fit checks.

**Writes / overwrite behavior:** Full/models-only call approved-root/descendant guard before mkdir/fitting, independent of ignored caches. Outside that root existing model/analysis cache guards remain. Explicit finish/plot-only skip new-fit guard and can mutate saved results; use copied/fresh run destinations.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CF453 whole-hepatocyte pseudobulk transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`registry:wdsd_hepatocytes_transport → data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| CF453 lipid measurements<br>required | `data/metabolomics/cf453_liver_diet_20260617_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Current CF453 zone transport<br>required | `data/RNA/pseudobulk_csv/current_wdsd_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_wdsd_zonation/*.csv`<br>`registry:current_wdsd_zonation_transport → data/RNA/pseudobulk_csv/current_wdsd_zonation/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Saved model/full analysis<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/models.rds`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/analysis.rds`<br>`registry:current_root → results/current` | 14<br>--finish/--plot-only | Mixed: some files are local-only<br>Ignored caches; finish needs models and no analysis, plot-only needs analysis; approved current model-only stage has no analysis.rds |

| Output | Location | Mode |
| --- | --- | --- |
| Model stage | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/models.rds`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/tables/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/provenance_sha256.csv`<br>`registry:current_root → results/current` | all fresh modes; --models-only stops here |
| Legacy full association/panel set | `<output>/analysis.rds`<br>`<output>/panels/`<br>`<output>/source_data/`<br>`<output>/panel_manifest.csv` | default/full, --finish or saved --plot-only exports |

**Command examples** (not executed by this documentation audit):

Fit complete parent cache only

```sh
Rscript scripts/workflows/14_cf453_standalone_figure6.R --models-only --output=results/runs/cf14
```

Run legacy network/panel remainder from saved models

```sh
Rscript scripts/workflows/14_cf453_standalone_figure6.R --finish --output=FRESH_MODEL_STAGE
```

**Important distinctions:**

- Whole-hepatocyte28-profile transport is a hard shared-intake dependency, even models-only.
- Primary RNA uses supplied normalized zone layer; no FCG or MOFA reference.
- Options --input-zonation for fresh fit only, --bootstraps=999, --seed=20261030.
- Source-loading does not run pipeline; saved caches excluded from public Git.

**Code checked:** [scripts/core/cf453_standalone.R](../scripts/core/cf453_standalone.R), [scripts/core/wdsd_intake.R](../scripts/core/wdsd_intake.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R), [scripts/core/pseudobulk_csv.R](../scripts/core/pseudobulk_csv.R).


## Workflow 15

**CF453 direct diet interactions — current upstream direct-evidence stage; four-panel alternative**

Extend14 cache with direct diet interactions; optional four-panel presentation

**Entry:** `scripts/workflows/15_cf453_diet_impact_figure6.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S19C](../results/current_panels.md#figs19c), [Figure S19D](../results/current_panels.md#figs19d), [Figure S19E](../results/current_panels.md#figs19e), [Figure S19H](../results/current_panels.md#figs19h), [Figure S19I](../results/current_panels.md#figs19i), [Figure S19J](../results/current_panels.md#figs19j), [Figure S19L](../results/current_panels.md#figs19l), [Figure S19M](../results/current_panels.md#figs19m), [Figure S19O](../results/current_panels.md#figs19o), [Figure S19P](../results/current_panels.md#figs19p), [Figure S20B](../results/current_panels.md#figs20b), [Figure S20C](../results/current_panels.md#figs20c), [Figure S20D](../results/current_panels.md#figs20d), [Figure S20E](../results/current_panels.md#figs20e), [Figure S20F](../results/current_panels.md#figs20f), [Figure S20G](../results/current_panels.md#figs20g), [Figure 6A](../results/current_panels.md#fig6a), [Figure 6D](../results/current_panels.md#fig6d), [Figure 6E](../results/current_panels.md#fig6e), [Figure 6F](../results/current_panels.md#fig6f), [Figure 6G](../results/current_panels.md#fig6g), [Figure 6H](../results/current_panels.md#fig6h), [Figure 6I](../results/current_panels.md#fig6i), [Table S33](../results/current_panels.md#tables33).

**Supporting role** — Model caches and direct factorial tests for the diet section. Their full presentation modes preserve earlier analyses and layouts. See [section 06](../results/current_panels.md#section-06).

**Validation:** No --validate-only; full or models-only refits direct contrasts.

**Writes / overwrite behavior:** New fit requires empty output except QA/. Plot-only reads cache from output and rewrites exports.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Selected Workflow14 model cache and adjacent provenance<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/models.rds`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/provenance_sha256.csv`<br>`registry:current_root → results/current` | 14<br>fresh fit | Mixed: some files are local-only<br>Generated model RDS ignored in Git; regenerate14 models-only into fresh directory or restore exact cache; explicit --parent does not infer any other parent |
| Saved direct analysis<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/diet_analysis.rds`<br>`registry:current_root → results/current` | 15<br>--plot-only | Mixed: some files are local-only<br>Ignored generated cache; must restore/regenerate |

| Output | Location | Mode |
| --- | --- | --- |
| Direct model evidence | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/diet_analysis.rds`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/provenance_sha256.csv`<br>`registry:current_root → results/current` | full or --models-only |
| Four-panel alternative | `<output>/panels/`<br>`<output>/source_data/`<br>`<output>/panel_manifest.csv` | full or saved --plot-only |
| Figures S20B, S20D to S20G, S19D and S19E with their tables | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_sex_bias_by_diet/`<br>`registry:current_root → results/current` | scripts/reports/cf453_sex_bias_by_diet.R, after this workflow |
| Table S33: the three primary interaction contrasts, per gene | `results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_cf453_diet_gene_interactions.csv`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_contrast_definitions.csv`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_contrast_weights.csv`<br>`registry:current_root → results/current` | scripts/reports/cf453_diet_gene_interaction_table.py --output=FRESH_DIR, after this workflow; re-exports tables/overview.csv verbatim and refits nothing |

**Command examples** (not executed by this documentation audit):

Fit direct evidence from explicit14 parent

```sh
Rscript scripts/workflows/15_cf453_diet_impact_figure6.R --models-only --parent=results/runs/cf14/models.rds --output=results/runs/cf15
```

**Important distinctions:**

- --parent-provenance overrides adjacent14 provenance; raw-input identities are checked, not all historical code/plan rows.
- No automatic14 execution and no need for14 legacy all-edge analysis.
- Public clone must regenerate ignored14/15 caches.
- --plot-only ignores parent choice for loading: reads output/diet_analysis.rds.

**Code checked:** [scripts/core/cf453_diet_impact.R](../scripts/core/cf453_diet_impact.R), [scripts/config/analysis_release.R](../scripts/config/analysis_release.R), [scripts/reports/cf453_diet_gene_interaction_table.py](../scripts/reports/cf453_diet_gene_interaction_table.py), [scripts/reports/cf453_lipid_response_pathology.R](../scripts/reports/cf453_lipid_response_pathology.R), [scripts/reports/cf453_sex_bias_by_diet.R](../scripts/reports/cf453_sex_bias_by_diet.R), [scripts/reports/cf453_study_design_panel.R](../scripts/reports/cf453_study_design_panel.R), [scripts/core/n_acyl_chain.R](../scripts/core/n_acyl_chain.R).


## Workflow 16

**CF453 selected programmes and exploratory diet association shifts — current Figure6 presentation**

Select zonation anchors and compute fixed-programme class/network displays

**Entry:** `scripts/workflows/16_cf453_diet_rewiring_figure6.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S19F](../results/current_panels.md#figs19f), [Figure S19G](../results/current_panels.md#figs19g), [Figure S20C](../results/current_panels.md#figs20c).

**Validation:** No --validate-only. --models-only computes complete999-bootstrap/LOO statistics, not just models or validation.

**Writes / overwrite behavior:** New analysis requires empty output except QA/. Plot-only reads output cache and overwrites panels/reports.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Selected Workflow14 model cache and adjacent provenance<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/models.rds`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/provenance_sha256.csv`<br>`registry:current_root → results/current` | 14<br>fresh fit | Mixed: some files are local-only<br>Generated model RDS ignored in Git; regenerate14 models-only into fresh directory or restore exact cache; explicit --parent does not infer any other parent |
| Selected Workflow15 direct-diet evidence cache<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/diet_analysis.rds`<br>`registry:current_root → results/current` | 15<br>fresh analysis | Mixed: some files are local-only<br>Generated RDS ignored in Git; regenerate15 models-only using the same14 parent or restore |
| Saved selected-programme analysis<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/rewiring_analysis.rds`<br>`registry:current_root → results/current` | 16<br>--plot-only | Mixed: some files are local-only<br>Ignored cache; restore/regenerate16 |

| Output | Location | Mode |
| --- | --- | --- |
| Selected-programme statistics | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/rewiring_analysis.rds`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/tables/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/provenance_sha256.csv`<br>`registry:current_root → results/current` | full or --models-only |
| Three main panel groups | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/panels/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/panel_manifest.csv`<br>`registry:current_root → results/current` | full or --plot-only |
| Old Figures 6L, old 6M, S19F and S19G with their tables | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_stability/`<br>`registry:current_root → results/current` | scripts/reports/cf453_gene_lipid_stability.R, after this workflow |

**Command examples** (not executed by this documentation audit):

Fresh complete selected-programme analysis and three panels

```sh
Rscript scripts/workflows/16_cf453_diet_rewiring_figure6.R --parent=results/runs/cf14/models.rds --direct=results/runs/cf15/diet_analysis.rds --output=results/runs/cf16
```

**Important distinctions:**

- Both explicit parent paths required when reproducing fresh chain; changing --parent does not infer sibling --direct.
- Metadata and modeled RNA must agree across parents.
- No CLI bootstrap/seed override; implementation B999/seed20261102.
- Association thresholds/bootstrap ranges are descriptive and exploratory.
- Normal parent verification checks data identities; strict historical source-snapshot exportQA separately checks mutable code/plan hashes.

**Code checked:** [scripts/core/cf453_diet_rewiring.R](../scripts/core/cf453_diet_rewiring.R), [scripts/core/cf453_diet_rewiring_plots.R](../scripts/core/cf453_diet_rewiring_plots.R), [scripts/config/analysis_release.R](../scripts/config/analysis_release.R), [scripts/reports/cf453_gene_lipid_stability.R](../scripts/reports/cf453_gene_lipid_stability.R).


## Workflow 17

**Optional zonation and standalone diet batch run — optional batch run and retrospective audit**

Run the current 05, 07 and 14–16 branches together, export diet panel layouts and run release QA. The separate retrospective audit targets the November draft.

**Entry:** `scripts/workflows/17_expanded_marker_zonation_update.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S14B](../results/current_panels.md#figs14b), [Table S23](../results/current_panels.md#tables23), [Table S24](../results/current_panels.md#tables24), [Table S27](../results/current_panels.md#tables27), [Table S28](../results/current_panels.md#tables28), [Table S29](../results/current_panels.md#tables29).

**Supporting role** — Optional batch coordinator and source-table export. The retrospective audit is tied to the November manuscript and old/new comparison. See [section 04](../results/current_panels.md#section-04), [section 05](../results/current_panels.md#section-05), [section 06](../results/current_panels.md#section-06).

**Validation:** Entry --validate-only verifies3zone transports, balanced zones, engine paths and KD CSV/RData; no models or writes. It does NOT check all03/06/resources/whole-hepatocyte14 prerequisites. With --with-manuscript-audit it also checks Python and selected historical cache files, not all private/report dependencies.

**Writes / overwrite behavior:** Science and audit modes require an output outside the published and legacy trees. The full batch requires a fresh output. Report-only rewrites reports in a complete saved run. Validation saves no outputs.

**Invokes other entries/phases:** `05`, `07`, `14`, `15`, `16`, `6A_layouts`, `6BE_manuscript`. These are control-flow calls, not additional cohorts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Three current expanded-marker zone transports<br>required | `data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_gdx_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_wdsd_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_*_zonation/*.csv`<br>`registry:pseudobulk_csv_root → data/RNA/pseudobulk_csv`<br>`registry:current_fcg_zonation_transport → data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`<br>`registry:current_gdx_zonation_transport → data/RNA/pseudobulk_csv/current_gdx_zonation/manifest.json`<br>`registry:current_wdsd_zonation_transport → data/RNA/pseudobulk_csv/current_wdsd_zonation/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| CF453 whole-hepatocyte pseudobulk transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`registry:wdsd_hepatocytes_transport → data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| CF453 lipid measurements<br>required | `data/metabolomics/cf453_liver_diet_20260617_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| FCG lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Lipid DA and enrichment outputs<br>required | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_scores.RData` | 03<br>full | Shipped in Git<br>Shipped result artifacts; actual FCG engine requires them, but17 validate-only does not preflight them |
| Lipid structural reference<br>required | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipids_with_structure.csv` | 06<br>full zonal07 structural branch | Shipped in Git<br>Shipped; needed when matched structural data exist;17 validate-only does not check it |
| Independent KD fitted effects<br>reused KD fit, not raw-experiment refitting | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_ttop_list.RData` | 07<br>all | Shipped in Git<br>Shipped current artifact or source input |
| TF/pathway resources<br>required | `support/TF_regulons.RData`<br>`support/Gonadal_Hormone_Genes.csv`<br>`support/m5.all.v2023.2.Mm.symbols.gmt` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen implementation engines<br>implementation dependency | `scripts/core/engines/05_zonation_analysis_legacy.R`<br>`scripts/core/engines/07_validation_experiments_legacy.R`<br>`registry:engine_fcg05 → scripts/core/engines/05_zonation_analysis_legacy.R`<br>`registry:engine_validation07 → scripts/core/engines/07_validation_experiments_legacy.R` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Retrospective FCG/CF453/GDX references<br>required | `miscellaneous/older_results/zonation_two_marker/*`<br>`miscellaneous/older_inputs/two_marker_zonation/RNA/*`<br>`miscellaneous/older_results/cf453_standalone_figure6/models.rds`<br>`miscellaneous/older_results/cf453_diet_impact_figure6/diet_analysis.rds`<br>`miscellaneous/older_results/cf453_diet_rewiring_figure6/rewiring_analysis.rds`<br>`registry:historical_fcg05 → miscellaneous/older_results/zonation_two_marker`<br>`registry:historical_fcg_zonation_csv → miscellaneous/older_inputs/two_marker_zonation/RNA/scaled_RNA_zonation.csv`<br>`registry:historical_fcg_zonation_metadata → miscellaneous/older_inputs/two_marker_zonation/RNA/meta_data_df_zonation.csv`<br>`registry:historical_gdx_zonation_rds → miscellaneous/older_inputs/two_marker_zonation/RNA/gdx_zonation_pseudobulks.rds`<br>`registry:historical_cf453_models → miscellaneous/older_results/cf453_standalone_figure6`<br>`registry:historical_cf453_direct → miscellaneous/older_results/cf453_diet_impact_figure6`<br>`registry:historical_cf453_rewiring → miscellaneous/older_results/cf453_diet_rewiring_figure6` | frozen<br>--with-manuscript-audit or --report-only | Mixed: some files are local-only<br>Mostly ignored local archive; restore exact original baselines. Old GDX RDS required for old/new supporting fit; current science does not need it. |
| Whole-hepatocyte DE comparison audit<br>denominator-definition comparison only | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData` | 02<br>--with-manuscript-audit | Shipped in Git<br>Shipped current artifact or source input |
| Private November manuscript and supplied preprocessing evidence<br>required | `manuscript/Cleland and Dugourd et al.docx`<br>`<source-root>/james_scripts_20261104/preprocessing_{02_fcg,03_gdx,04_wdsd}.R`<br>`<source-root>/Zonation_Genes.csv`<br>`results/legacy/pre_reorganization_baseline/zonation_marker_update_20261116/inputs/preprocessing_reference/*` | external<br>audit/report modes | Local-only; restore or regenerate; also runtime/external paths<br>Private DOCX ignored; exact saved reference snapshots may satisfy completed report replay. Fresh audit source-root must also contain preprocessing evidence; default public CSV root alone does not. |

| Output | Location | Mode |
| --- | --- | --- |
| Current staged inputs and scientific result stages | `results/legacy/pre_reorganization_baseline/zonation_marker_update_20261116/inputs/`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_zonation/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_layouts/`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_manuscript_panels/`<br>`results/runs/NAME/fcg_panel_manifest.csv`<br>`registry:current_root → results/current` | default science/full |
| Formal scientific table copies | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/`<br>`registry:current_root → results/current` | science when system Python available; audit/report |
| Old/new comparisons and private revision report | `results/legacy/pre_reorganization_baseline/zonation_marker_update_20261116/comparisons/`<br>`results/legacy/pre_reorganization_baseline/zonation_marker_update_20261116/report/`<br>`registry:current_root → results/current` | --with-manuscript-audit or --report-only |

**Command examples** (not executed by this documentation audit):

No-fit limited input validation

```sh
Rscript scripts/workflows/17_expanded_marker_zonation_update.R --validate-only
```

Current science; does not run03/06 or refit rawKD

```sh
Rscript scripts/workflows/17_expanded_marker_zonation_update.R --output=results/runs/expanded_markers_reproduction
```

Saved-cache QA/table/inventory/report/bundle refresh; private prerequisites

```sh
Rscript scripts/workflows/17_expanded_marker_zonation_update.R --report-only --output=results/runs/saved_batch
```

**Important distinctions:**

- Default staging selects the same current cohort transports as Workflows 05 and 14. An explicit --source-root can override the three zone inputs for batch reproduction.
- The scientific batch invokes the FCG and GDX modes of 05 and the zonal mode of 07. The audit invokes the report drivers to produce the historical comparisons.
- Normal scientific run does not require private manuscript, original datasets or Codex runtime.
- Optional Python tables-only copies13tableCSVs; statistical source CSVs do not depend on that copy.
- Fresh runs pass the saved15 lipid-results table and saved16 selected-pair source table to the November A4 renderer.
- Audit source-root is reused for preprocessing reference lookup: fresh audit needs a combined source folder or exact pre-staged references.
- Report-only implies audit and still requires saved model/checkpoint/comparison caches; it does not rebuild missing model stages.
- James retains nucleus-composition panels and exact executed marker-list confirmation.
- The direct Workflow 05 and 14 entries support individual reruns from the same expanded-marker inputs.

**Code checked:** [scripts/workflows/17_expanded_marker_zonation_update.R](../scripts/workflows/17_expanded_marker_zonation_update.R), [scripts/reports/stage_zonation_marker_update.R](../scripts/reports/stage_zonation_marker_update.R), [scripts/reports/run_zonation_update_fcg.R](../scripts/reports/run_zonation_update_fcg.R), [scripts/reports/run_zonation_update_gdx.R](../scripts/reports/run_zonation_update_gdx.R), [scripts/core/zonation_update_fcg.R](../scripts/core/zonation_update_fcg.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R), [scripts/core/zonation_update_gdx.R](../scripts/core/zonation_update_gdx.R), [scripts/core/engines/05_zonation_analysis_legacy.R](../scripts/core/engines/05_zonation_analysis_legacy.R), [scripts/core/engines/07_validation_experiments_legacy.R](../scripts/core/engines/07_validation_experiments_legacy.R), [scripts/reports/prepare_zonation_update_report_sources.py](../scripts/reports/prepare_zonation_update_report_sources.py), [scripts/config/analysis_release.R](../scripts/config/analysis_release.R).


## Workflow 18

**FCG gonad × chromosome factorial models — Optional manuscript analysis with shipped inputs**

Fit the formal gonad × chromosome tests and render Figures S1G and S4A from the same feature-level results as Table S4.

**Entry:** `scripts/workflows/18_fcg_gonad_chromosome.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Manuscript references** — [Figure S1G](../results/current_panels.md#figs1g), [Figure S4A](../results/current_panels.md#figs4a), [Table S4](../results/current_panels.md#tables4).

**Validation:** Validates both feature-by-mouse matrices and sample alignment. Fits the sum-coded and four-cell limma parameterizations and compares estimates, moderated t, p and df.

**Writes / overwrite behavior:** Publishes from a sibling staging directory to a fresh destination outside the approved and legacy release roots.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Scaled whole-cell RNA split files and main RNA metadata<br>Hepatocyte expression and RNA mouse roster shared with Workflow 02. | `data/RNA/scaled_RNA_{1,2,3}.csv`<br>`data/RNA/meta_data_df.csv` | 01<br>fit or validate-only | Shipped in Git<br> |
| Mouse overview workbook and FCG lipid intensities<br>Four genotype groups and log2-transformed lipid intensities on Workflow 03's RNA-matched roster. | `data/Suppl_Table_1_OverviewData.xlsx`<br>`data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>fit or validate-only | Shipped in Git<br>The overview workbook is tracked. The FCG lipid intensity matrix is a local DKFZ path; the repository's own FCG lipidomics inputs are data/metabolomics/fcg_liver_csb126_merged.csv, _neg.csv and _pos.csv. |
| Factorial and presentation packages<br>Moderation, data loading, input provenance and shared panel export. | `resource:limma, readr, readxl, dplyr, ggplot2, ggrepel, patchwork, scales, digest, jsonlite, svglite, ragg` | external<br>fit, validation and rendering | External package/resource<br>Install in the R environment used to run the workflow. |

| Output | Location | Mode |
| --- | --- | --- |
| Figures S1G and S4A as PDF | `<factorial-output>/<section>/panels/Figure{S1G,S4A}.pdf` | fit and render |
| Table S4, term summaries, within-chromosome correlations, sample roster and provenance | `<factorial-output>/supplementary_tables/TableS4*.csv`<br>`<factorial-output>/samples.csv`<br>`<factorial-output>/input_sha256.csv` | fit and render |

**Command examples** (not executed by this documentation audit):

Fit both assays, export Table S4 and render its two panels.

```sh
Rscript scripts/workflows/18_fcg_gonad_chromosome.R --output=results/runs/revised_fcg_factorial
```

Fit and cross-check both assays in memory.

```sh
Rscript scripts/workflows/18_fcg_gonad_chromosome.R --validate-only
```

**Important distinctions:**

- Shares the inputs and preparation conventions of Workflows 02 and 03. It reads the public split expression CSVs and matches 43 mice across the two assays.
- The supplied S4A code fits all 20,123 scaled-expression genes. The plan records the discrepancy with the 14,245-gene analysis in the manuscript and reviewer-response text.
- Each assay and term has its own BH family. Effect units are log2 intensity or scaled expression.

**Code checked:** [scripts/core/data_loading.R](../scripts/core/data_loading.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/reports/saved_panels_common.R](../scripts/reports/saved_panels_common.R).


## Workflow 19

**Manuscript nucleus, follow-up cohort, assay and published data replays — Verified collaborator cohort, local assay and published data replays**

Replay December cohort, FCG nucleus QC, phenotype and local assay panels, compare lipidomes, verify zonation assignments and sorted-fraction checks, and quantify liver binding-site overlap.

**Entry:** `scripts/workflows/19_manuscript_cohort_panels.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 1A](../results/current_panels.md#fig1a), [Figure 1I](../results/current_panels.md#fig1i), [Figure 1J](../results/current_panels.md#fig1j), [Figure 2A](../results/current_panels.md#fig2a), [Figure 2C](../results/current_panels.md#fig2c), [Figure 3D](../results/current_panels.md#fig3d), [Figure 3E](../results/current_panels.md#fig3e), [Figure 3H](../results/current_panels.md#fig3h), [Figure 3I](../results/current_panels.md#fig3i), [Figure 3J](../results/current_panels.md#fig3j), [Figure S1F](../results/current_panels.md#figs1f), [Figure S1H](../results/current_panels.md#figs1h), [Figure S2A](../results/current_panels.md#figs2a), [Figure S2B](../results/current_panels.md#figs2b), [Figure S2C](../results/current_panels.md#figs2c), [Figure S2D](../results/current_panels.md#figs2d), [Figure S2E](../results/current_panels.md#figs2e), [Figure S2F](../results/current_panels.md#figs2f), [Figure S3A](../results/current_panels.md#figs3a), [Figure S3B](../results/current_panels.md#figs3b), [Figure S3C](../results/current_panels.md#figs3c), [Figure S3D](../results/current_panels.md#figs3d), [Figure S3E](../results/current_panels.md#figs3e), [Figure S3F](../results/current_panels.md#figs3f), [Figure S3G](../results/current_panels.md#figs3g), [Figure S3H](../results/current_panels.md#figs3h), [Figure S4B](../results/current_panels.md#figs4b), [Figure S4C](../results/current_panels.md#figs4c), [Figure S4D](../results/current_panels.md#figs4d), [Figure S5A](../results/current_panels.md#figs5a), [Figure S5B](../results/current_panels.md#figs5b), [Figure S5C](../results/current_panels.md#figs5c), [Figure S5D](../results/current_panels.md#figs5d), [Figure S5G](../results/current_panels.md#figs5g), [Figure S5H](../results/current_panels.md#figs5h), [Figure S5I](../results/current_panels.md#figs5i), [Figure S6E](../results/current_panels.md#figs6e), [Figure S6F](../results/current_panels.md#figs6f), [Figure S6G](../results/current_panels.md#figs6g), [Figure S6H](../results/current_panels.md#figs6h), [Figure S7D](../results/current_panels.md#figs7d), [Figure S9B](../results/current_panels.md#figs9b), [Figure S9D](../results/current_panels.md#figs9d), [Figure S10A](../results/current_panels.md#figs10a), [Figure S10B](../results/current_panels.md#figs10b), [Figure S10C](../results/current_panels.md#figs10c), [Figure S11A](../results/current_panels.md#figs11a), [Figure S11B](../results/current_panels.md#figs11b), [Figure S11C](../results/current_panels.md#figs11c), [Figure S11D](../results/current_panels.md#figs11d), [Figure S11E](../results/current_panels.md#figs11e), [Figure S11F](../results/current_panels.md#figs11f), [Figure S12B](../results/current_panels.md#figs12b), [Figure S13A](../results/current_panels.md#figs13a), [Figure S13B](../results/current_panels.md#figs13b), [Figure S13G](../results/current_panels.md#figs13g), [Figure S14A](../results/current_panels.md#figs14a), [Figure S14B](../results/current_panels.md#figs14b), [Figure S14G](../results/current_panels.md#figs14g), [Figure S15A](../results/current_panels.md#figs15a), [Figure S15E](../results/current_panels.md#figs15e), [Figure S15F](../results/current_panels.md#figs15f), [Figure S15G](../results/current_panels.md#figs15g), [Figure S17D](../results/current_panels.md#figs17d), [Figure S17E](../results/current_panels.md#figs17e), [Figure S17H](../results/current_panels.md#figs17h), [Figure S18A](../results/current_panels.md#figs18a), [Figure S18B](../results/current_panels.md#figs18b), [Figure S18C](../results/current_panels.md#figs18c), [Figure S20A](../results/current_panels.md#figs20a), [Figure 4D](../results/current_panels.md#fig4d), [Figure 4H](../results/current_panels.md#fig4h), [Figure 4I](../results/current_panels.md#fig4i), [Figure 4J](../results/current_panels.md#fig4j), [Figure 4K](../results/current_panels.md#fig4k), [Figure 5E](../results/current_panels.md#fig5e), [Figure 6B](../results/current_panels.md#fig6b), [Figure 6C](../results/current_panels.md#fig6c), [Table S3](../results/current_panels.md#tables3), [Table S5](../results/current_panels.md#tables5), [Table S7](../results/current_panels.md#tables7), [Table S8](../results/current_panels.md#tables8), [Table S9](../results/current_panels.md#tables9), [Table S10](../results/current_panels.md#tables10), [Table S14](../results/current_panels.md#tables14), [Table S19](../results/current_panels.md#tables19), [Table S20](../results/current_panels.md#tables20), [Table S21](../results/current_panels.md#tables21), [Table S22](../results/current_panels.md#tables22), [Table S23](../results/current_panels.md#tables23).

**Supporting role** — Replays FCG nucleus composition, hormone replacement, P14, human snRNA-seq and CF453 QC from their explicit cohort handoffs. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 04](../results/current_panels.md#section-04), [section 06](../results/current_panels.md#section-06).

**Validation:** Checks the required inputs, mouse and donor joins, FCG marker detection, GDX pump flags and vehicle overlap, CF453 count agreement, and human nucleus counts and fitted roster. Atlas checks the exported mice against the released roster, the complete Xist and Y-linked separation of XX and XY mice, and the marker sums against the nucleus counts. Phenotype checks the organ weight group sizes. The siRNA replay verifies sample blocks and all 27 Table S19 rows. S15A checks marker labels and paired samples and can verify the two benchmark tables. The published lipid modes verify source labels, released mouse coefficients and matched sum compositions. The mouse mode also checks Soares bar calibration and Surma animal membership. XO verifies the roster across ion modes and normalizations. The assignment comparison recalculates and verifies the seven supplied contrast summaries. Binding checks the released expression background and reports peak liftover and matching. --validate-only exercises the selected calculations in memory.

**Writes / overwrite behavior:** Writes to a new staged output directory outside the approved and legacy release roots.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Verified handoff manifest<br>Identifies the production input payloads and verification files by handoff-relative path and SHA-256. | `docs/provenance/james_cohort_inputs_20261204.csv` | curated<br>all | Shipped in Git<br>Repository manifest for the 4 December handoff. The original payloads are stored alongside the repository. |
| FCG scored nuclei, marker filter ledger and marker counts and ranks<br>S14G and S13B use nucleus scores and the executed marker ledger. S13A and S14A use the marker counts and within-nucleus ranks. | `data/cohorts/fcg/zonation_score_per_nucleus.csv.gz`<br>`data/cohorts/fcg/zonation_score_marker_detection.csv`<br>`data/cohorts/fcg/zonation_marker_counts_per_nucleus.csv.gz`<br>`data/cohorts/fcg/zonation_marker_ranks_per_nucleus.csv.gz` | 00b<br>fcg | Shipped in Git<br>Tracked; the marker tables are written by scripts/maintenance/export_fcg_marker_nuclei.R. |
| Approved FCG zonal roster and published marker candidates<br>Cross-check FCG mouse/gonad IDs and supply the S13A candidate marker list. | `data/RNA/pseudobulk_csv/current_fcg_zonation/metadata_part001.csv`<br>`data/RNA/zonation/current/Zonation_Genes.csv` | curated<br>fcg | Shipped in Git<br> |
| GDX hormone-arm metadata, RNA counts and merged lipids<br>Linked 38-mouse cohort, with six failed-pump exclusions from the full 44-mouse cohort. | `<gdx-handoff>/gdx_hormone_roster_44mice_pump_status.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_cell_types/counts.csv`<br>`<gdx-handoff>/lipidomics_gdxhr_merged_38mice.csv` | external<br>gdx | Shipped in Git; also runtime/external paths<br>Supplied in 2_gdx_hormone_replacement. The roster and merged lipids were checked against the workbook and raw MS-DIAL files supplied alongside them. |
| GDX vehicle hepatocyte count transport<br>Raw hepatocyte counts of all 22 vehicle mice. Rule B: the sham-versus-gonadectomy and sham sex contrasts of Tables S10a and Figure S5C are fitted here, because the three pumpless vehicle males are absent from the eight-group object. | `data/RNA/cell_type_counts/gdx_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/gdx_cell_types/profiles.csv`<br>`data/RNA/cell_type_counts/gdx_cell_types/manifest.json` | curated<br>--cohort=gdx | Shipped in Git<br>Tracked; exported from gdx_sci/gdx_pseudobulks.rds by scripts/maintenance/export_cell_type_counts.R with an exact round trip. |
| Released GDX vehicle-only lipid table<br>Cross-checks overlapping feature IDs, ontology and intensities in the hormone-arm lipid input. | `data/metabolomics/gdx_hormone_csb177_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>gdx S5D | Shipped in Git<br>The merged hormone-arm lipid table is tracked; lipid_crosswalk.csv is a local DKFZ helper used only for this cross-check. |
| CF453 all-nucleus QC, hepatocyte scores and phenotype sheet<br>RNA library-to-mouse pairing, all-nucleus and hepatocyte QC and liver/body weights. | `data/cohorts/cf453/reprocessed/nuclei.csv.gz`<br>`data/cohorts/cf453/reprocessed/zonation_score_per_nucleus.csv.gz`<br>`data/cohorts/cf453/Mouse_phenotypes.csv` | external<br>cf453 | Shipped in Git<br>Tracked. The nucleus tables come from scripts/reports/cf453_reprocessing.R (workflow 00d plan); the phenotype sheet was supplied in 3_cf453_qc. |
| CF453 28-mouse lipid model intake<br>Group roster and lipid normalization metrics for S18A. | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/tables/metadata.csv` | 14<br>cf453 | Shipped in Git<br> |
| Adult FCG and vehicle GDX whole-cell counts<br>Receptor CPM and shared count-based FCG gonad and male GDX contrasts for S4D and the adult-reference reversal calculation. | `data/RNA/cell_type_counts/fcg_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/gdx_cell_types/counts.csv` | external<br>p14 and assays S4C/S4D | Shipped in Git<br>Tracked defaults of --fcg and --gdx. |
| Pre-pubertal hepatocyte count transport<br>Six P14 mice, with three per sex, used for S5A–B and Table S9. | `data/RNA/cell_type_counts/p14_cell_types/counts.csv` | 00f<br>p14 | Shipped in Git<br>Tracked default of --p14. |
| Human public metadata and provenance<br>Pinned GEO sample metadata and age brackets, with hashes for the delivered human PDFs. | `support/human_gse210077_donors.csv`<br>`docs/provenance/human_gse210077_snapshot.json` | curated<br>human | Shipped in Git<br>The public SOFT URL and SHA-256 are recorded in the snapshot ledger. |
| Human processed donor-zone counts, resolved orthology, nucleus scores and fitted roster<br>GSE210077 hepatocyte counts by donor and zone, orthologue matching, S6G nucleus assignments and the 36-to-35 donor reconciliation. | `data/external/GSE210077/zone_pseudobulk/counts.csv`<br>`data/external/GSE210077/human_rahman_orthologs_resolved.csv`<br>`data/external/GSE210077/human_rahman_cells.csv.gz`<br>`data/external/GSE210077/human_rahman_fitted_donors.csv` | 00e<br>human | Shipped in Git<br>Tracked. The workflow compares its calculated donor membership with the fitted roster. |
| Whole-hepatocyte mouse effects<br>Mouse gonadal and chromosome t-statistics for Figures old 2J and S6E. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv` | 02<br>human | Shipped in Git<br> |
| Paired mouse zonation effects<br>Overall and zonal sex t-statistics for age-specific direction agreement. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv` | 05<br>human | Shipped in Git<br> |
| April primary-hepatocyte RNA counts and CSB334/335/336 length-scaled counts<br>Knockdown, marker expression, blocked shared-response and lipid treatment RNA panels. CSB headers supply the sample IDs and blocked condition order. | `<assay-input>/bulk_rnaseq/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv`<br>`<assay-input>/bulk_rnaseq/salmon.merged.gene_counts_length_scaled_csb334.tsv`<br>`<assay-input>/bulk_rnaseq/salmon.merged.gene_counts_length_scaled_csb335.tsv`<br>`<assay-input>/bulk_rnaseq/salmon.merged.gene_counts_length_scaled_csb336.tsv` | external<br>assays 2G, 4E, S9B, S10C, S10A, S11B, S17D and Table S20, plus sirna CSB334/336 | External / runtime-supplied<br>Original project assay files. The separate CSB sample sheets are runtime-supplied cross-checks when available. |
| Published April RNA sample metadata<br>Optional check of condition and replicate block for the 16 deposited April RNA libraries. | `<published-april-input>/E-MTAB-17079.sdrf.txt` | external<br>assays S10A and sirna | External / runtime-supplied<br>Public BioStudies sample metadata, supplied with --april-sdrf. |
| Organ collection weights<br>53 organ-collection records for Figure S11A. | `<handoff>/exports/Organ-collection-database---both-batches.csv` | external<br>phenotype | External / runtime-supplied<br>The table is in the local 8 December handoff. Supply its exports directory. |
| FCG all-nucleus exports<br>Per-nucleus QC metrics, Xist and Y-linked counts, cell types and UMAP for S3A–E, S3F and S3H; per-mouse marker sums and the 43-mouse FindAllMarkers table for S3G. | `<fcg-nucleus-exports>/fcg_all_nuclei.csv.gz`<br>`<fcg-nucleus-exports>/genes_Y.csv`<br>`<fcg-nucleus-exports>/FigS3G_celltype_markers.csv`<br>`<fcg-nucleus-exports>/fcg_marker_expression_by_mouse.csv.gz` | 00b<br>atlas | External / runtime-supplied<br>Written by scripts/workflows/00b_fcg_nucleus_exports.R from the local annotated object. The 9 December 2026 run is hashed in docs/provenance/fcg_nucleus_exports_20261209.csv. Not committed. |
| Released FCG mouse roster<br>Cross-checks the 43 FCG mice and their gonad and chromosome assignment in the nucleus exports. | `data/Suppl_Table_1_OverviewData.xlsx`<br>`data/RNA/meta_data_df.csv` | curated<br>atlas | Shipped in Git<br> |
| March and April hepatocyte siRNA RNA-seq and Table S19 reference<br>Symbol count matrices and sample sheets for the two March rounds and the April round. The executed Table S19 supplies the five-round comparison. | `<handoff>/large_transfer/primary_heps_rnaseq/20250319transfections/`<br>`<handoff>/large_transfer/primary_heps_rnaseq/20250325transfections/`<br>`<handoff>/large_transfer/primary_heps_rnaseq/20250423transfections/`<br>`<handoff>/exports/TableS19_knockdown_efficiency_all_rounds.csv` | external<br>sirna | External / runtime-supplied<br>Use the 8 December handoff root. The raw count matrices, sample sheets and original reference stay local. |
| Released April knockdown lipid ULM outcomes<br>The saved on-target global-network ULM rows for Figure S10B and Table S19. The filename predates the current supplement numbering. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv` | 07<br>sirna | Shipped in Git<br> |
| P4562 Cyp2c38 heterozygous KO intensities and weighted limma contrasts<br>Facility-normalised observed protein levels and nominal p values for the two within-sex KO contrasts. | `data/proteomics/cyp2c38ko_liver_proteomics.csv` | external<br>assays 3J | Shipped in Git<br>Use the original P4562 facility exports from the local assay directory. |
| Sorted-hepatocyte small molecules and lipids<br>Curated MS-DIAL areas for paired PC and PP fractions. S1H uses negative-mode lipid raw areas. S15A uses the negative-mode small molecules. S15E plots negative-mode TIC areas of PI 36:2 and PI 40:6 and fits both lipid ion modes' raw areas. Figure S17H fits the raw areas of the chain-resolved sphingolipids of both ion modes inside each zone. | `data/metabolomics/sorted_hepatocytes_metab_exp1_20261103/raw`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106_merged.csv`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106_neg.csv`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106_pos.csv` | curated<br>assays S1H and sorted S15A/S15E/S15F/S17H | Shipped in Git<br>The sorted-hepatocyte lipid exports are tracked under data/metabolomics/; the small-molecule raw folder is a local DKFZ path. Both are curated exports from the November core-facility archives, with LF line endings (archive checksums in the folder README). |
| FCG N-acyl chain axis<br>The FCG curve of Figures 3J and S7D, with which the curve of each sorted zone is compared. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/chain_specificity/tables/fcg_sex_effect_by_nacyl_chain.csv` | 07<br>sorted S17H | Shipped in Git<br> |
| Executed TFN29 fit and sorting benchmarks<br>TFN29 paired PC minus PP effects and marker labels for S15A, with optional independent FACS and metabolite fit checks. | `<handoff>/exports/FigS15A_sorted_hepatocyte_rnaseq_zone.csv`<br>`<handoff>/large_transfer/benmoshe_reference/BenMoshe2019_SuppTable2_cpm.csv`<br>`<handoff>/exports/FigS15A_sorted_hepatocyte_metabolomics_sex.csv` | external<br>sorted S15A | External / runtime-supplied<br>Use the fitted RNA export and reference tables from the local 8 December handoff. |
| Liver ChIP peak and coordinate reference<br>Wild-type liver AR and ERα peaks, mm9-to-mm10 coordinate chain and GENCODE M23 gene intervals for S4B. | `<binding-input>/kkzl_183_3_rd_v_pool_1_glitr.gz`<br>`<binding-input>/kkzl_183_1_rd_v_pool_p5_glitr.gz`<br>`<binding-input>/gencode.vM23.annotation.gtf.gz`<br>`<binding-input>/mm9ToMm10.over.chain.gz` | external<br>binding | External / runtime-supplied<br>Public sources. Download links are in the workflow plan. |
| Released hepatocyte gonadal contrasts<br>BH family, bias direction and expressed gene background for Figure S4B and Table S7. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData` | 02<br>binding | Shipped in Git<br> |
| Released FCG gonadal lipid effects<br>FCG Testes vs Ovaries feature IDs, moderated t and BH values for S1H. Feature-level log2 effects cross-check both published comparisons before sum-composition refitting. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>assays S1H, plasma and mouse | Shipped in Git<br> |
| Cleaned FCG lipids and paired RNA mouse roster<br>The 1,069 deduplicated lipids and the 43 mice used to sum abundances and fit the mouse gonadal effect. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`<br>`data/Suppl_Table_1_OverviewData.xlsx`<br>`data/RNA/meta_data_df.csv` | 49<br>plasma and mouse | Shipped in Git<br>The FCG lipid intensity matrix is a local DKFZ path; the repository's own FCG lipidomics inputs are data/metabolomics/fcg_liver_csb126_merged.csv, _neg.csv and _pos.csv. The other files are tracked. |
| Beyene 2020 plasma lipidomics supplements<br>S5 Table supplies sex effects for the shared published measures. S1 Data supplies the menopause effects and an independent check of the AusDiab sex estimates. | `<beyene-input>/journal.pbio.3000870.s024.xlsx`<br>`<beyene-input>/journal.pbio.3000870.s037.xlsx` | external<br>plasma | External / runtime-supplied<br>Public PLOS Biology workbooks. The workflow plan links to the supplements and gives commands to download them under results/runs/. |
| Soares Figure 5 and Surma Lipidomes workbook<br>The vector PDF supplies Soares class and species means. Supplementary Data 1 supplies the per-mouse liver amounts, sex, diet and strain for Surma. | `<published-mouse-input>/soares2017_nbm3761.pdf`<br>`<published-mouse-input>/41598_2021_98702_MOESM1_ESM.xlsx` | external<br>mouse | External / runtime-supplied<br>Public EPFL PDF and Scientific Reports supplement available via Europe PMC. The workflow plan gives the local download commands. |
| XO and XX female curated lipidomics tables<br>Curated TIC abundance and matched sample assignments for the XO minus XX fit. The curated BMIS tables supply the sensitivity columns. | `data/metabolomics/xx_vs_xo_20260619/raw/neg/`<br>`data/metabolomics/xx_vs_xo_20260619/raw/pos/` | curated<br>xo | Shipped in Git<br>Held outside Git, in the misc folder beside the repository: the four curated MS-DIAL tables extracted byte for byte from the two delivered archives (../data/metabolomics/xx_vs_xo_20260619/README.md). The archives themselves (TIFF-heavy, 103 MB) are not needed. |
| Released FCG chromosome lipid fit<br>FCG species IDs and XY minus XX moderated t and nominal p values for Figure S1F. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>xo | Shipped in Git<br> |
| Executed B1 two-marker and score-based zonation comparison<br>Fitted t and FDR values for the seven contrasts and reference summary values for Figure S14B and Table S23. | `<assignment-input>/TableS23_score_vs_two_marker_per_gene_t.csv.gz`<br>`<assignment-input>/TableS23_score_vs_two_marker_summary.csv` | external<br>assignment | External / runtime-supplied<br>Local 8 December handoff under exports. |
| Primary-hepatocyte zonation marker set<br>Ordered pericentral and periportal markers for the Mtmr11 RNA-seq dot plot and the TFN29 marker-label check. | `data/RNA/zonation/current/Zonation_Genes.csv` | curated<br>assays S17D and sorted S15A | Shipped in Git<br> |
| Analysis and graphics libraries<br>Pseudobulk modelling, optional nucleus rescoring, input and panel export. | `resource:limma, edgeR, statmod, SeuratObject, Matrix, UCell, BiocParallel, readxl, tidyverse panel code and shared graphics devices`<br>`resource:Python with pdfplumber for Soares Figure 5`<br>`resource:rtracklayer and Bioconductor genomic range packages for S4B` | external<br>cohort-specific | External package/resource<br>See the workflow plan for dependencies and the versions used in the production fits. |
| Donor-level test of the human agreement<br>The p values and null ranges printed in Figures S6F and S6H. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/human_donor_permutation_summary.csv` | 57<br>human | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| FCG S14G, S13B, S13A, S14A and Table S22 | `<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/` | fcg |
| GDX S5C, S5D and Table S10 | `<cohort-output>/02_gonadal_sex_and_hepatocyte_gene_expression/` | gdx |
| CF453 S18A animal-level QC and the Figure S20A, 6B and S18B phenotype plots (body weight, pathology score, liver weight) | `<cohort-output>/06_western_diet_and_gene_lipid_circuitry/` | cf453 |
| P14 S5A–B and Table S9, including the four rank bands | `<cohort-output>/02_gonadal_sex_and_hepatocyte_gene_expression/` | p14 |
| Human old 2J, S6E–H and Table S14 | `<cohort-output>/02_gonadal_sex_and_hepatocyte_gene_expression/`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/` | human |
| 3E, 3I, 5E, S1H, S4C, S4D, S9B, S9D, S11B, S10A, S10C, S17D and Tables S8, S20 and S21 | `<cohort-output>/section/panels/`<br>`<cohort-output>/section/source_data/`<br>`<cohort-output>/section/supplementary_tables/`<br>`<cohort-output>/panel_inputs.csv`<br>`<cohort-output>/input_sha256.csv` | assays |
| Figure 1J and S2C, matched Table S3b, plotted data and input provenance | `<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/panels/`<br>`<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/source_data/`<br>`<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3b_human_plasma_lipidome_comparison.csv`<br>`<cohort-output>/panel_inputs.csv`<br>`<cohort-output>/input_sha256.csv` | plasma |
| Figure S2A, matched Table S3a, digitization and model audit | `<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/panels/`<br>`<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/source_data/`<br>`<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3a_published_lipidome_comparison.csv`<br>`<cohort-output>/panel_inputs.csv`<br>`<cohort-output>/input_sha256.csv` | mouse |
| Figure S1F, Table S5 and the lipid feature and sample audits | `<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/panels/FigureS1F.pdf`<br>`<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/source_data/`<br>`<cohort-output>/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS5.csv`<br>`<cohort-output>/panel_inputs.csv`<br>`<cohort-output>/input_sha256.csv` | xo |
| Figure S14B and Table S23 per-gene and contrast summaries | `<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/panels/FigureS14B.pdf`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/source_data/`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS23_per_gene_t.csv`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS23_summary.csv` | assignment |
| Figure S4B, Table S7 and peak and enrichment audits | `<cohort-output>/02_gonadal_sex_and_hepatocyte_gene_expression/` | binding |
| Figure S11A, points and analysis summaries | `<cohort-output>/03_gonadal_sex_biased_regulatory_circuitry/panels/FigureS11A.pdf`<br>`<cohort-output>/03_gonadal_sex_biased_regulatory_circuitry/source_data/` | phenotype |
| FCG S3A–E, S3F, S3G and S3H, nucleus totals and immune proportions | `<cohort-output>/02_gonadal_sex_and_hepatocyte_gene_expression/` | atlas |
| Figure S10B, Table S19 and RNA sample ledger | `<cohort-output>/03_gonadal_sex_biased_regulatory_circuitry/panels/FigureS10B.pdf`<br>`<cohort-output>/03_gonadal_sex_biased_regulatory_circuitry/source_data/`<br>`<cohort-output>/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv` | sirna |
| Figure S15A, sorting benchmark data, S15E lipid source data, S15F sorted vs MALDI-MSI comparison and the Figure S17H N-acyl chain axis | `<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/panels/FigureS15A.pdf`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/panels/FigureS15F.pdf`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/panels/FigureS17H.pdf`<br>`<cohort-output>/04_pericentral_and_periportal_hepatocyte_bias/source_data/` | sorted |

**Command examples** (not executed by this documentation audit):

Render the FCG counts and score distribution from the compact executed exports.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg --input=FCG_HANDOFF --panels=S14G,S13B --output=results/runs/fcg_nuclei
```

Validate the human donor-zone counts, assignments, orthologues and mouse reference.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=human --input=HUMAN_HANDOFF --validate-only
```

Fit the adult and P14 reference contrasts and render S5A, S5B and all Table S9 components.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=p14 --input=P14_HANDOFF --output=results/runs/p14_s8ab
```

Fit or read the local assay results and export twelve panels, the input ledger and Tables S8, S20 and S21. Table S20a requires CSB334 counts.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays --input=ORIGINAL_DATASETS --output=results/runs/local_assay_panels
```

Rebuild Table S3b from the two published workbooks, fit the matched FCG comparison and render 1J and S2C.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma --input=results/runs/beyene_2020 --output=results/runs/beyene_plasma_panels
```

Digitize Soares Figure 5, fit the matched Surma liver comparison and export Table S3a and S2A.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=mouse --input=results/runs/published_mouse_lipidomes_20261208 --output=results/runs/published_mouse_comparison
```

Fit XO minus XX on the curated TIC exports, match the FCG chromosome effects and export S1F and Table S5.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=xo --output=results/runs/xo_lipidomics
```

Check all seven assignment summaries and export S14B and both Table S23 files.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assignment --output=results/runs/zonation_assignment
```

Render S4B and export Table S7 with gene-level binding flags and the enrichment audit.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=binding --input=results/runs/public_binding_sources_20261208 --output=results/runs/binding_overlap
```

Replay the organ-collection weights for S11A.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=phenotype --input=HANDOFF_EXPORTS --output=results/runs/phenotype_panels
```

Render the per-mouse QC, chromosome assignment, cell-type UMAP, marker dot plot and composition panels of the 43 FCG mice.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=atlas --input=FCG_NUCLEUS_EXPORTS --output=results/runs/fcg_atlas
```

Refit the five RNA rounds, match the April ULM outcomes and verify S10B and Table S19.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sirna --input=DECEMBER_8_HANDOFF --output=results/runs/sirna_efficiency
```

Render the zonal marker, FACS benchmark and paired metabolite checks for S15A.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15A --input=ORIGINAL_DATASETS --sorted-rna=TFN29_FIT_CSV --output=results/runs/sorting_qc
```

Export the lipid source analysis while retaining the S15E handoff in the index.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15E --input=ORIGINAL_DATASETS --output=results/runs/sorted_lipid_sources
```

Match the sorted lipidome to the Workflow 24 MALDI-MSI ion tables by m/z and compare the sex x zone interaction ion by ion (S15F).

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15F --output=results/runs/sorted_maldi
```

**Important distinctions:**

- Each cohort has explicit file overrides and a subset of panel labels. The plan records the verified handoff, package versions and numerical differences from the archived benchmarks.
- S14G uses all hepatocyte nuclei as denominator. S14A uses assigned nuclei separately for each variant.
- S3A–E, S3F, S3G and S3H use the 43 FCG mice (419,906 nuclei). figure_s5.R and figure_s6.R drew S3F, S3G and S3H on all 466,412 nuclei, five XYT-WT males included; the immune-proportion table reports both populations.
- S5A shows the large adult-effect subset and five sex-chromosome markers. S5B uses all matched gonad-dependent genes and exports both denominators in the four-row Table S9 summary.
- Human age bands derive from deposited age intervals. The fitted donor ledger records Liver-9's failure at nucleus QC.
- S1H source data supply the sorted component of Table S3. S10A exports the shared-response classifications and the two CSB fit components of Table S20.
- Table S3b matches on lipid class and sum composition. 2E uses all 58 matched sphingolipid compositions by chain length, across Cer, SM, HexCer, Hex2Cer, Hex3Cer and GM3. S2C shows the subset with one total double bond.
- Table S3a uses within-class shares for Soares species and diet- and strain-adjusted mol% effects for Surma.
- S1F uses the independent XO minus XX TIC fit and the FCG XY minus XX fit. S14B uses the executed B1 gene universe.
- S10B fixes the voom LOWESS span at 0.5 to reproduce the executed Table S19. S15A uses the executed TFN29 RNA fit.

**Code checked:** [scripts/core/beyene_plasma_lipidomics.R](../scripts/core/beyene_plasma_lipidomics.R), [scripts/core/fcg_lipidome_reference.R](../scripts/core/fcg_lipidome_reference.R), [scripts/core/followup_pseudobulk.R](../scripts/core/followup_pseudobulk.R), [scripts/core/n_acyl_chain.R](../scripts/core/n_acyl_chain.R), [scripts/core/published_mouse_lipidomics.R](../scripts/core/published_mouse_lipidomics.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/reports/cohort_panel_io.R](../scripts/reports/cohort_panel_io.R), [scripts/reports/cohort_panels_assignment.R](../scripts/reports/cohort_panels_assignment.R), [scripts/reports/cohort_panels_atlas.R](../scripts/reports/cohort_panels_atlas.R), [scripts/reports/stage_archived_panels.py](../scripts/reports/stage_archived_panels.py), [scripts/reports/cohort_panels_fcg.R](../scripts/reports/cohort_panels_fcg.R), [scripts/reports/cohort_panels_gdx.R](../scripts/reports/cohort_panels_gdx.R), [scripts/reports/cohort_panels_cf453.R](../scripts/reports/cohort_panels_cf453.R), [scripts/reports/cohort_panels_p14.R](../scripts/reports/cohort_panels_p14.R), [scripts/reports/cohort_panels_human.R](../scripts/reports/cohort_panels_human.R), [scripts/reports/cohort_panels_assays.R](../scripts/reports/cohort_panels_assays.R), [scripts/reports/cohort_panels_assay_reference.R](../scripts/reports/cohort_panels_assay_reference.R), [scripts/reports/cohort_panels_flat_box.R](../scripts/reports/cohort_panels_flat_box.R), [scripts/reports/cyp2c38_hetko_design_schematic.R](../scripts/reports/cyp2c38_hetko_design_schematic.R), [scripts/reports/lipid_treatment_design_schematic.R](../scripts/reports/lipid_treatment_design_schematic.R), [scripts/reports/cohort_panels_assay_responses.R](../scripts/reports/cohort_panels_assay_responses.R), [scripts/reports/cohort_panels_assay_transcripts.R](../scripts/reports/cohort_panels_assay_transcripts.R), [scripts/reports/cohort_panels_binding.R](../scripts/reports/cohort_panels_binding.R), [scripts/reports/cohort_panels_phenotype.R](../scripts/reports/cohort_panels_phenotype.R), [scripts/reports/cohort_panels_sirna.R](../scripts/reports/cohort_panels_sirna.R), [scripts/reports/cohort_panels_sorted.R](../scripts/reports/cohort_panels_sorted.R), [scripts/reports/cohort_panels_sorted_chain.R](../scripts/reports/cohort_panels_sorted_chain.R), [scripts/reports/cohort_panels_sorting_qc.R](../scripts/reports/cohort_panels_sorting_qc.R), [scripts/reports/cohort_panels_mouse.R](../scripts/reports/cohort_panels_mouse.R), [scripts/reports/cohort_panels_plasma.R](../scripts/reports/cohort_panels_plasma.R), [scripts/reports/cohort_panels_xo.R](../scripts/reports/cohort_panels_xo.R), [scripts/reports/digitize_soares_figure5.py](../scripts/reports/digitize_soares_figure5.py), [tests/test_manuscript_cohort_panels.R](../tests/test_manuscript_cohort_panels.R).


## Workflow 23

**Whole-section RNA FISH zonation in gonadectomised and Cyp2c38 hetKO livers — Executable; csb177 verified rerun 9 December 2026, csb327 run 17 December 2026**

Segment each csb177 Cyp2e1/Cyp2f2 RNA FISH section into pericentral and periportal tissue with a gain- and offset-invariant local rule, compare % of each between female sham, male sham and male GDX, and render Figure S13H. With --cohort=cyp2c38ko, compare male csb327 hetKO with wild type and render Figure S14E.

**Entry:** `scripts/workflows/23_gdx_rna_fish_zonation.sh`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S13H](../results/current_panels.md#figs13h), [Figure S14E](../results/current_panels.md#figs14e).

**Validation:** --validate-only checks the metadata, the 17-section slide list, the Python environment and either the raw slides with bftools, the level-13 TIFFs or a saved segmentation, and writes nothing. gdx_zone_shares.py recomputes the Figure S13H Welch p with SciPy and stops on disagreement; both figure scripts check every map against segment_per_slide.csv.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts. Writes only inside --output; LSF jobs run the code copy in <output>/code.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Raw RNA FISH slides or their level-13 export<br>18 Olympus VS200 scans, FITC = Cyp2e1 and Cy3 = Cyp2f2; 17 analysed after the duplicate-scan exclusion. | `<vsi-dir>/*.vsi`<br>`<level13-dir>/*.ome.tif` | external<br>full run (--vsi or --level-dir) | External / runtime-supplied<br>On the DKFZ analysis share (imaging/dkfz/20261204_gdx_fish, 8.8 GB); not distributed. The export step needs bftools. |
| Section metadata and exclusions<br>Group, pump status and sex per mouse; channel order, exposures and pixel size per slide; the excluded 24 November CSB177_41 scan. | `data/RNA_FISH/gdx_csb177/csb177_fish_samples.csv`<br>`data/RNA_FISH/gdx_csb177/acquisition.tsv`<br>`data/RNA_FISH/gdx_csb177/excluded_scans.csv` | curated<br>all | Shipped in Git<br> |
| Saved segmentation<br>Label maps and per-section tables from a completed run; re-runs the statistics and figures without the images. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/segment_maps/`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/tables/segment_per_slide.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/tables/segment_tiles.csv` | 23<br>--from-segmentation | Shipped in Git<br> |
| Cyp2c38 hetKO slides and section metadata<br>12 Olympus VS200 scans (DAPI, FITC = Cyp2e1, Cy3 = Cyp2f2), 6 male wild type and 6 male hetKO; none excluded. | `<vsi-dir>/*.vsi`<br>`data/RNA_FISH/cyp2c38ko_csb327/csb327_fish_samples.csv`<br>`data/RNA_FISH/cyp2c38ko_csb327/acquisition.tsv`<br>`data/RNA_FISH/cyp2c38ko_csb327/excluded_scans.csv` | curated<br>--cohort=cyp2c38ko | Shipped in Git; also runtime/external paths<br>Slides on the DKFZ analysis share (imaging/dkfz/20261217_cyp2c38ko_fish, 2.5 GB); not distributed. |

| Output | Location | Mode |
| --- | --- | --- |
| Figure S13H and its source data | `<output>/panels/FigureS13H.pdf`<br>`<output>/source_data/Figure4B_{points,summary,fields}.csv` | all |
| Segmentation, tests and tile summaries | `<output>/tables/`<br>`<output>/segment_maps/`<br>`<output>/qc_segment/` | all |
| Rule comparison, overview and dot-plot figures | `<output>/figures/` | all |
| Published 9 December 2026 run | `results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/` | promoted copy |
| Figure S14E and the published 17 December 2026 hetKO run | `<output>/panels/FigureS14E.pdf`<br>`<output>/source_data/FigureS14E_{points,summary,fields}.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/cyp2c38ko_rna_fish/` | --cohort=cyp2c38ko |

**Command examples** (not executed by this documentation audit):

Checks inputs and the environment; writes nothing.

```sh
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --validate-only --vsi=/path/to/20261204_gdx_fish
```

Full run: level-13 export, one LSF segmentation job per slide (about 15 GB, 7 minutes each), statistics and figures.

```sh
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --vsi=/path/to/20261204_gdx_fish --scheduler=lsf --output=results/runs/workflow23_gdx_rna_fish_DATE
```

Re-runs the statistics, overview and Figure S13H from the published segmentation.

```sh
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --from-segmentation=results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish --output=results/runs/workflow23_figures_DATE
```

Full hetKO run: export, segmentation, tests and Figure S14E.

```sh
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --cohort=cyp2c38ko --vsi=/path/to/20261217_cyp2c38ko_fish --scheduler=lsf --output=results/runs/workflow23_hetko_rna_fish_DATE
```

**Important distinctions:**

- The segmentation is invariant to per-slide gain and offset, so lower Cyp2f2 expression in male GDX does not by itself shrink the periportal call.
- No positive control (synthetic periportal shrinkage) has been run; the local centring pulls the two-probe rule towards 50%.
- All female shams were scanned on a different day from the males; male GDX and male sham share scan days.
- Supersedes the six-core female and male RNA FISH panel formerly rendered by Workflow 19, and the intensity-dependent area and lobular-profile readouts archived in miscellaneous/older_code/gdx_rna_fish_superseded_20261209/.
- csb327 Cy3 exposure differs between genotypes; the result is unchanged after exposure normalisation (hetko_exposure_check.py). Never compare absolute intensity between sections.

**Code checked:** [scripts/workflows/23_gdx_rna_fish_zonation.sh](../scripts/workflows/23_gdx_rna_fish_zonation.sh), [scripts/reports/stage_archived_panels.py](../scripts/reports/stage_archived_panels.py), [scripts/core/gdx_rna_fish/export_level.sh](../scripts/core/gdx_rna_fish/export_level.sh), [scripts/core/gdx_rna_fish/fish_zone_segment.py](../scripts/core/gdx_rna_fish/fish_zone_segment.py), [scripts/core/gdx_rna_fish/fish_zone_segment_summary.py](../scripts/core/gdx_rna_fish/fish_zone_segment_summary.py), [scripts/core/gdx_rna_fish/fish_overview_figure.py](../scripts/core/gdx_rna_fish/fish_overview_figure.py), [scripts/core/gdx_rna_fish/gdx_zone_shares.py](../scripts/core/gdx_rna_fish/gdx_zone_shares.py), [scripts/core/gdx_rna_fish/stats_util.py](../scripts/core/gdx_rna_fish/stats_util.py), [scripts/core/gdx_rna_fish/environment.yml](../scripts/core/gdx_rna_fish/environment.yml), [scripts/core/gdx_rna_fish/hetko_zone_summary.py](../scripts/core/gdx_rna_fish/hetko_zone_summary.py), [scripts/core/gdx_rna_fish/hetko_exposure_check.py](../scripts/core/gdx_rna_fish/hetko_exposure_check.py), [scripts/core/gdx_rna_fish/hetko_quality_sheet.py](../scripts/core/gdx_rna_fish/hetko_quality_sheet.py), [scripts/core/gdx_rna_fish/hetko_full_sections.py](../scripts/core/gdx_rna_fish/hetko_full_sections.py).


## Workflow 24

**MALDI-MSI lipid zonation by sex — Executable; verified run 10 December 2026**

Test sex differences in lipid zonation by MALDI-MSI with same-section Cyp2f2 RNA FISH: Experiment 4 (3 mice per sex) for Figure 4H, S16D and Table S26 and one core per sex for Figure 4I-J, Experiment 2 (one section per sex) for S15B-C, their agreement for S16C, the on-tissue MS/MS of the four Figure 4 lipids for S15D, and the Cyp2f2-free (taurocholate-oriented Leiden) zoning check of Experiment 4 for S16A-B.

**Entry:** `scripts/workflows/24_maldi_msi.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S15B](../results/current_panels.md#figs15b), [Figure S15C](../results/current_panels.md#figs15c), [Figure S15D](../results/current_panels.md#figs15d), [Figure S16A](../results/current_panels.md#figs16a), [Figure S16B](../results/current_panels.md#figs16b), [Figure S16C](../results/current_panels.md#figs16c), [Figure S16D](../results/current_panels.md#figs16d), [Figure 4D](../results/current_panels.md#fig4d), [Figure 4E](../results/current_panels.md#fig4e), [Figure 4F](../results/current_panels.md#fig4f), [Figure 4G](../results/current_panels.md#fig4g), [Figure 4H](../results/current_panels.md#fig4h), [Figure 4J](../results/current_panels.md#fig4j), [Figure 4K](../results/current_panels.md#fig4k), [Table S26](../results/current_panels.md#tables26).

**Validation:** --validate-only recomputes the Experiment 4 per-sex and per-zone tests and stops if they differ from both notebooks (log2FC 1e-4, p within 0.05 on the log10 scale), checks the Experiment 2 log2FCs against the notebook bootstrap (0.01) and stops unless the text-rule counts are 54/50/55/42; writes nothing.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Experiment 4 per-mouse x zone means, notebook ion tables, annotations and MS/MS<br>Three female and three male tissue-microarray cores; the notebook tables supply the QC flags and are the reference the statistics are checked against. | `data/maldi_msi/expt4/samples.csv`<br>`data/maldi_msi/expt4/core_zone_means.csv`<br>`data/maldi_msi/expt4/notebook_results_fish.csv`<br>`data/maldi_msi/expt4/notebook_results_leiden.csv`<br>`data/maldi_msi/expt4/scils_annotations_readable.csv`<br>`data/maldi_msi/expt4/msms_identifications.csv`<br>`data/maldi_msi/expt4/pixels.csv.gz`<br>`data/maldi_msi/expt4/figure4ij_cores.npz`<br>`data/maldi_msi/expt4/msms_report/` | curated<br>all | Shipped in Git<br>Derived from the analysed AnnData in DO-0012/maldi_msi/Expt4_new/anndatas.zip by scripts/core/maldi_msi/derive_expt4_means.py; raw data to be deposited in MetaboLights. pixels.csv.gz (per-pixel zones, Leiden cluster and taurocholate) by scripts/core/maldi_msi/derive_expt4_pixels.py. figure4ij_cores.npz (cores 05 and 02 on one square each: Figure 4 lipids, zones and Cyp2e1/Cyp2f2 FISH at 3.75 um) by scripts/core/maldi_msi/derive_expt4_fig4ij.py from the analysed AnnData and the FISH image of record inside James_Expt4_update.tar. msms_report/ holds the 13 plot images of the MS/MS validation report, unchanged; no raw export of that acquisition exists. |
| Experiment 2 section x zone means, notebook ion table and per-pixel images<br>One female and one male whole section; the pixel table holds the registered Cyp2f2 FISH and the Figure 4 ions. | `data/maldi_msi/expt2/sections.csv`<br>`data/maldi_msi/expt2/section_zone_means.csv`<br>`data/maldi_msi/expt2/notebook_results.csv`<br>`data/maldi_msi/expt2/pixels.csv.gz` | curated<br>all | Shipped in Git<br>Derived from expt2_analysed_20260415.h5ad and the FISH TIFFs by derive_expt2_step1.py and derive_expt2_step2.py; FISH images to be deposited in the BioImage Archive. |

| Output | Location | Mode |
| --- | --- | --- |
| Panels | `<output>/panels/Figure4{H,I,J}.pdf`<br>`<output>/panels/FigureS15{A,B,C}.pdf`<br>`<output>/panels/maldi_{whole_section_zones,whole_section_ions,zoning_agreement}.pdf`<br>`<output>/panels/FigureS16{A,B,C,D}.pdf` | all |
| Tables and source data | `<output>/tables/TableS26_expt4_ion_statistics.csv`<br>`<output>/tables/TableS26_expt2_ion_statistics.csv`<br>`<output>/tables/msms_identifications_linked.csv`<br>`<output>/tables/category_counts.csv`<br>`<output>/tables/S16D_interaction_statistics.csv`<br>`<output>/tables/expt2_expt4_agreement.csv`<br>`<output>/tables/S16A_taurocholate_orientation.csv`<br>`<output>/tables/maldi_zoning_agreement_by_zone.csv`<br>`<output>/tables/S16B_fish_vs_leiden_summary.csv`<br>`<output>/tables/S16B_category_changes.csv`<br>`<output>/source_data/` | all |
| Published 10 December 2026 run | `results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/` | promoted copy |

**Command examples** (not executed by this documentation audit):

Recomputes and checks every statistic; writes nothing.

```sh
Rscript scripts/workflows/24_maldi_msi.R --validate-only
```

Statistics, tables, source data and panels in under a minute.

```sh
Rscript scripts/workflows/24_maldi_msi.R --output=results/runs/workflow24_maldi_DATE
```

**Important distinctions:**

- Experiment 4 leads Figure 4H because the mouse is its unit of replication and its sexes share one slide; Experiment 2 sex effects are confounded with slide.
- The sex x zone interaction test and the Experiment 4 text-rule categories are additions to the collaborator's notebooks.
- PI 36:2 is shown at m/z 861.55; the previous 3J image and the Experiment 4 notebook showcase list used the 862.55 isotope.
- S15B-C contrast is set per section (Experiment 2 sexes are on different slides). Figure 4I shares every scale between the sexes because the six Experiment 4 cores are on one slide, one MALDI run and one FISH scan.
- Figure 4I-J are drawn by scripts/core/maldi_msi/figure_4ij_expt4.py, which the workflow calls with the Python in MALDI_PY (default python3; numpy and matplotlib).

**Code checked:** [scripts/workflows/24_maldi_msi.R](../scripts/workflows/24_maldi_msi.R), [scripts/core/maldi_msi/maldi_msi_analysis.R](../scripts/core/maldi_msi/maldi_msi_analysis.R), [scripts/core/maldi_msi/derive_expt4_means.py](../scripts/core/maldi_msi/derive_expt4_means.py), [scripts/core/maldi_msi/derive_expt4_fig4ij.py](../scripts/core/maldi_msi/derive_expt4_fig4ij.py), [scripts/core/maldi_msi/figure_4ij_expt4.py](../scripts/core/maldi_msi/figure_4ij_expt4.py), [scripts/core/maldi_msi/derive_expt2_step1.py](../scripts/core/maldi_msi/derive_expt2_step1.py), [scripts/core/maldi_msi/derive_expt2_step2.py](../scripts/core/maldi_msi/derive_expt2_step2.py), [scripts/core/maldi_msi/zipseek_lib.py](../scripts/core/maldi_msi/zipseek_lib.py), [data/maldi_msi/README.md](../data/maldi_msi/README.md).


## Workflow 25

**GH/STAT5 public reanalysis — Executable; verified run 12 December 2026**

Test whether the FCG gonadal hepatocyte programme is relayed by GH/STAT5 against public Stat5a/b-knockout, GH-pulse and STAT5ca liver tables (reviewer letter R1.12, R2.2, R2.6).

**Entry:** `scripts/workflows/25_gh_stat5_public_reanalysis.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Manuscript references** — [Figure S6A](../results/current_panels.md#figs6a), [Figure S6B](../results/current_panels.md#figs6b), [Figure S6C](../results/current_panels.md#figs6c), [Figure S6D](../results/current_panels.md#figs6d), [Table S32](../results/current_panels.md#tables32).

**Supporting role** — Reviewer-letter reanalysis of public GH/STAT5 perturbations (Stat5a/b knockout, GH pulse, STAT5ca) against the FCG hepatocyte gonadal contrast. Produces Figure S6A–D and Table S32; outputs are in the section 02 gh_stat5_public_reanalysis folder. See [section 02](../results/current_panels.md#section-02).

**Validation:** --validate-only verifies the four GEO workbooks against the manifest, checks contrast orientation from marker genes, recomputes every statistic and stops unless each value the reviewer letter cites reproduces at the quoted precision (plus Elovl3/Cers6 and the 18-35 chromosomal gene counts); writes nothing.

**Writes / overwrite behavior:** --fetch writes only missing files under data/RNA/public_gh_stat5/. --output refuses an existing directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG hepatocyte pseudobulk contrasts<br>Testes vs Ovaries for every test; the other five contrasts for the gonadal-versus-chromosomal attenuation comparison. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| Public GEO differential-expression workbooks (GSE103885, GSE93381, GSE93379, GSE196015)<br>Waxman-laboratory edgeR tables: hepatocyte Stat5a/b knockout, GH pulse in two library preparations and AAV8 STAT5ca. | `data/RNA/public_gh_stat5/`<br>`docs/provenance/gh_stat5_public_tables.csv` | external<br>all | Mixed: some files are local-only<br>Public GEO supplementary files, not shipped; --fetch downloads them and every run verifies bytes and SHA-256 against the manifest. |

| Output | Location | Mode |
| --- | --- | --- |
| Statistics and tables | `<output>/tables/gh_stat5_statistics.csv`<br>`<output>/tables/gh_stat5_cited_values.csv`<br>`<output>/tables/fcg_vs_gh_stat5_genes.csv`<br>`<output>/tables/gonadal_vs_chromosomal_attenuation.csv`<br>`<output>/tables/` | --output |
| Published 12 December 2026 run | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/` | promoted copy |

**Command examples** (not executed by this documentation audit):

Downloads the four public workbooks (31 MB) and verifies them.

```sh
Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R --fetch
```

Recomputes and checks every cited statistic; writes nothing.

```sh
Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R --validate-only
```

Writes the statistics and tables in under 10 seconds.

```sh
Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R --output=results/runs/workflow25_gh_stat5_DATE
```

**Important distinctions:**

- Port of tier1_gh_relay.py, tier1b_gh_specificity.py and the 5 December 2026 selection and expression-matching diagnostics behind the letter.
- The 88.9% agreement and rho 0.856 select on the FCG effect above 1 SD, not on intact-liver |log2FC| > 1 (85.3%, rho 0.714): the FCG column is a difference of mean per-gene z-scores, not a log2 fold change.
- Expression-matched GH-pulse OR is 1.50 by Mantel-Haenszel, the reported value since 1 January 2027, and 1.74 as a geometric mean of decile ORs (sensitivity).
- Panel-level enzyme enrichment (letter p = 0.109) is computed by Workflow 26 from this workflow's gene table; the Tier 2 GTEx and ST000915 analyses are not cited and not ported.

**Code checked:** [scripts/workflows/25_gh_stat5_public_reanalysis.R](../scripts/workflows/25_gh_stat5_public_reanalysis.R), [docs/provenance/gh_stat5_public_tables.csv](../docs/provenance/gh_stat5_public_tables.csv).


## Workflow 26

**Chain-length and saturation enzyme panel — Executable; verified run 12 December 2026**

Score the 97-enzyme acyl-chain panel for hepatocyte gonadal sex bias, male-gonadectomy reversal and cell-type expression on limma-voom fits of raw-count pseudobulks (Figures old 2E and S7A, panel component of Table S15). Two further scripts test and draw the eight enzyme classes of the expanded panel in hepatocyte RNA and in the TMT liver proteome (Figure 2F).

**Entry:** `scripts/workflows/26_enzyme_panel.R`; `scripts/reports/figure_2_enzyme_class_tests.R`; `scripts/reports/figure_2_class_panel.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Manuscript references** — [Figure 2F](../results/current_panels.md#fig2f), [Figure S7B](../results/current_panels.md#figs7b), [Figure S17F](../results/current_panels.md#figs17f), [Figure S7E](../results/current_panels.md#figs7e), [Figure S7F](../results/current_panels.md#figs7f), [Figure S7G](../results/current_panels.md#figs7g), [Table S15](../results/current_panels.md#tables15).

**Validation:** --validate-only fits FCG and GDX hepatocytes with voom and stops unless every cited panel value reproduces (97/89/26, 29.2% and 29.0%, OR 1.01, per-step counts, elongation OR 2.45, r = -0.86 with p = 1.9e-8, 53 of 89 highest in hepatocytes, Cers6 in immune cells, GH p = 0.109), membership and calls match the as-run panel and voom t stays within 0.11 of it; writes nothing.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Enzyme list and figure-script Table S15 reference<br>97 genes in five groups and the independent handoff used to verify all expression and gonadectomy rows at reported precision. | `data/RNA/enzyme_panel/enzyme_panel_97_list.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/figure_script_source_data/TableS15_enzyme_panel_figure_s10.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Counts-only FCG and GDX cell-type pseudobulks<br>Raw counts for edgeR filterByExpr, TMM and voom: FCG 43 mice x 5 cell types; GDX 22 vehicle mice x 5 cell types. | `data/RNA/cell_type_counts/fcg_cell_types/`<br>`data/RNA/cell_type_counts/gdx_cell_types/` | curated<br>all | Shipped in Git<br>Tracked; exported from local fcg_sci/fcg_pseudobulks.rds and gdx_sci/gdx_pseudobulks.rds by scripts/maintenance/export_cell_type_counts.R with an exact round trip. |
| Workflow 02 hepatocyte fit<br>Scaled-expression t and FDR reported beside the voom fit; the letter quotes these t-values. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData` | 02<br>all | Shipped in Git<br>Tracked. |
| Workflow 25 gene table<br>GH-pulse responsiveness for the panel-level GH test. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/fcg_vs_gh_stat5_genes.csv` | 25<br>all | Shipped in Git<br>Tracked. |
| TMT liver proteome and its saved contrast<br>Protein sex t of every enzyme of Figure 2F, and the abundances the class tests rotate. | `data/proteomics/wt_liver_proteomics.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv` | 02<br>figure_2_enzyme_class_tests.R | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| Table S15 panel component, statistics and checks | `<output>/tables/TableS15_enzyme_panel.csv`<br>`<output>/tables/enzyme_panel_statistics.csv`<br>`<output>/tables/enzyme_panel_cited_values.csv` | --output |
| Figures old 2E and S7A panels and source data | `<output>/panels/enzyme_{sex_bias_by_group,gonadectomy_reversal,hepatocyte_expression}.pdf`<br>`<output>/source_data/enzyme_{sex_bias_by_group,gonadectomy_reversal,hepatocyte_expression}.csv`<br>`<output>/source_data/enzyme_sex_bias_by_group_background.csv`<br>`<output>/source_data/enzyme_sex_bias_by_group_counts.csv`<br>`<output>/source_data/enzyme_hepatocyte_expression_highest_cell_type.csv` | --output |
| Published 12 December 2026 run | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/` | promoted copy |
| Figure 2F and the values and tests behind it | `results/figure_panels/Figure2/Figure2F.pdf`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/Figure2F_enzyme_class_points.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/Figure2F_enzyme_class_tests.csv` | figure_2_enzyme_class_tests.R, then figure_2_class_panel.R |

**Command examples** (not executed by this documentation audit):

Rechecks the counts exports against the local source objects (needs FCGL_ROOT).

```sh
Rscript scripts/maintenance/export_cell_type_counts.R --validate-only
```

Recomputes and checks every cited value; writes nothing.

```sh
Rscript scripts/workflows/26_enzyme_panel.R --validate-only
```

Tables, source data and plain panels in under 10 seconds.

```sh
Rscript scripts/workflows/26_enzyme_panel.R --output=results/runs/workflow26_enzyme_panel_DATE
```

Refits the RNA t, checks it against the saved enzyme panel, and writes the points and the roast and camera tests of Figure 2F; about a minute.

```sh
Rscript scripts/reports/figure_2_enzyme_class_tests.R --output=results/runs/figure2_panels
```

Draws Figure 2F from the committed points.

```sh
Rscript scripts/reports/figure_2_class_panel.R --output=results/runs/figure2_panels
```

**Important distinctions:**

- The letter quotes Workflow 02 scaled-fit t-values for named enzymes while the manuscript's calls and old Figure 2E use voom; Elovl5 and Hacd3 are significant only on voom.
- The elongation-cycle OR 2.45 in the letter is against all other expressed genes, not the rest of the panel (2.91, p = 0.105).
- Workflow 26 produces the S9 canon and the Table S15 expression component. Workflow 07 produces the knockdown component.

**Code checked:** [scripts/workflows/26_enzyme_panel.R](../scripts/workflows/26_enzyme_panel.R), [scripts/config/plotting_themes.R](../scripts/config/plotting_themes.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/core/cell_type_counts.R](../scripts/core/cell_type_counts.R), [scripts/maintenance/export_cell_type_counts.R](../scripts/maintenance/export_cell_type_counts.R), [data/RNA/enzyme_panel/enzyme_panel_97_list.csv](../data/RNA/enzyme_panel/enzyme_panel_97_list.csv), [scripts/reports/figure_2_enzyme_class_tests.R](../scripts/reports/figure_2_enzyme_class_tests.R), [scripts/reports/figure_2_class_panel.R](../scripts/reports/figure_2_class_panel.R), [scripts/reports/saved_panels_networks.R](../scripts/reports/saved_panels_networks.R).


## Workflow 27

**Gonadectomy reversal — Executable; verified run 12 December 2026**

Quantify how male gonadectomy reverses the hepatocyte gonadal sex programme at the level of genes, GO modules and inferred TF activity (manuscript Results section 2; reviewer letter, gonadal-relay paragraph).

**Entry:** `scripts/workflows/27_gonadectomy_reversal.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Supporting role** — Male-gonadectomy reversal of the hepatocyte sex programme: 85.0% opposite-sign genes, GO-module and TF-activity correlations cited in Results section 2 and the reviewer letter. The GO-module summary in the text does not reproduce; see the Workflow 27 plan. See [section 02](../results/current_panels.md#section-02).

**Validation:** --validate-only stops unless the cited 85.0% (3,486/4,103), TF r = -0.65 over 367 TFs, CAR/PPARa/DBP sex scores and FDRs, and Cux2/Bcl6 gene t-values reproduce, and the GO-module summary equals its regression values; writes nothing.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Workflow 02 hepatocyte sex fit<br>Sex t and FDR; 4,103 sex-biased genes. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData` | 02<br>all | Shipped in Git<br>Tracked. |
| Workflow 02 gonadectomy fits<br>Male and female gonadectomy t and FDR. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/gdxrh/gdhxr_groups_ttop_list.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/gdxrh/gdhxr_groups_tval_df.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| GO sets and TF regulons<br>Module definitions and ULM regulons. | `support/m5.all.v2023.2.Mm.symbols.gmt`<br>`support/TF_regulons.RData` | curated<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Gene, module and TF reversal tables | `<output>/tables/sex_biased_genes_gonadectomy.csv`<br>`<output>/tables/go_module_reversal.csv`<br>`<output>/tables/tf_activity_reversal.csv`<br>`<output>/tables/gonadectomy_reversal_statistics.csv`<br>`<output>/tables/gonadectomy_reversal_cited_values.csv` | --output |
| Published 12 December 2026 run | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/` | promoted copy |

**Command examples** (not executed by this documentation audit):

Recomputes and checks; writes nothing (about 25 s).

```sh
Rscript scripts/workflows/27_gonadectomy_reversal.R --validate-only
```

Writes the tables.

```sh
Rscript scripts/workflows/27_gonadectomy_reversal.R --output=results/runs/workflow27_gonadectomy_reversal_DATE
```

**Important distinctions:**

- The GO-module figures in the documents (2,391 modules, median r -0.78, 12 above -0.4) do not reproduce; GOBP with at least 15 sex-biased genes gives 1,855 modules, median -0.769, 8 above -0.4.
- DBP: male-gonadectomy score +3.38, FDR 0.038.

**Code checked:** [scripts/workflows/27_gonadectomy_reversal.R](../scripts/workflows/27_gonadectomy_reversal.R), [scripts/core/enrichment_analysis.R](../scripts/core/enrichment_analysis.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R).


## Workflow 28

**Sex-label permutation null for sex-polarised zonation — Executable; verified run 12 December 2026**

Reproduce the 173 sex-polarised zonation genes (|interaction t| > 4.4, |t| < 1 in the opposite group) and estimate their empirical FDR by permuting gonadal type between mice (manuscript Results section 5, Figure S17B).

**Entry:** `scripts/workflows/28_zonation_sex_permutation.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Manuscript references** — [Figure S17B](../results/current_panels.md#figs17b).

**Validation:** --validate-only refits the observed model and stops unless 173 genes (93 TPC, 39 TPP, 17 OPC, 24 OPP) reproduce; writes nothing (about 1 min).

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Current FCG compatibility CSV pair<br>43 mice x 2 zones; the Workflow 05 input pair. | `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`data/RNA/zonation/current/fcg/meta_data_df_zonation.csv`<br>`registry:current_fcg_zonation_csv → data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`registry:current_fcg_zonation_metadata → data/RNA/zonation/current/fcg/meta_data_df_zonation.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Observed selection and permutation null | `<output>/tables/observed_selected_genes.csv`<br>`<output>/tables/permutation_counts.csv`<br>`<output>/tables/permutation_summary.csv`<br>`<output>/tables/settings.csv`<br>`<output>/input_provenance.csv`<br>`<output>/session_info.txt` | --output |
| Published 12 December 2026 run | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/zonation_sex_permutation/` | promoted copy |

**Command examples** (not executed by this documentation audit):

Checks the observed selection; writes nothing.

```sh
Rscript scripts/workflows/28_zonation_sex_permutation.R --validate-only
```

Writes the null (about 70 min single-threaded).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript scripts/workflows/28_zonation_sex_permutation.R --output=results/runs/workflow28_zonation_permutation_DATE --permutations=200
```

**Important distinctions:**

- 200 permutations: null mean 0.42 genes (median 0, maximum 4); empirical FDR 0.24%; no permutation reached 173 (p = 0.005, the floor for 200 permutations). Supports the manuscript's '< 1%'.
- The threshold is fixed at 4.4, not re-optimised per permutation.

**Code checked:** [scripts/workflows/28_zonation_sex_permutation.R](../scripts/workflows/28_zonation_sex_permutation.R).


## Workflow 29

**Zonation score rebuilt without sex-biased markers — Executable; verified run 12 December 2026**

Rescore every FCG hepatocyte nucleus with zonation marker sets that exclude sex-biased markers and repeat the Figure S14G / Table S22 composition tests (reviewer response: 22 non-sex-biased markers, 19 after the detection filter; 0.43 vs 0.39, p = 0.32; 0.53 vs 0.52, p = 0.91).

**Entry:** `scripts/workflows/29_zonation_sex_neutral_markers.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S14D](../results/current_panels.md#figs14d), [Figure S14G](../results/current_panels.md#figs14g).

**Validation:** --validate-only checks the tracked inputs and reports whether the local object is present; writes nothing.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Curated zonation markers<br>35 pericentral/periportal candidate markers. | `data/RNA/zonation/current/Zonation_Genes.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 02 hepatocyte sex effects<br>Testes vs Ovaries hepatocyte FDR decides which markers are sex-biased. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Scored FCG hepatocyte nuclei<br>280,620 hepatocyte nuclei, 43 mice; the published score, the marker counts and the within-nucleus marker ranks. | `data/cohorts/fcg/zonation_score_per_nucleus.csv.gz`<br>`data/cohorts/fcg/zonation_marker_counts_per_nucleus.csv.gz`<br>`data/cohorts/fcg/zonation_marker_ranks_per_nucleus.csv.gz` | 00b<br>--output | Shipped in Git<br>Tracked. |
| Sorted 2n/4n hepatocyte nuclei<br>115,800 hepatocyte nuclei of eight animals with their zonal call, the per-animal table of the depth-matched and within-fraction scorings, and the Glul counts. | `data/cohorts/ploidy_sorted/zonation_score_per_nucleus.csv.gz`<br>`data/cohorts/ploidy_sorted/per_mouse_zonation.csv`<br>`data/cohorts/ploidy_sorted/glul_counts_per_nucleus.csv.gz` | 00g<br>--nuclear-ploidy | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Unsorted hepatocyte nuclei of the chronic Western diet cohort<br>The published zonal calls of the 14 standard-diet mice, eight of which were sorted. | `data/cohorts/cf453/reprocessed/zonation_score_per_nucleus.csv.gz` | external<br>--nuclear-ploidy | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Factorial test of Figure S14G<br>The gonadal difference that ploidy composition would have to explain. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_chromosomal_sex/tables/chromosomal_sex_tests.csv` | 29<br>--nuclear-ploidy | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Marker sets, rescoring summary and per-mouse composition | `<output>/tables/marker_sets.csv`<br>`<output>/tables/rescore_summary.csv`<br>`<output>/tables/per_mouse_composition.csv`<br>`<output>/tables/published_score_rebuild_audit.csv`<br>`<output>/input_provenance.csv`<br>`<output>/session_info.txt` | --output |
| Published 12 December 2026 run | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/` | promoted copy |
| Nuclear ploidy tests and Figure S14D | `<output>/tables/nuclear_ploidy_per_mouse.csv`<br>`<output>/tables/nuclear_ploidy_tests.csv`<br>`<output>/tables/nuclear_ploidy_by_depth.csv`<br>`<output>/tables/nuclear_ploidy_composition_needed.csv`<br>`<output>/tables/nuclear_ploidy_glul.csv`<br>`<output>/tables/nuclear_ploidy_glul_per_mouse.csv`<br>`<output>/panels/FigureS14D.pdf`<br>`<output>/input_provenance.csv`<br>`<output>/session_info.txt` | --nuclear-ploidy --output |
| Published 25 December 2026 ploidy run | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_nuclear_ploidy/` | promoted copy |

**Command examples** (not executed by this documentation audit):

Checks inputs; writes nothing.

```sh
Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --validate-only
```

Rescores all nuclei (about 20 min, about 40 GB RAM).

```sh
FCGL_ROOT=/path/to/local/data Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --output=results/runs/workflow29_zonation_sex_neutral_DATE
```

Tests the pericentral, periportal and unassigned shares against nuclear ploidy and draws Figure S14D; seconds, tracked inputs only.

```sh
Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --nuclear-ploidy --output=results/runs/workflow29_nuclear_ploidy_DATE
```

**Important distinctions:**

- The rebuilt published score matches the stored per-nucleus score exactly.
- Sex-neutral markers (6 PC / 13 PP): pericentral fraction 0.428 vs 0.389 of all nuclei, p = 0.32; 0.531 vs 0.520 of assigned nuclei, p = 0.91.
- Sorted nuclei: among zone-assigned nuclei, 4n nuclei are pericentral more often than 2n nuclei in all eight animals (65.1% against 45.7%, paired p = 0.0036; clear in males, smaller in females), the opposite of what a female excess from counting binucleated hepatocytes twice requires.

**Code checked:** [scripts/workflows/29_zonation_sex_neutral_markers.R](../scripts/workflows/29_zonation_sex_neutral_markers.R).


## Workflow 30

**Table S30: cohorts, datasets and panels; panel to dataset, strain, platform and sample-number map — Executable; verified run 26 December 2026**

List every cohort of the study with the datasets generated from it and the panels drawn from each dataset, and map every main and supplementary panel and table to its dataset, strain, platform, unit, n per group, total n and exclusions, counting each n from the tracked file the panel uses.

**Entry:** `scripts/workflows/30_table_s30.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Table S30](../results/current_panels.md#tables30).

**Validation:** Stops if any input is missing, if the panel list differs from the figures in docs/manuscript_index.json, if the table count differs, or if the two XO ion-mode rosters disagree. For part (a) it also stops if a comparison key has no dataset, if a dataset names no known cohort or a cohort has no dataset, if a panel sits under no dataset or a dataset has no panel, if a lipidomics experiment of data/metabolomics/manifest.csv is neither a dataset nor named as unused, if an animal of a dataset's sample sheet is not on its cohort's roster, or if a comparison's strain differs from its cohort's. Records the SHA-256 of every input.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data, docs or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Tracked rosters, sample sheets, data headers and the manuscript index<br>Sample counts, groups and exclusions for the panels that use them. | `data/RNA/meta_data_df.csv`<br>`data/RNA/meta_data_df_gdxhr.csv`<br>`data/RNA/primary_hepatocytes/20250319transfections/metadata.csv`<br>`data/RNA/primary_hepatocytes/20250325transfections/metadata.csv`<br>`data/RNA/primary_hepatocytes/20250423transfections/metadata.csv`<br>`data/RNA/primary_hepatocytes/salmon/coldata_JC_20261024.csv`<br>`data/RNA/primary_hepatocytes/salmon/coldata_JC_20261113.csv`<br>`data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv`<br>`data/RNA/zonation/current/fcg/meta_data_df_zonation.csv`<br>`data/Suppl_Table_1_OverviewData.xlsx`<br>`data/cohorts/cf453/Mouse_phenotypes.csv`<br>`data/cohorts/fcg/sci_metadata.csv`<br>`data/cohorts/gdx/sci_metadata.csv`<br>`data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv`<br>`data/cohorts/p14/sex_assignment.csv`<br>`data/cohorts/ploidy_sorted/sex_assignment.csv`<br>`data/external/GSE210077/human_rahman_fitted_donors.csv`<br>`data/metabolomics/xx_vs_xo_20260619/raw/neg/Normalized_TIC/Normalized-TIC_curated.txt`<br>`data/metabolomics/xx_vs_xo_20260619/raw/pos/Normalized_TIC/Normalized-TIC_curated.txt`<br>`data/maldi_msi/expt2/derived/expt2_analysed_extra_plot_var_20260518-1.csv`<br>`data/maldi_msi/expt2/sections.csv`<br>`data/maldi_msi/expt4/msms_identifications.csv`<br>`data/maldi_msi/expt4/samples.csv`<br>`data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`<br>`data/metabolomics/enzyme_kd_csb336_exp4_20261119/raw/samples_csb336.csv`<br>`data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv`<br>`data/metabolomics/lipidomics_20250423transfections.csv`<br>`data/metabolomics/lipidomics_gdxhr.csv`<br>`data/metabolomics/pnpla3ko_liver_20250424/raw/samples.csv`<br>`data/metabolomics/sorted_hepatocytes_metab_exp1_20261103/raw/neg/Normalized_TIC/Normalized-TIC_curated_TIC.txt`<br>`data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv`<br>`data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv`<br>`data/proteomics/wt_liver_proteomics.csv`<br>`docs/manuscript_index.json`<br>`docs/provenance/gh_stat5_public_tables.csv`<br>`support/human_gse210077_donors.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 49 lipidomics registry, sample sheets and FCG sample rows<br>Which lipidomics experiment each dataset of part (a) is, and the samples and animals in it. | `data/metabolomics/cf453_liver_diet_20260617/cf453_liver_diet_20260617_samples.csv`<br>`data/metabolomics/cyp2c38ko_liver_20260609/cyp2c38ko_liver_20260609_samples.csv`<br>`data/metabolomics/enzyme_kd_csb334_exp2_20261111/enzyme_kd_csb334_exp2_20261111_samples.csv`<br>`data/metabolomics/enzyme_kd_csb336_exp4_20261119/enzyme_kd_csb336_exp4_20261119_samples.csv`<br>`data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`<br>`data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_samples.csv`<br>`data/metabolomics/gdx_hormone_csb177/gdx_hormone_csb177_samples.csv`<br>`data/metabolomics/lipid_treatment_csb335_exp3_20261113/lipid_treatment_csb335_exp3_20261113_samples.csv`<br>`data/metabolomics/manifest.csv`<br>`data/metabolomics/pnpla3ko_liver_20250424/pnpla3ko_liver_20250424_samples.csv`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106/sorted_hepatocytes_exp1_20261106_samples.csv`<br>`data/metabolomics/transfections_hepatocytes_20250319/transfections_hepatocytes_20250319_samples.csv`<br>`data/metabolomics/transfections_hepatocytes_20250325/transfections_hepatocytes_20250325_samples.csv`<br>`data/metabolomics/transfections_hepatocytes_20250423/transfections_hepatocytes_20250423_samples.csv`<br>`data/metabolomics/xx_vs_xo_20260619/xx_vs_xo_20260619_samples.csv` | 49<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Hormone-cohort pseudobulk profiles<br>Sample counts, groups and exclusions for the panels that use them. | `data/RNA/cell_type_counts/gdx_hormone_cell_types/profiles.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_zonation/profiles.csv` | 00c<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 10 Xenium sex-by-core check<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/checks/sex_by_core_xist.csv` | 10<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Cyp2c38 hetKO protein-lipid pairing manifest<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/protein_lipid_pairing/sample_pairing_manifest.csv` | 07b<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 19 Table S19 and sorted-hepatocyte statistics<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data/FigureS15E_sorted_lipid_zonation_stats.csv` | 19<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 23 FISH per-section tables<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/cyp2c38ko_rna_fish/tables/segment_per_slide.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/tables/segment_per_slide.csv` | 23<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 24 MALDI ion and matching summaries<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/source_data/Figure4H_points.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/source_data/FigureS16C_summary.csv` | 24<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 14 CF453 roster<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/tables/metadata.csv` | 14<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 29 sorted-nuclei composition per mouse<br>Sample counts, groups and exclusions for the panels that use them. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_nuclear_ploidy/tables/nuclear_ploidy_per_mouse.csv` | 29<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 26 enzyme panel source data<br>Number of enzymes named in the descriptions of Figures S7A and S17F. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/enzyme_sex_bias_by_group.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/enzyme_gonadectomy_reversal.csv` | 26<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Table S30 and its companions | `<output>/TableS30_cohort_dataset_panels.csv`<br>`<output>/TableS30.csv`<br>`<output>/TableS30_cohorts.csv`<br>`<output>/TableS30_discrepancies.csv`<br>`<output>/TableS30_inputs.csv` | --output |
| Published 26 December 2026 run | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_cohort_dataset_panels.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_cohorts.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_discrepancies.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_inputs.csv` | promoted copy |

**Command examples** (not executed by this documentation audit):

Writes the five CSV files in a few seconds (standard library only).

```sh
python3 -I scripts/workflows/30_table_s30.py --output=results/runs/workflow30_table_s30
```

**Important distinctions:**

- --manuscript=TXT prints whether each quoted legend or Methods phrase in TableS30_discrepancies.csv occurs in a plain-text manuscript export; nothing from the manuscript is written.

**Code checked:** [scripts/workflows/30_table_s30.py](../scripts/workflows/30_table_s30.py).


## Workflow 31

**FCG lipid matrix rebuilt from the facility export — Executable; verified run 13 December 2026**

Rebuild the pre-deduplication 1,254-species FCG liver lipid matrix (superseded by the 1,069-lipid matrix; data/metabolomics/Lipid_data_file_JPC_cleaned.csv) from the facility's curated, mTIC-normalised, mode-merged MS-DIAL export by dropping 18 non-analysed ontologies and renaming features, and check it against the tracked matrix cell by cell.

**Entry:** `scripts/workflows/31_fcg_lipid_matrix.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01)

**Manuscript references** — [Table S1](../results/current_panels.md#tables1).

**Validation:** Stops if the export repeats a lipid name, if two kept features share a name, if the rebuilt and tracked name sets differ, or if more than one cell differs beyond the two files' rounding (3 significant figures; 10 decimal places).

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data, docs or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG lipidomics facility export and the tracked analysis matrix<br>The export is rebuilt into the matrix; the matrix is the comparison target. | `data/metabolomics/Normalized-mTIC_curated_pos-and-neg-mode.csv`<br>`data/metabolomics/Lipid_data_file_JPC_cleaned.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 49 FCG table<br>With --from-dedup, the source of the 1,069-lipid matrix every FCG analysis reads. | `data/metabolomics/fcg_liver_csb126_merged.csv` | 49<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Rebuilt matrix, feature ledger and agreement check | `<output>/fcg_lipid_matrix_rebuilt.csv`<br>`<output>/fcg_lipid_feature_ledger.csv`<br>`<output>/fcg_lipid_matrix_check.csv`<br>`<output>/fcg_lipid_matrix_summary.csv`<br>`<output>/input_sha256.csv` | --output |
| Published 13 December 2026 run (rebuilt matrix omitted: it equals the tracked matrix to rounding) | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipid_matrix_provenance/fcg_lipid_feature_ledger.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipid_matrix_provenance/fcg_lipid_matrix_check.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipid_matrix_provenance/fcg_lipid_matrix_summary.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipid_matrix_provenance/input_sha256.csv` | promoted copy |
| FCG analysis matrix, 1,069 lipids | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | --from-dedup --promote |

**Command examples** (not executed by this documentation audit):

Writes five CSV files in seconds (standard library only).

```sh
python3 -I scripts/workflows/31_fcg_lipid_matrix.py --output=results/runs/workflow31_fcg_lipid_matrix
```

Writes the deduplicated matrix and its ledger; --promote also updates data/metabolomics.

```sh
python3 -I scripts/workflows/31_fcg_lipid_matrix.py --from-dedup --output=results/runs/workflow31_dedup
```

**Important distinctions:**

- TIC normalisation, the merge of negative- and positive-mode alignments and the one-ion-per-lipid curation were done by the lipidomics facility before export; the per-mode raw alignments were not delivered, so those steps are documented, not rerun.

**Code checked:** [scripts/workflows/31_fcg_lipid_matrix.py](../scripts/workflows/31_fcg_lipid_matrix.py).


## Workflow 32

**Derived manuscript statistics from saved results — Executable; verified run 13 December 2026**

Compute statistics the manuscript or response letter quotes that follow from other workflows' tracked outputs (tests, intervals and counts that no producer writes), each with the claim it backs and its source file.

**Entry:** `scripts/workflows/32_derived_statistics.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S20C](../results/current_panels.md#figs20c), [Figure 5A](../results/current_panels.md#fig5a).

**Validation:** Stops if an input is missing. Records the SHA-256 of every input and of the script.

**Writes / overwrite behavior:** Refuses a non-empty output directory and any path under results/current, results/figure_panels, data, scripts or docs.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| t_table_zonation.csv<br>Male and female zonation t-statistics (Figure 5A correlation). | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv` | 05<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| TableS14_concordance_summary.csv<br>Human-mouse gonadal Spearman rho by donor age group. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS14_concordance_summary.csv` | 19<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| human_rahman_fitted_donors.csv<br>Donors fitted in each age group (Fisher z n). | `data/external/GSE210077/human_rahman_fitted_donors.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| anchor_persistence_summary.csv<br>Figure S20C retained selections. | `results/current/06_western_diet_and_gene_lipid_circuitry/anchor_persistence/tables/anchor_persistence_summary.csv` | 6BE_revised<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| lipid_results.csv<br>Per-lipid diet, sex and interaction contrasts. | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 15<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| class_summary.csv<br>Old Figure 6L class bootstrap intervals. | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/tables/class_summary.csv` | 16<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Primary hepatocyte Salmon counts (CSB334, CSB335, CSB336)<br>Receptor and TF expression in primary hepatocytes (letter, Reviewer 1 point 2). | `data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv`<br>`data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb335.tsv`<br>`data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| FCG cell-type pseudobulk counts<br>Lyso-PS receptor expression in hepatic immune cells and hepatocytes. | `data/RNA/cell_type_counts/fcg_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/fcg_cell_types/profiles.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| P14 sex assignment and nucleus counts<br>P14 cohort size and nuclei (Methods). | `data/cohorts/p14/sex_assignment.csv` | 00f<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Derived statistics | `<output>/derived_statistics.csv`<br>`<output>/input_sha256.csv` | --output |
| Published 13 December 2026 run | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/derived_statistics/derived_statistics.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/derived_statistics/input_sha256.csv` | promoted copy |

**Command examples** (not executed by this documentation audit):

Writes derived_statistics.csv in seconds (base R and edgeR).

```sh
Rscript scripts/workflows/32_derived_statistics.R --output=results/runs/workflow32_derived_statistics
```

**Code checked:** [scripts/workflows/32_derived_statistics.R](../scripts/workflows/32_derived_statistics.R).


## Workflow 05b

**WP2 zonation/diet phase — Archived phase wrapper of Workflow 12; historical scientific definition.**

Compatibility phase of complete workflow

**Entry:** `miscellaneous/older_code/retired_20261231/workflows/05b_wdsd_network_comparison.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Archived two-marker diet comparisons with their original inputs. Revised Figure 6 uses the standalone CF453 models. See [section 05](../results/current_panels.md#section-05).

**Validation:** Observed intake/reference checks only; no savedWP2analysis or resampling.

**Writes / overwrite behavior:** Standalone phase rejects any existing root contents.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CF453 whole-hepatocyte pseudobulk transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`registry:wdsd_hepatocytes_transport → data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| CF453 lipid measurements<br>required | `data/metabolomics/cf453_liver_diet_20260617_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original CF453 zone transport<br>required | `data/RNA/pseudobulk_csv/historical_wdsd_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/historical_wdsd_zonation/*.csv`<br>`registry:historical_wdsd_zonation_transport → data/RNA/pseudobulk_csv/historical_wdsd_zonation/manifest.json` | frozen<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original FCG zone matrices<br>required | `miscellaneous/older_inputs/two_marker_zonation/RNA/scaled_RNA_zonation.csv`<br>`miscellaneous/older_inputs/two_marker_zonation/RNA/meta_data_df_zonation.csv`<br>`registry:historical_fcg_zonation_csv → miscellaneous/older_inputs/two_marker_zonation/RNA/scaled_RNA_zonation.csv`<br>`registry:historical_fcg_zonation_metadata → miscellaneous/older_inputs/two_marker_zonation/RNA/meta_data_df_zonation.csv` | frozen<br>all | Local-only; restore or regenerate<br>Retained local archive; payloads excluded from ordinary Git; restore through migration/recovery ledger |
| Four frozen Figure5 context references<br>required | `miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_portal_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_portal_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_portal_full_ATT.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_central_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_central_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_testes_central_full_ATT.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_Ovaries_portal_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_Ovaries_portal_full_ATT.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_ova_central_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_ova_central_full_SIF.csv`<br>`miscellaneous/older_results/zonation_two_marker/networks/cormat_ova_central_full_ATT.csv`<br>`registry:historical_fcg05 → miscellaneous/older_results/zonation_two_marker` | frozen<br>all | Local-only; restore or regenerate<br>Retained local archive; numerical payloads mostly ignored; restore original selected SIF/full-SIF/full-ATT, not current expanded-marker networks |
| Original lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original FCG group/PCA roster<br>required | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | 02<br>all | Shipped in Git<br>Shipped current artifact or source input |

| Output | Location | Mode |
| --- | --- | --- |
| Zonation/diet phase | `miscellaneous/comparisons/wdsd_network_comparison/`<br>`registry:historical_wf12 → miscellaneous/comparisons/wdsd_network_comparison` | full |

**Command examples** (not executed by this documentation audit):

Phase-specific validation as documented

```sh
Rscript miscellaneous/older_code/retired_20261231/workflows/05b_wdsd_network_comparison.R --validate-only
```

**Important distinctions:**

- Only bootstraps/paired-bootstraps/seed/output/validate-only; no permutations or report-only option.

**Code checked:** [scripts/core/wp2_workflow.R](../scripts/core/wp2_workflow.R).


## Workflow 05c

**WP2 pooled/annotation phase — Archived phase wrapper of Workflow 12; historical scientific definition.**

Compatibility phase of complete workflow

**Entry:** `miscellaneous/older_code/retired_20261231/workflows/05c_wdsd_lipid_overlap_and_pooled_network.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Archived two-marker diet comparisons with their original inputs. Revised Figure 6 uses the standalone CF453 models. See [section 05](../results/current_panels.md#section-05).

**Validation:** Observed intake/pooledreference/mapping checks only; no savedWP2analysis or resampling.

**Writes / overwrite behavior:** Rejects existing pooled_analysis.rds or README; partial folder is not generally fresh-guarded.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CF453 whole-hepatocyte pseudobulk transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`registry:wdsd_hepatocytes_transport → data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| CF453 lipid measurements<br>required | `data/metabolomics/cf453_liver_diet_20260617_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original CF453 zone transport<br>required | `data/RNA/pseudobulk_csv/historical_wdsd_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/historical_wdsd_zonation/*.csv`<br>`registry:historical_wdsd_zonation_transport → data/RNA/pseudobulk_csv/historical_wdsd_zonation/manifest.json` | frozen<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen whole-hepatocyte Figure3 networks and precursor<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_compressed_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/gene_lipid_correlations_factor1.csv` | 04<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original raw lipid annotations<br>required | `data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv` | curated<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original whole-hepatocyte RNA and metadata<br>required | `data/RNA/scaled_RNA_[123].csv`<br>`data/RNA/meta_data_df.csv` | 01<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original FCG group/PCA roster<br>required | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | 02<br>all | Shipped in Git<br>Shipped current artifact or source input |

| Output | Location | Mode |
| --- | --- | --- |
| Pooled/annotation phase | `miscellaneous/comparisons/wdsd_network_comparison/followup/`<br>`registry:historical_wf12 → miscellaneous/comparisons/wdsd_network_comparison` | full |

**Command examples** (not executed by this documentation audit):

Phase-specific validation as documented

```sh
Rscript miscellaneous/older_code/retired_20261231/workflows/05c_wdsd_lipid_overlap_and_pooled_network.R --validate-only
```

**Important distinctions:**

- Permutations/bootstraps/paired-bootstraps/seed/output/validate-only; no report-only.
- No FCGzone statistical reference, but sharedCF453intake still loads historicalzone transport.

**Code checked:** [scripts/core/wp2_workflow.R](../scripts/core/wp2_workflow.R).


## Workflow 07b

**WP1 base KO phase — Archived phase wrapper of Workflow 12; historical scientific definition.**

Compatibility phase of complete workflow

**Entry:** `scripts/workflows/07b_cyp2c38_in_vivo_validation.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Phase-only compatibility entry points for the Workflow 11 KO fit and resampling follow-up. See [section 03](../results/current_panels.md#section-03).

**Validation:** Intake and frozenreference checks; no savedWP1cache needed.

**Writes / overwrite behavior:** Rejects nonempty output.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Cyp2c38 in-vivo KO lipid input<br>required | `data/metabolomics/cyp2c38ko_liver_20260609_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original whole-hepatocyte RNA and metadata<br>required | `data/RNA/scaled_RNA_[123].csv`<br>`data/RNA/meta_data_df.csv` | 01<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original FCG group/PCA roster<br>required | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | 02<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original full-network Cyp2c38 selection<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Overview workbook recorded in production hashes<br>production provenance dependency | `data/Suppl_Table_1_OverviewData.xlsx` | curated<br>full | Shipped in Git<br>Shipped current artifact or source input |

| Output | Location | Mode |
| --- | --- | --- |
| Base KO results | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/` | full |

**Command examples** (not executed by this documentation audit):

Phase-specific validation as documented

```sh
Rscript scripts/workflows/07b_cyp2c38_in_vivo_validation.R --validate-only
```

**Important distinctions:**

- Permutations1999,bootstrap999,seed20261006,workers3; no ULMfollowup/report-only.

**Code checked:** [scripts/core/wp1_workflow.R](../scripts/core/wp1_workflow.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R).


## Workflow 07c

**WP1 ULM/resampling phase — Archived phase wrapper of Workflow 12; historical scientific definition.**

Compatibility phase of complete workflow

**Entry:** `scripts/workflows/07c_cyp2c38_ulm_resampling.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Phase-only compatibility entry points for the Workflow 11 KO fit and resampling follow-up. See [section 03](../results/current_panels.md#section-03).

**Validation:** Reads fixed savedbase and refits/replays observedKOmodel; no resampling/writes.

**Writes / overwrite behavior:** Rejects nonempty followup output.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Cyp2c38 in-vivo KO lipid input<br>required | `data/metabolomics/cyp2c38ko_liver_20260609_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original whole-hepatocyte RNA and metadata<br>required | `data/RNA/scaled_RNA_[123].csv`<br>`data/RNA/meta_data_df.csv` | 01<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original lipid measurements<br>required | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Original FCG group/PCA roster<br>required | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/PCA_sample_coord_RNA_HEPA.csv` | 02<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Frozen original full-network Cyp2c38 selection<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Shipped current artifact or source input |
| Overview workbook recorded in production hashes<br>production provenance dependency | `data/Suppl_Table_1_OverviewData.xlsx` | curated<br>full | Shipped in Git<br>Shipped current artifact or source input |
| Fixed base parent outputs<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/log2_analysis_matrix.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/sample_manifest.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/feature_annotation_and_QC_ledger.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/t_statistic_matrix.csv` | 07b<br>all | Shipped in Git<br>Required even validate-only |
| Previous resampling banks<br>required | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/combined_bootstrap_draws.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/permutation_draws.csv` | 07b<br>full | Shipped in Git<br>Required full followup; base generated outputs |

| Output | Location | Mode |
| --- | --- | --- |
| ULM followup | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/ulm_followup/` | full |

**Command examples** (not executed by this documentation audit):

Phase-specific validation as documented

```sh
Rscript scripts/workflows/07c_cyp2c38_ulm_resampling.R --validate-only
```

**Important distinctions:**

- --output changes destination only; no --parent/--previous CLI.
- Complete11 avoids standalone saved-parent validation dependency by passing raw intake.

**Code checked:** [scripts/core/wp1_workflow.R](../scripts/core/wp1_workflow.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R).


## Workflow 6A_layouts

**Figure S20C saved-anchor visual alternatives — current optional display entry**

Replot saved anchor effects as four-state heatmap and paired dots without reselection

**Entry:** `scripts/reports/cf453_figure6a_layouts.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Supporting role** — Heatmap and paired-dot alternatives to Figure S20C. The saved files retain the original Figure 6A label. See [section 06](../results/current_panels.md#section-06).

**Validation:** No validate-only option; source-loading defines runner. Reads16anchors/effects, no models or resampling.

**Writes / overwrite behavior:** Approved-root/descendant guard runs before any writes, independent of ignored caches and symlink aliases. Default approved output is intentionally refused; supply fresh --output. Outside protected root existing review exports can be rewritten; retained-original identities checked at end.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Saved16 analysis<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/rewiring_analysis.rds`<br>`registry:current_root → results/current` | 16<br>all | Mixed: some files are local-only<br>Ignored generated cache; restore or run16 first |
| Retained-original artifacts recorded when present<br>optional retained-artifact checks | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/panels/Fig6A_anchor_gene_shifts.pdf`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/panels/Fig6B_lipid_class_shift.pdf`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/panels/Fig6C_network_gain_loss.pdf`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/*.csv`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/CF453_Figure6_zonation_diet_panels.zip` | 16<br>all | Mixed: some files are local-only<br>Only existing files enter a new ledger; reusing oldoutput ledger can require its recorded original files |

| Output | Location | Mode |
| --- | --- | --- |
| Two layout groups, ledger and provenance | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_layouts/`<br>`registry:current_root → results/current` | plot-only by design |

**Command examples** (not executed by this documentation audit):

Render two layouts from explicit saved16analysis

```sh
Rscript scripts/reports/cf453_figure6a_layouts.R --parent=results/runs/cf16/rewiring_analysis.rds --output=results/runs/cf6a_layouts
```

**Important distinctions:**

- Only --parent/--output options.
- No automatic16 execution; do not treat dots as repeated dietary measurements on one mouse.
- Plan/source hashes are recorded anew, not compared as retained-original data identities.

**Code checked:** [scripts/reports/cf453_figure6a_layouts.R](../scripts/reports/cf453_figure6a_layouts.R), [scripts/core/cf453_figure6a_layouts.R](../scripts/core/cf453_figure6a_layouts.R).


## Workflow 6BE_manuscript

**Trajectory view of the old Figure 6M diet-sensitive links and the November Figure 6E A4 layout — Plot-only alternative views; workflow 16 and 6BE_revised draw the manuscript panels**

Render A4-size manuscript panels for diet response specificity and selected gene-lipid correlations.

**Entry:** `scripts/reports/cf453_manuscript_panels.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Supporting role** — Renders the correlation trajectories of the diet-sensitive links of old Figure 6M, plus an A4 within-sex t-statistic alternative to Figure 6E that the manuscript does not use. See [section 06](../results/current_panels.md#section-06).

**Validation:** Checks unique lipid joins, the signed diet-by-sex contrast, within-sex effect matching and available representatives. Source loading defines the runner. Figures reuse saved estimates and selection.

**Writes / overwrite behavior:** Requires fresh --output outside the approved and legacy trees. Exports are assembled in a sibling staging directory before renaming into place.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Saved whole-liver lipid contrasts<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 15<br>all | Shipped in Git<br>Shipped by default. Fresh runs pass the exact saved15 path with --lipids. |
| Saved representative gene-lipid pairs<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6C_network_gain_loss.csv` | 16<br>all | Shipped in Git<br>Shipped by default. Fresh runs pass the matching saved16 source table with --edges. |

| Output | Location | Mode |
| --- | --- | --- |
| Trajectory view (PDF), two A4 PDF panels, source tables and input hashes | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_manuscript_panels/` | plot-only by design |

**Command examples** (not executed by this documentation audit):

Render the trajectory view and the November A4 layouts from the two shipped tables.

```sh
Rscript scripts/reports/cf453_manuscript_panels.R --output=results/runs/figure6_manuscript
```

**Important distinctions:**

- Workflow17 passes both --lipids and --edges from its own run.
- Figure 6E carries over the fixed Figure 5A t thresholds. The trajectory view preserves every saved pair and its fixed x coordinate.
- The trajectory view is exported as panels/Trajectories6K. The A4 t-statistic layout is a November alternative; the manuscript Figure 6E is the interaction volcano from 6BE_revised. The Workflow 16 source filenames retain their original labels.

**Code checked:** [scripts/reports/cf453_manuscript_panels.R](../scripts/reports/cf453_manuscript_panels.R), [scripts/core/cf453_manuscript_panels.R](../scripts/core/cf453_manuscript_panels.R), [tests/test_cf453_manuscript_panels.R](../tests/test_cf453_manuscript_panels.R).


## Workflow 6BE_revised

**Revised manuscript Figures 6D, 6E and S20C, with reference views of 6J and 6K — Plot-only entry for the revised Results section on chronic Western diet**

Render the gene and the whole-liver lipid interaction, anchor trajectories and class heatmap panels from saved tables, plus a network view of the old Figure 6M pairs for reference.

**Entry:** `scripts/reports/cf453_revised_figure6.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S20C](../results/current_panels.md#figs20c), [Figure 6D](../results/current_panels.md#fig6d), [Figure 6E](../results/current_panels.md#fig6e).

**Validation:** Checks the lipid contrast sign and BH family, bidirectional anchor endpoints, class coverage, the complete pooled correlation family and agreement with all selected pairs.

**Writes / overwrite behavior:** Requires fresh --output outside the approved and legacy trees. The complete export is staged before moving it into place.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Whole-liver lipid contrasts<br>5F effect, BH family and eligible lipid IDs | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 15<br>plot-only | Shipped in Git<br>Shipped by default. Pass --lipids for a different saved Workflow 15 run. |
| Gene diet x sex interaction and contrast definitions<br>6D effect, BH family of 56,040 tests and the recorded number of genes at q <= 0.05 | `results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_cf453_diet_gene_interactions.csv`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_contrast_definitions.csv` | 15<br>plot-only | Shipped in Git<br>Shipped by default. Pass --genes and --gene-definitions for other saved tables. |
| Anchor trajectories, class shifts and selected network pairs<br>Saved estimates and selections for 5H and the 6J and 6K network reference | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6A_anchor_gene_shifts.csv`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv`<br>`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/Fig6C_network_gain_loss.csv` | 16<br>plot-only | Shipped in Git<br>Shipped by default. Pass --anchors, --classes and --network for a different Workflow 16 run. |
| Complete gene–lipid edge ledger<br>Selected-pair identity and pooled conditional correlation tests for the 6K network reference | `<workflow16-output>/tables/edges.csv` | 16<br>plot-only | External / runtime-supplied<br>Local or regenerated. Optional: pass --full-edges to verify the plotted estimates against the complete ledger and draw the network reference. A complete Workflow 16 execution writes this ledger alongside the saved source tables. |
| Figure 1 lipid-class order<br>Display order for the 6J reference | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv` | 03<br>plot-only | Shipped in Git<br>Shipped by default. Optional --class-order chooses another saved class order. |

| Output | Location | Mode |
| --- | --- | --- |
| Three PDF panels and the 6J and 6K reference views, with source tables, placement manifest, input hashes and counts | `<figure6-output>/` | plot-only |

**Command examples** (not executed by this documentation audit):

Render the shipped source tables using a matching complete edge ledger. Pass all saved input paths explicitly for a different analysis.

```sh
Rscript scripts/reports/cf453_revised_figure6.R --full-edges=results/runs/diet_rewiring/tables/edges.csv --output=results/runs/figure6_revised
```

**Important distinctions:**

- Draws Figures 6D, 6E and S20C. The axes of 6B, 6D and 6E share one height and one foot (figure_6_helpers.R).
- The class heatmap order is the sole FCG presentation dependency. All plotted estimates are from the standalone diet cohort.
- The two within-diet correlations per edge contribute to the pooled BH family. Their change and the illustrative edge classes remain exploratory.

**Code checked:** [scripts/reports/cf453_revised_figure6.R](../scripts/reports/cf453_revised_figure6.R), [scripts/core/cf453_revised_figure6.R](../scripts/core/cf453_revised_figure6.R), [scripts/core/cf453_revised_figure6_plots.R](../scripts/core/cf453_revised_figure6_plots.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/reports/figure_6_helpers.R](../scripts/reports/figure_6_helpers.R), [tests/test_cf453_revised_figure6.R](../tests/test_cf453_revised_figure6.R).


## Workflow cf453_gene_lipid_by_diet

**Gene-lipid associations on each diet from genes selected in the diet cohort (Figures 6F to 6I) — current Figure 6 presentation**

Select the genes zonated in one sex only on all 28 mice, count the lipids of each class associated with them on each diet, and draw one network per diet.

**Entry:** `scripts/reports/cf453_gene_lipid_by_diet.R`; `scripts/reports/cf453_gene_lipid_by_diet_panels.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 6F](../results/current_panels.md#fig6f), [Figure 6G](../results/current_panels.md#fig6g), [Figure 6H](../results/current_panels.md#fig6h), [Figure 6I](../results/current_panels.md#fig6i).

**Validation:** --validate-only makes the selection alone. The full run stops unless the rule returns the 173 FCG genes of Figure 5A and 111 genes in CF453; the panel script re-derives the selection and checks every count it prints.

**Writes / overwrite behavior:** The tables need a fresh --output. The panel script writes the four PDFs to the --output it is given.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CF453 whole-hepatocyte and zone pseudobulk and the FCG zonation transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_fcg_zonation/*.csv` | curated<br>compute | Shipped in Git<br>Shipped. The FCG profiles check that the same code returns the 173 genes of Figure 5A. |
| CF453 lipid contrasts<br>lipid names and classes | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 15<br>compute | Shipped in Git<br>Shipped by default. |
| CF453 gene-lipid edges<br>check of the correlations | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/cf453_rewiring_edges.csv` | 16<br>compute | Shipped in Git<br>Shipped by default. |
| Figure 1 lipid-class order<br>class names | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv` | 03<br>compute | Shipped in Git<br>Shipped by default. |

| Output | Location | Mode |
| --- | --- | --- |
| Selection, association, network and Fisher z tables with input hashes | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_by_diet/` | cf453_gene_lipid_by_diet.R |
| Figures 6F to 6I | `<output>/` | cf453_gene_lipid_by_diet_panels.R |

**Command examples** (not executed by this documentation audit):

All tables; through the cluster queue (32 cores, 60 GB)

```sh
Rscript scripts/reports/cf453_gene_lipid_by_diet.R --output=results/runs/cf453_gene_lipid_by_diet --cores=32
```

Draw 6F to 6I from the committed tables; add --tables for another run

```sh
Rscript scripts/reports/cf453_gene_lipid_by_diet_panels.R --output=results/runs/figure6_lower_rows
```

**Important distinctions:**

- Two cut-offs: |r| >= 0.94 within one diet for the classes, which has the p of |r| = 0.65 at n = 21 (Figure 5C), and p <= 0.05 on each diet with one sign for the networks.
- No class and no drawn link differs significantly between the diets. All results are exploratory, n = 7 mice per sex and diet.

**Code checked:** [scripts/reports/cf453_gene_lipid_by_diet.R](../scripts/reports/cf453_gene_lipid_by_diet.R), [scripts/reports/cf453_gene_lipid_by_diet_panels.R](../scripts/reports/cf453_gene_lipid_by_diet_panels.R), [scripts/reports/cf453_gene_lipid_stability.R](../scripts/reports/cf453_gene_lipid_stability.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [tests/test_cf453_gene_lipid_by_diet.R](../tests/test_cf453_gene_lipid_by_diet.R).


## Workflow cf453_fcg_networks

**Zonation on each diet and the FCG networks of Figures 3C and 5D in the diet cohort (Figures S19H to S19P) — current Figure S19 presentation**

Show the zonation of the 111 genes of Figure 6F on each diet, and ask which links of the two published FCG networks are seen in the 9-month mice on each diet.

**Entry:** `scripts/reports/cf453_fcg_networks.R`; `scripts/reports/cf453_fcg_networks_panels.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S19H](../results/current_panels.md#figs19h), [Figure S19I](../results/current_panels.md#figs19i), [Figure S19J](../results/current_panels.md#figs19j), [Figure S19K](../results/current_panels.md#figs19k), [Figure S19L](../results/current_panels.md#figs19l), [Figure S19M](../results/current_panels.md#figs19m), [Figure S19N](../results/current_panels.md#figs19n), [Figure S19O](../results/current_panels.md#figs19o), [Figure S19P](../results/current_panels.md#figs19p).

**Validation:** --validate-only runs every check with 99 shuffles and writes nothing. The run stops unless Figure 3C has 25 links, Figure 5D 24 and the recomputed FCG correlations equal the published ones to 1e-9; the panel script stops if a gene, a link state or a page size no longer fits the drawing.

**Writes / overwrite behavior:** The tables need a fresh --output. The panel script writes the nine PDFs to the --output it is given.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CF453 whole-hepatocyte and zone pseudobulk and the FCG zonation transport<br>required | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/manifest.json`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/*.csv`<br>`data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`<br>`data/RNA/pseudobulk_csv/current_fcg_zonation/*.csv` | curated<br>compute | Shipped in Git<br>Shipped. The FCG profiles give r in the FCG mice for every pair of the Figure 5D genes and lipids. |
| CF453 lipid contrasts<br>lipid names and classes | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 15<br>compute | Shipped in Git<br>Shipped by default. |
| CF453 gene-lipid edges<br>check of the correlations | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/source_data/cf453_rewiring_edges.csv` | 16<br>compute | Shipped in Git<br>Shipped by default. |
| The 111 selected genes of Figure 6F<br>required | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_by_diet/tables/selected_genes.csv` | cf453_gene_lipid_by_diet<br>compute and draw | Shipped in Git<br>Shipped by default. |
| Figure 3 network edges and FCG gene-lipid correlations<br>the links of Figure 3C and r in the FCG mice | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/gene_lipid_correlations_factor1.csv` | 04<br>compute | Shipped in Git<br>Shipped by default. |
| Figure 5D links<br>the links of Figure 5D | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5D_*.csv` | 05<br>compute | Shipped in Git<br>Shipped by default. |
| Place and scale of the panels on the page<br>scale of the line widths and the page size of each panel | `results/figure_panels/supp_figure_layout.csv` | curated<br>draw | Shipped in Git<br>Shipped by default. |

| Output | Location | Mode |
| --- | --- | --- |
| Zonation and network tables with input hashes | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_fcg_networks/` | cf453_fcg_networks.R |
| Figures S19H to S19P | `<output>/` | cf453_fcg_networks_panels.R |

**Command examples** (not executed by this documentation audit):

All tables; about a minute on one core

```sh
Rscript scripts/reports/cf453_fcg_networks.R --output=results/runs/cf453_fcg_networks
```

Draw S19H to S19P from the committed tables; add --tables for another run

```sh
Rscript scripts/reports/cf453_fcg_networks_panels.R --output=results/runs/figure_s19_lower_rows
```

**Important distinctions:**

- The states kept, lost, gained and sign reversed describe a cutoff passed by single correlations. They are not tests of a difference between cohorts or diets.
- No link differs between the diets at BH q <= 0.05. Results are exploratory, n = 14 (Figure 3C) or 7 (Figure 5D) mice per diet.

**Code checked:** [scripts/reports/cf453_fcg_networks.R](../scripts/reports/cf453_fcg_networks.R), [scripts/reports/cf453_fcg_networks_panels.R](../scripts/reports/cf453_fcg_networks_panels.R), [scripts/reports/cf453_gene_lipid_by_diet.R](../scripts/reports/cf453_gene_lipid_by_diet.R), [scripts/reports/cf453_gene_lipid_stability.R](../scripts/reports/cf453_gene_lipid_stability.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [tests/test_cf453_fcg_networks.R](../tests/test_cf453_fcg_networks.R), [tests/test_figure_s19_page.py](../tests/test_figure_s19_page.py).


## Workflow saved_manuscript_panels

**Revised FCG, Xenium, MOFA and validation panels — Plot-only entry for the December manuscript.**

Render 46 revised figure labels from released estimates, retained assay results and descriptive display transforms.

**Entry:** `scripts/reports/render_saved_manuscript_panels.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure 1B](../results/current_panels.md#fig1b), [Figure 1C](../results/current_panels.md#fig1c), [Figure 1D](../results/current_panels.md#fig1d), [Figure 1E](../results/current_panels.md#fig1e), [Figure 1F](../results/current_panels.md#fig1f), [Figure 1G](../results/current_panels.md#fig1g), [Figure 1H](../results/current_panels.md#fig1h), [Figure 2B](../results/current_panels.md#fig2b), [Figure 2D](../results/current_panels.md#fig2d), [Figure 3A](../results/current_panels.md#fig3a), [Figure 3B](../results/current_panels.md#fig3b), [Figure 3C](../results/current_panels.md#fig3c), [Figure 3F](../results/current_panels.md#fig3f), [Figure 3G](../results/current_panels.md#fig3g), [Figure S1A](../results/current_panels.md#figs1a), [Figure S1B](../results/current_panels.md#figs1b), [Figure S1C](../results/current_panels.md#figs1c), [Figure S1D](../results/current_panels.md#figs1d), [Figure S1E](../results/current_panels.md#figs1e), [Figure S3I](../results/current_panels.md#figs3i), [Figure S4E](../results/current_panels.md#figs4e), [Figure S4F](../results/current_panels.md#figs4f), [Figure S8A](../results/current_panels.md#figs8a), [Figure S8B](../results/current_panels.md#figs8b), [Figure S9A](../results/current_panels.md#figs9a), [Figure S9C](../results/current_panels.md#figs9c), [Figure S9E](../results/current_panels.md#figs9e), [Figure S14C](../results/current_panels.md#figs14c), [Figure S14F](../results/current_panels.md#figs14f), [Figure S17B](../results/current_panels.md#figs17b), [Figure S19C](../results/current_panels.md#figs19c), [Figure 4A](../results/current_panels.md#fig4a), [Figure 5A](../results/current_panels.md#fig5a), [Figure 5B](../results/current_panels.md#fig5b), [Figure 5C](../results/current_panels.md#fig5c), [Figure 5D](../results/current_panels.md#fig5d), [Figure 5F](../results/current_panels.md#fig5f).

**Validation:** Checks sample and feature joins, source sign and display conventions, saved panel totals, genotype/zone membership and the matched-lipid ULM scores. Rechecks source hashes after export.

**Writes / overwrite behavior:** Uses a fresh output outside the approved and legacy results. Publishes from a sibling staging directory on success.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG scaled RNA parts and sample roster<br>Sample PCA for 1B, S1A, 2B, S4F and old 2C | `data/RNA/meta_data_df.csv`<br>`data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv` | 01<br>plot-only | Shipped in Git<br> |
| Lipid matrix and FCG mouse overview<br>Matched-cohort PCA and mouse group labels | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`<br>`data/Suppl_Table_1_OverviewData.xlsx` | 49<br>plot-only | Shipped in Git<br>The FCG lipid intensity matrix is a local DKFZ path; the repository's own FCG lipidomics inputs are data/metabolomics/fcg_liver_csb126_merged.csv, _neg.csv and _pos.csv. The other files are tracked. |
| FCG RNA, GDX, pathways and proteomics concordance<br>Figure 2, S3I, S4E, S14C and S14F saved effects and comparison data | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/tval_full_df.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/gdxrh/gdhxr_groups_tval_df.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/pathways/pathway_scores_df_all.RData`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData` | 02<br>plot-only | Shipped in Git<br> |
| FCG and GDX lipid effects and class order<br>Figure 1, S1, S2, S7, 3C and S19C lipid data | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation_source.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation_statistics.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>plot-only | Shipped in Git<br> |
| Retained FCG versus wild-type comparison<br>Source for S1E | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/wild_type_validation/FigS1E_XYT_vs_XYT_WT_results.csv` | frozen<br>plot-only | Shipped in Git<br> |
| Structural model data and statistics<br>Figure 1E–H, S2B–D and S2F | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipids_with_structure.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_class_coefficients.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_class_summaries.csv` | 06<br>plot-only | Shipped in Git<br> |
| Selected MOFA model and sparse graph<br>Figure 3A–C quantitative components and Figure S9A full Cytoscape network layout | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/RNA/mofa_res_12factor.hdf5`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/factor_analysis/factor_enrichment_gonadal.RData`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/cor_networks_MOFA.cys` | 04<br>plot-only | Shipped in Git<br> |
| Matched in-vitro lipid validation and zonal concordance<br>Figures S9C, S9E and 5F | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_lipids.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_prespecified_source.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_prespecified_ULM.csv` | 07<br>plot-only | Shipped in Git<br> |
| Independent in-vivo CYP2C38 validation<br>Figures 3F and 3G sex-matched full-universe estimates | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/ulm_followup/ULM_matched_lipid_edges.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/ulm_followup/ULM_summary.csv` | 11<br>plot-only | Shipped in Git<br> |
| Retained Xenium workbooks<br>Workflow 10 assay context for Figures 2D and 4A | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_hepatocytes_results.xlsx` | external<br>plot-only | Shipped in Git<br> |
| Panel design and published zonation markers<br>Gene definitions for 2D, 4A and S14C | `support/FCGL_Xenium_Panel.csv`<br>`data/RNA/zonation/current/Zonation_Genes.csv` | curated<br>plot-only | Shipped in Git<br> |
| Drawn node positions of Figure 3B<br>Node centres read off the Figure 3 artwork, in points from the top left of the artboard | `support/Fig3B_network_layout.csv` | curated<br>plot-only | Shipped in Git<br> |
| Expanded-marker FCG zonation results and panel tables<br>Old Figure 4B, Figures 5A–D, S14C, S14F and S17B | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/ttop_full_long.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/sex_specific_zonation_genes_summary.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/optimal_threshold_metrics.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5B_selected_gene_counts.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5C_faithful_butterfly_proportions.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5C_lipid_species_membership.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5D_Fmo3_OPP.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5D_Mtmr11_TPP.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5D_Sult3a1_OPC.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5D_Kitl_TPC.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/threshold_sensitivity_total.csv` | 05<br>plot-only | Shipped in Git<br> |
| FCG zonation panel count summary<br>Independent annotation replay check for old Figure 4B | `results/current/04_pericentral_and_periportal_hepatocyte_bias/fcg_zonation/Figure4C_gene_counts.csv` | 17<br>plot-only | Shipped in Git<br> |
| Within-sex WD versus SD lipid contrasts<br>Diet cohort effects for S19C | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 15<br>plot-only | Shipped in Git<br> |

| Output | Location | Mode |
| --- | --- | --- |
| Section-organized PDF, plot data, upstream-file ledger and SHA256 manifest | `<saved-panel-output>/` | all or selected labels |

**Command examples** (not executed by this documentation audit):

Render all 46 verified panel labels from the selected release. Figure 3A needs rhdf5 or Python with h5py. Figure S9A needs xml2.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --output=results/runs/revised_saved_panels
```

Render only the requested labels and record their inputs.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --panels=2D,3C,xenium_sex_against_zonation --output=results/runs/selected_manuscript_panels
```

**Important distinctions:**

- Source inputs may be supplied as another results tree with the same section layout using --input-root.
- Figure 3A and 5B produce quantitative components. Schematics and the assembled figures have a separate handoff.
- Workflow 19 supplies Figures 1J and S2C from the published workbooks and Figure S14B from the executed B1 comparison exports.

**Code checked:** [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/reports/saved_panels_common.R](../scripts/reports/saved_panels_common.R), [scripts/reports/saved_panels_lipids.R](../scripts/reports/saved_panels_lipids.R), [scripts/reports/saved_panels_expression.R](../scripts/reports/saved_panels_expression.R), [scripts/reports/saved_panels_networks.R](../scripts/reports/saved_panels_networks.R), [scripts/reports/saved_panels_zonation.R](../scripts/reports/saved_panels_zonation.R), [scripts/reports/read_mofa_panel_source.py](../scripts/reports/read_mofa_panel_source.py), [tests/test_saved_manuscript_panels.R](../tests/test_saved_manuscript_panels.R).


## Workflow sphingolipid_chain_length_panels

**Figures 1K and old 2E: sphingolipid chain length and the enzyme panel — Plot-only entry; Figure 1K, and a page that is no longer in Figure 2**

Draw Figure 1K and the enzyme pages at their slot sizes from released tables: the N-acyl chain-length sex bias in mouse liver and human plasma, the chain-length and saturation enzyme panel against the hepatocyte gonadal sex bias, and the same enzymes under male gonadectomy.

**Entry:** `scripts/reports/sphingolipid_chain_length_panels.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b)

**Manuscript references** — [Figure 1K](../results/current_panels.md#fig1k), [Figure S7A](../results/current_panels.md#figs7a).

**Validation:** Re-fits nothing. Checks the enzyme panel still holds 89 expressed enzymes of which 26 are sex-biased and does not contain Sgms1, and that no placed label overlaps a marker or another label. Point jitter is drawn under a fixed seed.

**Writes / overwrite behavior:** Writes only the named pages. The default output is the committed panel shelf; pass --output=DIRECTORY to draw into a scratch directory instead.

**Invokes other entries/phases:** `26`. These are control-flow calls, not additional cohorts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Matched human plasma lipidome comparison<br>Mouse and human sphingolipid sex effects by inferred N-acyl length for 1K | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3b_human_plasma_lipidome_comparison.csv` | 19<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Hepatocyte pseudobulk gonadal contrasts<br>Sex bias and gonadectomy effect of every enzyme in the panel, for old 2E and S7A | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| Figure 1K and old Figure 2E | `results/figure_panels/Figure1/Figure1K.pdf`<br>`results/figure_panels/orphaned_panels/old_Figure2E.pdf` | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the panels into a scratch directory

```sh
Rscript scripts/reports/sphingolipid_chain_length_panels.R --output=results/runs/figure2_panels
```

**Important distinctions:**

- Old 2E and S7A call Workflow 26's own fit through ep_fits(), so the enzyme panel is recomputed rather than read from a table.
- Each page is drawn at the size it occupies on the artboard and is placed at 100%.

**Code checked:** [scripts/reports/sphingolipid_chain_length_panels.R](../scripts/reports/sphingolipid_chain_length_panels.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/reports/cohort_panels_plasma.R](../scripts/reports/cohort_panels_plasma.R), [scripts/workflows/26_enzyme_panel.R](../scripts/workflows/26_enzyme_panel.R).


## Workflow mouse_proteome_panels

**Old Figures 2D and 2F: the lipid-enzyme panel in the mouse liver proteome — Plot-only entry; both pages are parked in orphaned_panels**

Draw two pages that are no longer in Figure 2 from released tables: the sex bias of every enzyme of the panel in the TMT liver proteome, by enzyme group, and the sex bias of every gene in hepatocyte RNA against its sex bias in that proteome.

**Entry:** `scripts/reports/mouse_proteome_panels.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Draws the TMT liver proteome volcano and the comparison of the sex bias in RNA and protein. They were Figures 2D and 2F until Figure 2 was rebuilt without them; both are in orphaned_panels as old_Figure2D_enzymes and old_Figure2F. See [section 03](../results/current_panels.md#section-03), [section 02](../results/current_panels.md#section-02).

**Validation:** Checks that no gene or enzyme is listed twice, that fewer than one point in twenty is drawn on the display limit of either panel, that every enzyme group has a label, and that no axis title is longer than its axis and no name covers a marker. Point jitter is drawn under a fixed seed.

**Writes / overwrite behavior:** Writes only the named files. The default output is the folder of parked panels and the enzyme-panel source data; pass --output=DIRECTORY to write all four into a scratch directory instead.

**Invokes other entries/phases:** `26`. These are control-flow calls, not additional cohorts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| RNA and protein sex bias, gene by gene<br>The 6,490 genes measured in Four Core Genotypes hepatocyte RNA and in the TMT liver proteome, with both t-statistics | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv` | 02<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Hepatocyte pseudobulk gonadal contrasts<br>Gonadal sex bias of every enzyme in the panel, for the colors of old 2F | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| Two parked pages and the values they draw | `results/figure_panels/orphaned_panels/old_Figure2D_enzymes.pdf`<br>`results/figure_panels/orphaned_panels/old_Figure2F.pdf`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/old_Figure2D_mouse_proteome_by_group.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/old_Figure2F_rna_protein_source.csv` | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the panels into a scratch directory

```sh
Rscript scripts/reports/mouse_proteome_panels.R --output=results/runs/figure2_panels
```

**Important distinctions:**

- The enzyme panel is read through ep_table(ep_fits()) of Workflow 26.
- A row of old 2D is tinted where its group score, membership against the 6,490 proteins, passes q <= 0.10; no row does.

**Code checked:** [scripts/reports/mouse_proteome_panels.R](../scripts/reports/mouse_proteome_panels.R), [scripts/reports/sphingolipid_chain_length_panels.R](../scripts/reports/sphingolipid_chain_length_panels.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/workflows/26_enzyme_panel.R](../scripts/workflows/26_enzyme_panel.R).


## Workflow enzyme_knockdown_design_schematic

**old Figure 3D: primary hepatocyte siRNA transfection design — Plot-only entry for the revised Figure 2**

Draw the vertical design schematic of the CSB334 knockdown round, with every number on it counted from the sample sheet, the count matrix and the released tables.

**Entry:** `scripts/reports/enzyme_knockdown_design_schematic.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — The design schematic of the enzyme knockdowns, old Figure 3D, kept in results/figure_panels/orphaned_panels/. See [section 03](../results/current_panels.md#section-03).

**Validation:** Every number on the page is recounted at draw time and the script stops if the sample sheet, the count matrix and Table S15 disagree about arms, wells, replicate sets or lipids. Also checks that no pictogram is distorted.

**Writes / overwrite behavior:** Writes only old_Figure3D.pdf. The default output is the committed panel shelf; pass --output=DIRECTORY to draw into a scratch directory instead.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CSB334 sample sheet<br>Arms, wells per arm and replicate sets, counted as transfected rather than as analysed | `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv` | curated<br>plot-only | Shipped in Git<br>Shipped in Git. |
| CSB334 gene count matrix<br>Sequenced libraries per arm, read from the column names only | `data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv` | curated<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Knockdown feature ledger, lipid effects and the Elovl arm<br>Lipids tested per arm, and the depletion reached by the Elovl1 siRNA | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/feature_ledger.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/elovl_arm/tables/elovl_arm_depletion.csv` | 07<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Instrument and cell pictograms<br>The schematic's drawn elements, shared with the hepatocyte perturbation schematic | `support/artwork/instruments/perfusion.png`<br>`support/artwork/instruments/plate.png`<br>`support/artwork/instruments/hepatocyte.png`<br>`support/artwork/instruments/lipidomics.png`<br>`support/artwork/instruments/sequencer.png` | curated<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| One Figure 2 panel page | `results/figure_panels/orphaned_panels/old_Figure3D.pdf` | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the schematic into a scratch directory

```sh
Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=results/runs/figure2_panels
```

**Important distinctions:**

- The pictograms and the siRNA duplex icon are taken from the hepatocyte perturbation schematic, so the two design panels keep one drawing idiom.

**Code checked:** [scripts/reports/enzyme_knockdown_design_schematic.R](../scripts/reports/enzyme_knockdown_design_schematic.R), [scripts/reports/hepatocyte_perturbation_design_schematic.R](../scripts/reports/hepatocyte_perturbation_design_schematic.R), [scripts/reports/saved_panels_networks.R](../scripts/reports/saved_panels_networks.R).


## Workflow enzyme_knockdown_arm_grid

**Figures 2G, 2H and S8D: the enzyme-knockdown read-outs, one row per depleted gene — Plot-only entry for the revised Figure 2**

Draw the knockdown block of Figure 2 as three pages whose four rows are level: the depletion of each gene, the change of its sphingolipids from the control well by N-acyl chain length, and the effect on its own stated lipid set against the comparison set of that test.

**Entry:** `scripts/reports/enzyme_knockdown_arm_grid.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Manuscript references** — [Figure 2G](../results/current_panels.md#fig2g), [Figure 2H](../results/current_panels.md#fig2h), [Figure S8D](../results/current_panels.md#figs8d).

**Validation:** Fits nothing but the two-sided Wilcoxon test of each gene’s own depletion and the paired t tests behind the tint of Figure 2H. Asserts the N-acyl chain lengths drawn, the species count of each, four wells per condition, that every knockdown well has a control well of its own replicate block, and that every knockdown minus control difference in Figure 2H is the mean logFC of the same species in Table S15. Checks that fewer than one species in a hundred is drawn on the display limit of Figure S8D, that each row of Figure S8D draws the two groups of its own stated test, and that no label is wider than its place. Point jitter is drawn under a fixed seed.

**Writes / overwrite behavior:** Writes Figure2G.pdf, Figure2H.pdf, FigureS8D.pdf, Figure2H_points.csv and Figure2H_tint_tests.csv. The default output is the committed panel shelf and the knockdown source data; pass --output=DIRECTORY to write all five into a scratch directory instead.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CSB334 gene count matrix<br>Control and knocked-down wells of each arm, for the depletion sub-panel and its Wilcoxon test | `data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv` | curated<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Hepatocyte pseudobulk gonadal contrasts<br>Sign of each arm's own gonadal effect, which colours its name | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>plot-only | Shipped in Git<br>Shipped in Git. |
| CSB334 lipid abundances and wells<br>The abundance of every lipid in the control and knockdown wells, averaged by N-acyl chain length, each knockdown well read against the control well of its own replicate block | `data/metabolomics/enzyme_kd_csb334_exp2_20261111_merged.csv`<br>`data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | curated<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Enzyme knockdown lipid effects and the stated chain tests<br>Every fitted species with its class and chains, and the saved rank-sum tests the panel prints | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/prespecified_chain_tests.csv` | 07<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Sphingolipid species of Figure 1K<br>Mean male/female log2 fold change in mouse liver by N-acyl length, one of the three conditions of the tint of Figure 2H | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3b_human_plasma_lipidome_comparison.csv` | 19<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| Three Figure 2 panel pages and the well-level values Figure 2H draws | `results/figure_panels/Figure2/Figure2G.pdf`<br>`results/figure_panels/Figure2/Figure2H.pdf`<br>`results/figure_panels/FigureS8/FigureS8D.pdf`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/source_data/Figure2H_points.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/source_data/Figure2H_tint_tests.csv` | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the three pages into a scratch directory

```sh
Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=results/runs/figure2_panels
```

**Important distinctions:**

- Replaces the three knockdown panels that stood here, the efficiency box, the chain-length pair and the class survey; the class survey is now enzyme_knockdown_class_survey.
- Reads TableS15_enzyme_knockdown_lipid_effects.csv rather than the saved enzyme_knockdown_class_survey_points.csv, which carries only four of the five arms.
- Each page is drawn in absolute page points at the size it occupies on the artboard and is placed at 100%.
- The rows run Cers6, Sgms1, Elovl1, Scd1 - female-biased in hepatocytes first, then male-biased - and all three panels share them.
- Figure 2H draws the knockdown minus control difference.
- The in vivo sex effect by chain length, which the panel this replaced drew above its own curve, is not on the page: Figure 1K carries the same pattern per species.

**Code checked:** [scripts/reports/enzyme_knockdown_arm_grid.R](../scripts/reports/enzyme_knockdown_arm_grid.R), [scripts/reports/knockdown_block_common.R](../scripts/reports/knockdown_block_common.R), [scripts/core/validation_enzyme_kd.R](../scripts/core/validation_enzyme_kd.R), [scripts/reports/saved_panels_networks.R](../scripts/reports/saved_panels_networks.R), [scripts/reports/cohort_panels_assay_transcripts.R](../scripts/reports/cohort_panels_assay_transcripts.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R).


## Workflow enzyme_knockdown_class_survey

**Knockdown effect by lipid class, every arm across eighteen classes — Plot-only entry for a panel that is in no figure**

Draw the class-by-class survey of the CSB334 knockdowns: every fitted species of every arm over the eighteen lipid classes with five or more measured species, with each arm’s own stated set marked and its rank-sum p printed.

**Entry:** `scripts/reports/enzyme_knockdown_class_survey.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Draws the response of eighteen lipid classes to each CSB334 enzyme knockdown, kept in results/figure_panels/_candidates. It is in no figure; its values are in Table S15. See [section 03](../results/current_panels.md#section-03).

**Validation:** Re-fits nothing. Rebuilds every stated set from its own predicate and asserts the member count, the reference count and both medians against prespecified_chain_tests.csv. Class columns are proportional to the number of species they carry and the jitter seed is fixed, so no marker moves between runs.

**Writes / overwrite behavior:** Writes only enzyme_knockdown_class_survey.pdf. The default output is the committed panel shelf; pass --output=DIRECTORY to draw into a scratch directory instead.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Enzyme knockdown lipid effects and the stated chain tests<br>Every fitted species with its class and chains, and the saved rank-sum tests the strip prints | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/prespecified_chain_tests.csv` | 07<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Hepatocyte pseudobulk gonadal contrasts<br>Sign of each arm's own gonadal effect, which colours its name and its marked set | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| One panel page | `results/figure_panels/_candidates/enzyme_knockdown_class_survey.pdf` | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the class survey into a scratch directory

```sh
Rscript scripts/reports/enzyme_knockdown_class_survey.R --output=results/runs/enzyme_knockdown_class_survey
```

**Important distinctions:**

- The class-by-class survey, formerly in main Figure 2.
- Reads TableS15_enzyme_knockdown_lipid_effects.csv so that all five arms are drawn; the saved enzyme_knockdown_class_survey_points.csv carries only four.

**Code checked:** [scripts/reports/enzyme_knockdown_class_survey.R](../scripts/reports/enzyme_knockdown_class_survey.R), [scripts/reports/knockdown_block_common.R](../scripts/reports/knockdown_block_common.R), [scripts/core/validation_enzyme_kd.R](../scripts/core/validation_enzyme_kd.R).


## Workflow enzyme_panel_zonation

**Figure S17F: the chain-length and saturation enzyme panel, in zonation — Plot-only entry; its artwork moves into Figure 4F**

Draw Figure S17F at its slot size: every hepatocyte-expressed enzyme of the lipid-structure panel placed on Figure 5A's axes, at its periportal minus pericentral t inside ovary-bearing mice against the same inside testis-bearing mice, coloured by the four sex-and-zone classes of Figure 5A-B where |t| > 4.4 in exactly one gonadal sex and the sex-by-zone interaction |t| > 4.4, all at one size, and with Cers6 in dark grey.

**Entry:** `scripts/reports/enzyme_panel_zonation.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Manuscript references** — [Figure S17F](../results/current_panels.md#figs17f).

**Validation:** Re-fits nothing. Checks that the drawn points are exactly the hepatocyte-expressed rows of the enzyme panel, that every one of them is present in the zonation fit, that the ringed enzymes are the ones whose interaction t passes Figure 5's own threshold, that every selected enzyme is named on the page, that no enzyme falls outside the drawn square or stands under a placed name or the colour key, and that the page matches its row of main_figure_layout.csv. No gene count or gene name is written into the file except the two names the page places by hand.

**Writes / overwrite behavior:** Writes only FigureS17F.pdf. The default output is the committed panel shelf; pass --output=DIRECTORY to draw into a scratch directory instead.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Chain-length and saturation enzyme panel<br>The genes drawn, their hepatocyte expression flag and their gonadal sex-bias call. Read at run time, so a change to the panel reaches the page without an edit to the producer. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/tables/TableS15_enzyme_panel.csv` | 26<br>plot-only | Shipped in Git<br>Shipped in Git. |
| Zonation t statistics and the selected sex-polarised genes<br>The two drawn axes, the sex x zone interaction t of the colour rule, and Figure 5's own selection | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/sex_specific_zonation_genes_summary.csv` | 05<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| One Figure 6 panel page | `results/figure_panels/FigureS17/FigureS17F.pdf` | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the panel into a scratch directory

```sh
Rscript scripts/reports/enzyme_panel_zonation.R --output=results/runs/figure6g_panel
```

**Important distinctions:**

- Figure 3's question read on Figure 6's axes: the panel is old Figure 2E's gene set and colour, the axes are Figure 5A's, and the ring is Figure 5's own selection.
- The page is drawn at the size it occupies on the artboard and is placed at 100%.

**Code checked:** [scripts/reports/enzyme_panel_zonation.R](../scripts/reports/enzyme_panel_zonation.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [scripts/workflows/26_enzyme_panel.R](../scripts/workflows/26_enzyme_panel.R).


## Workflow spatial_sorting_design_schematic

**The spatial sorting approach (was Figure 5I) — Plot-only entry; its artwork moves into Figure 4F**

Draw the cartoon of the sorted-hepatocyte experiment the sorted-fraction panels are read against: a wild-type liver, magnetic sorting, the pericentral-enriched and periportal-enriched fraction of each mouse, and the lipidomics they were taken for, flowing top to bottom on its page. Its key elements are part of Figure 4F; it draws no committed panel of its own.

**Entry:** `scripts/reports/spatial_sorting_design_schematic.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Supporting role** — The spatial-sorting cartoon. Its key elements are part of Figure 4F, one cartoon covering MALDI-MS imaging and spatial sorting together. It is recorded here with no figure of its own; it is not drawn into any committed panel, and the script refuses to write into Figure 5, whose I is the N-acyl chain panel. See [section 04](../results/current_panels.md#section-04).

**Validation:** Draws nothing from a fit. Reads the sorted-hepatocyte sample sheet and stops unless the delivery is still a pericentral and a periportal fraction of every mouse, with the zone named in the sample id agreeing with the zone named in its class, and the mice balanced between the gonadal sexes. Also checks that every label fits the page, that the stages run in order down it and that the two fractions neither overlap each other nor run off the page.

**Writes / overwrite behavior:** Writes only Figure5I.pdf, into the --output directory, which is required: a default on the committed panel shelf could overwrite Figure 5I, the N-acyl chain panel. The script refuses to write into results/figure_panels/Figure6 at all.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Sorted-hepatocyte lipidomics sample sheet<br>The cohort the cartoon depicts, counted on every run: the mice, their gonadal sexes and the two fractions of each. No count is drawn on the page. | `data/metabolomics/sorted_hepatocytes_exp1_20261106/sorted_hepatocytes_exp1_20261106_samples.csv` | curated<br>plot-only | Shipped in Git<br>Shipped in Git. |

| Output | Location | Mode |
| --- | --- | --- |
| One cartoon page, into the directory given | See mode notes | plot-only |

**Command examples** (not executed by this documentation audit):

Draw the cartoon into a scratch directory

```sh
Rscript scripts/reports/spatial_sorting_design_schematic.R --output=results/runs/spatial_sorting_cartoon
```

**Important distinctions:**

- The lobule slice is msp_lobule_wedge(), the cartoon Figures 4A, 5A, 5D and S20C carry, laid on its side.
- The page is drawn at the size it occupies on the artboard and is placed at 100%.

**Code checked:** [scripts/reports/spatial_sorting_design_schematic.R](../scripts/reports/spatial_sorting_design_schematic.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R).


## Workflow MOON_EXPANDED

**Expanded-prior TF→lipid sensitivity — Active optional sensitivity; retained preferred outputs differ from runner defaults.**

Prepare chain-compatibleprior/mapping and fit explicit graph/currency/depth sensitivities; extract lower thresholds separately.

**Entry:** `scripts/pkn/audit_measured_lipid_reaction_targets.py`; `scripts/pkn/build_expanded_lipid_rules.py`; `scripts/moon/ancillary/prepare_expanded_factor1_mapping.py`; `scripts/moon/ancillary/build_currency_traversal_policy.py`; `scripts/moon/ancillary/run_expanded_factor1_tf_to_lipid.R`; `scripts/moon/ancillary/build_current_factor1_inputs.R`; `scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R`; `scripts/moon/ancillary/export_expanded_factor1_network.py`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b)

**Manuscript references** — [Figure S12A](../results/current_panels.md#figs12a), [Figure S12C](../results/current_panels.md#figs12c), [Table S17](../results/current_panels.md#tables17).

**Supporting role** — Expanded-prior and reciprocal-direction analyses support the causal investigation. The December MOON panels replay the expanded TF-to-lipid four- and six-layer fits. See [section 03](../results/current_panels.md#section-03).

**Validation:** Mapping --validate-only checks prepared files/identities without writes or scoring. Full-fit --validate-only enforces baseline software/input/graph/mapping/policy gates. Reextract --validate-only checks completed fit,source commit and grid without scoring/writes.

**Writes / overwrite behavior:** Builders/fits/mapping/exports require new empty destinations; currency policy refuses existing three output paths. Baseline PKN builder is a separate overwrite-risk command.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Base prior/resources<br>Frozen reactions,nodes,evidence,mappings | `results/causal_modelling/cosmos_mouse_pkn/`<br>`support/cosmos_mouse/raw/uniprot_mouse.tsv.gz` | PKN<br>expanded prior build | Shipped in Git<br>Retained artifacts ship; base builder does not run expandedbuilder. |
| Selected baseline seed/export<br>Selected TF seed/context table | `results/causal_modelling/factor1_tf_to_lipid/upstream_input.csv` | MOON_TF_TO_LIPID<br>expanded prior audit/build | Shipped in Git<br>Shipped savedCSV can satisfy prerequisite without refitting baseline. |
| Curated templates/inventory<br>Reaction templates and measured-target audit | `support/cosmos_mouse/expanded_species_templates.json`<br>`results/causal_modelling/lipid_reaction_target_mapping_audit/feature_reaction_target_inventory.csv` | curated<br>expanded prior build | Shipped in Git<br>Retained catalogue/inventory ship; target audit is separate preparation. |
| Frozen factor/mapping companions<br>Full precision values and one-to-one identities | `miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_lipid_node_mapping.csv`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_lipid_weights_all.csv`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_model_audit.json` | frozen<br>mapping/fit | Shipped in Git<br>Included minimal archived payloads. |
| Retained expanded mapping/policy<br>Prepared observations and explicit V2 currency exclusions | `results/causal_modelling/factor1_tf_to_lipid_expanded_species/inputs/input_mapping.csv`<br>`support/cosmos_mouse/moon_currency_substrate_edges_v2.csv` | curated<br>conservative sensitivity | Shipped in Git<br>Shipped; default runner instead uses full currency and no adjacent-layer restriction. |

| Output | Location | Mode |
| --- | --- | --- |
| Expanded prior | `results/causal_modelling/cosmos_mouse_pkn_expanded_species/` | separate builder; new empty output |
| Fits/extractions | `results/causal_modelling/factor1_tf_to_lipid_expanded_species/` | default mode dirs expanded/ or frozen_control/; saved study names were explicit |
| Preferred saved sensitivity | `results/causal_modelling/factor1_tf_to_lipid_expanded_species/currency_v2_expanded_layers4_lower_thresholds/` | saved separate lower-threshold extraction |
| Refit on the deduplicated lipid panel | `results/causal_modelling/factor1_current/` | scripts/runners/moon_current_20261222.sh; this is the fit Figure S12A, Figure S12C and Table S17 show, and the renderer's default when MOON_MS_FIT_ROOT is unset. Aurelien's frozen 138/177-edge expanded fit is the superseded one |

**Command examples** (not executed by this documentation audit):

No-write mapping check using retained expanded graph/resources.

```sh
python3 scripts/moon/ancillary/prepare_expanded_factor1_mapping.py --validate-only
```

Full-fit gate; currentdecoupleR mismatch blocks.

```sh
Rscript scripts/moon/ancillary/run_expanded_factor1_tf_to_lipid.R --mode=expanded --validate-only
```

Check saved fit/commit and lower-cutoff grid; no scores or writes.

```sh
Rscript scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R --fit=COMPLETED_FIT_DIR --output=NEW_DIRECTORY --layer-consistent --validate-only
```

**Important distinctions:**

- Order:baseprior+selectedseeds→targetaudit/catalogue→expandedprior→mapping→optionalV2policy→fit→lower-thresholdreextraction→evidence/routeexport.
- Preferredconservativebehavior requires explicit no_generic_substrate, V2edgeCSV and --layer-consistent; not a default invocation.
- --alias-complete alone still targets existingV1policy filenames; supply three fresh outputpaths if regeneratingV2.
- Default fit outputsubdirs expanded/frozen_control differ from saved expanded_inputs/frozen_inputs_control and namedcurrency runs.

**Code checked:** [scripts/pkn/build_expanded_lipid_rules.py](../scripts/pkn/build_expanded_lipid_rules.py), [scripts/moon/ancillary/prepare_expanded_factor1_mapping.py](../scripts/moon/ancillary/prepare_expanded_factor1_mapping.py), [scripts/moon/ancillary/build_currency_traversal_policy.py](../scripts/moon/ancillary/build_currency_traversal_policy.py), [scripts/moon/ancillary/run_expanded_factor1_tf_to_lipid.R](../scripts/moon/ancillary/run_expanded_factor1_tf_to_lipid.R), [scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R](../scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R), [scripts/moon/config/factor1_tf_to_lipid_expanded_species.json](../scripts/moon/config/factor1_tf_to_lipid_expanded_species.json), [scripts/moon/ancillary/build_current_factor1_inputs.R](../scripts/moon/ancillary/build_current_factor1_inputs.R), [scripts/moon/config/factor1_current_expanded_species.json](../scripts/moon/config/factor1_current_expanded_species.json), [scripts/moon/config/factor1_current_tf_to_lipid.json](../scripts/moon/config/factor1_current_tf_to_lipid.json).


## Workflow MOON_MANUSCRIPT

**Factor 1 manuscript routes and cutoff/depth replay — Optional manuscript replay with shipped fit states and fixed scores**

Render Figures S12A and S12C and export Table S17 using the frozen expanded MOON TF-to-lipid fits.

**Entry:** `scripts/moon/ancillary/render_factor1_manuscript_panels.R`

**Manuscript sections** — [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b)

**Manuscript references** — [Figure S12A](../results/current_panels.md#figs12a), [Figure S12C](../results/current_panels.md#figs12c), [Table S17](../results/current_panels.md#tables17).

**Validation:** Replays 330 valid cutoff pairs and compares four saved counts per pair, exact signed selected networks at both depths, node-score provenance and paths to all three PA endpoints.

**Writes / overwrite behavior:** Publishes from a sibling staging directory to a fresh destination outside the approved and legacy release roots.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Completed four- and six-layer expanded Factor 1 states and prepared inputs<br>Testes-positive Factor 1 inputs and converged original-ID scores on the V2 currency-filtered graph. | `results/causal_modelling/factor1_tf_to_lipid_expanded_species/currency_v2_expanded_layers{4,6}/{completed_manifest.json,run_state.rds,analysis_inputs.rds}` | MOON_EXPANDED<br>re-extract or validate-only | Shipped in Git<br> |
| Frozen adjacent-layer grid and selected raw and labelled networks<br>Exact replay references and reaction/observation identities for the display. | `results/causal_modelling/factor1_tf_to_lipid_expanded_species/currency_v2_expanded_layers{4,6}_lower_thresholds/{threshold_grid_results.csv,results_summary.json,network_SIF.csv,network_ATT.csv}`<br>`results/causal_modelling/factor1_tf_to_lipid_expanded_species/currency_v2_expanded_layers{4,6}_lower_thresholds/expanded_network_audit/network_labeled_{SIF,ATT}.csv` | MOON_EXPANDED<br>re-extract or validate-only | Shipped in Git<br> |
| FCG log2 lipidomics contrast<br>Gonadal t-statistic direction for measured lipids. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv` | 03<br>S12A colouring | Shipped in Git<br> |
| Reviewed perturbation source evidence<br>Source corrections and hypothesis ledger for the literature extension and recorded test annotations. | `docs/cosmos_factor1_ko_validation_targets.md` | MOON_KO<br>S12A annotation | Shipped in Git<br> |
| Saved extraction implementation and plotting libraries<br>Runs the repository's guarded extraction and shared devices. | `resource:cosmosR 1.21.2 at saved Git commit, igraph, ggplot2, scales, digest, jsonlite, svglite, ragg` | external<br>re-extract, validate and render | External package/resource<br>Match cosmosR to the two shipped completion manifests. The workflow plan records the version and commit. |

| Output | Location | Mode |
| --- | --- | --- |
| Figures S12A and S12C in three formats, with signed fitted-path source and annotation tables | `<moon-panel-output>/03_gonadal_sex_biased_regulatory_circuitry/{panels,source_data}/` | re-extract and render |
| Table S17, node memberships and run provenance | `<moon-panel-output>/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS17*.csv`<br>`<moon-panel-output>/run_manifest.json`<br>`<moon-panel-output>/input_sha256.csv` | re-extract and render |

**Command examples** (not executed by this documentation audit):

Reuse the existing fits, re-extract networks and export both panels and Table S17.

```sh
Rscript scripts/moon/ancillary/render_factor1_manuscript_panels.R --output=results/runs/revised_moon_panels
```

Re-extract and verify the exact sources and cutoff grid in memory.

```sh
Rscript scripts/moon/ancillary/render_factor1_manuscript_panels.R --validate-only
```

**Important distinctions:**

- Workflow 04 supplies the original Factor 1 basis through the saved completed fits.
- The four-layer 0.75/0.75 selection is the node Jaccard reference. Signed route retention is checked by internal ID at each cutoff.
- S12A marks the unscored Cebpb literature extension and the S12B transcript checks. The CSB336 enzyme lipid readouts have arrived and annotate the fitted edges; an edge is drawn only where the fit scores it, never because it was tested.

**Code checked:** [scripts/moon/lib/manuscript_panel_data.R](../scripts/moon/lib/manuscript_panel_data.R), [scripts/moon/lib/manuscript_panel_plots.R](../scripts/moon/lib/manuscript_panel_plots.R), [scripts/moon/moon_safe_helpers.R](../scripts/moon/moon_safe_helpers.R), [scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R](../scripts/moon/ancillary/reextract_expanded_factor1_thresholds.R), [scripts/reports/manuscript_panel_io.R](../scripts/reports/manuscript_panel_io.R), [tests/test_moon_manuscript_route.R](../tests/test_moon_manuscript_route.R).


## Workflow MOON_KO

**Reviewed KO validation proposal and optional expression audit — Optional no-fit evidence/proposal branch; raw-count regeneration needs local inputs.**

Export reviewed target/path priorities separately from actual-count feasibility evidence.

**Entry:** `scripts/moon/ancillary/audit_factor1_ko_expression.R`; `scripts/moon/ancillary/propose_factor1_ko_validation.py`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b)

**Manuscript references** — [Figure S12A](../results/current_panels.md#figs12a).

**Supporting role** — Candidate perturbation prioritization and expression audits support follow-up design for the causal branch. See [section 03](../results/current_panels.md#section-03).

**Validation:** Expression --validate-only performs its actual count/metadata checks and still needs local raw count inputs; proposal --validate-only checks reviewed paths/graph/source/expression without exporting. Neither fitsMOON.

**Writes / overwrite behavior:** Fresh proposal/expression output required; existing nonempty destinations refused.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Expanded selected networks/mapping<br>Four/six-layer frozen networks and mapped endpoint identities | `results/causal_modelling/factor1_tf_to_lipid_expanded_species/` | MOON_EXPANDED<br>proposal/expression context | Shipped in Git<br>Retained selected outputs ship. |
| Review and source metadata<br>Reviewed exclusions,hypotheses,ranking and source identities | `support/cosmos_mouse/factor1_ko_validation_review.json`<br>`support/cosmos_mouse/ko_validation_literature_sources.json` | curated<br>proposal | Shipped in Git<br>Shipped; no graph mutation or automatic causal intervention inference. |
| Original count evidence<br>Actual whole-cell FCG counts and historical culture controls; factor values remain separate | `data/RNA/cell_type_counts/fcg_cell_types/counts.csv`<br>`miscellaneous/older_inputs/legacy_rna/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv` | external<br>expression-audit regeneration | Mixed: some files are local-only<br>FCGSeuratobject andcultureCSV arelocal-only; seven publictransports do not replace whole-cell FCG counts. |
| Retained expression audit<br>Reusable count-derived feasibility table | `results/causal_modelling/factor1_ko_validation_targets/expression_audit/gene_expression.csv` | frozen<br>proposal only | Shipped in Git<br>Shipped; proposal need not rerun raw-count audit. |
| Frozen factor annotations<br>FullprecisionFactor1values shown separately from actualcounts | `miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds` | frozen<br>expression audit | Shipped in Git<br>Included compact active-model dependency. |

| Output | Location | Mode |
| --- | --- | --- |
| Prioritization/path exports | `results/causal_modelling/factor1_ko_validation_targets/alternating_prioritization/` | default existing; fresh output |
| Expression audit | See mode notes | default temporary or explicit fresh output |

**Command examples** (not executed by this documentation audit):

No-write checks; requires local original FCG/culture counts.

```sh
Rscript scripts/moon/ancillary/audit_factor1_ko_expression.R --validate-only
```

Validate retained proposal inputs without model fit/output.

```sh
python3 scripts/moon/ancillary/propose_factor1_ko_validation.py --validate-only
```

**Important distinctions:**

- This proposal consumes expanded sensitivities, not solely the baseline388edge graph.
- Archived proposalPDF is local-only; frozen READMEoldlink is not a public download.
- Raw count audit and reviewedproposal exports are different rerun scopes.

**Code checked:** [scripts/moon/ancillary/audit_factor1_ko_expression.R](../scripts/moon/ancillary/audit_factor1_ko_expression.R), [scripts/moon/ancillary/propose_factor1_ko_validation.py](../scripts/moon/ancillary/propose_factor1_ko_validation.py), [support/cosmos_mouse/factor1_ko_validation_review.json](../support/cosmos_mouse/factor1_ko_validation_review.json).


## Workflow MOON_LIPID_TO_TF

**Exact-mapped lipid→TF hypotheses — Active optional branch; main entry produces coarsegrid, not every retained refinement/export.**

Fit original-direction regulatory/precursor feasibility policies; optionalph73 remains separate.

**Entry:** `scripts/moon/run_factor1_lipid_to_tf.R`; `scripts/moon/ancillary/refine_lipid_tf_thresholds.R`; `scripts/moon/ancillary/audit_lipid_tf_scores.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Expanded-prior and reciprocal-direction analyses support the causal investigation. The December MOON panels replay the expanded TF-to-lipid four- and six-layer fits. See [section 03](../results/current_panels.md#section-03).

**Validation:** Main --validate-only checks frozen software/observations before coverage fitting; it does not run every later ancillary/export check. Refinement reuses scores; score audit computes diagnostic scores on saved graphs (not a new coherence fit).

**Writes / overwrite behavior:** Main/refinement/selected export require fresh directories; no automatic overwrite.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Frozen observations/contract<br>Exact lipid inputs,TF observations,RNA coherence,softwarepin | `miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_lipid_node_mapping.csv`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_hepatocyte_tf_activities_mapped.csv`<br>`scripts/moon/config/factor1_tf_to_lipid.json` | frozen<br>fit/coverage | Shipped in Git<br>Included; forward config used as dependency contract, not a forward-run call. |
| Original and optional normalized priors<br>Original PKN plus --include-ph73 curated sensitivity | `results/causal_modelling/cosmos_mouse_pkn/` | PKN<br>fit/coverage/export | Shipped in Git<br>Retained resources/evidence ship. |

| Output | Location | Mode |
| --- | --- | --- |
| Coarse fitting/extraction | `results/causal_modelling/factor1_lipid_to_tf/` | default existing; fresh --output |
| Refinement/export | `results/causal_modelling/factor1_lipid_to_tf/refinement/` | separate ancillary extraction from saved fits |
| Score diagnostics | `results/causal_modelling/factor1_lipid_to_tf/score_audit/` | separate recomputation on final graphs |

**Command examples** (not executed by this documentation audit):

Input/software check; current pin blocks.

```sh
Rscript scripts/moon/run_factor1_lipid_to_tf.R --validate-only --include-ph73
```

Fit explicit original+normalized sensitivities after setup.

```sh
Rscript scripts/moon/run_factor1_lipid_to_tf.R --include-ph73 --output=results/runs/moon_lipid_to_tf
```

Refine saved coarsefits and materialize reviewed candidate; no refit.

```sh
Rscript scripts/moon/ancillary/refine_lipid_tf_thresholds.R --results=results/runs/moon_lipid_to_tf
```

**Important distinctions:**

- Config: scripts/moon/config/factor1_lipid_to_tf.json.
- No PKN edge reversal. Main does not automatically perform refinement or final-score audit.
- Omitting --include-ph73 preserves original-prior negative policies; later refinement is not needed for those no-route results.

**Code checked:** [scripts/moon/run_factor1_lipid_to_tf.R](../scripts/moon/run_factor1_lipid_to_tf.R), [scripts/moon/config/factor1_lipid_to_tf.json](../scripts/moon/config/factor1_lipid_to_tf.json), [scripts/moon/ancillary/refine_lipid_tf_thresholds.R](../scripts/moon/ancillary/refine_lipid_tf_thresholds.R), [scripts/moon/ancillary/audit_lipid_tf_scores.R](../scripts/moon/ancillary/audit_lipid_tf_scores.R).


## Workflow MOON_RELAXED

**Relaxed regulatory lipid→TF sensitivity — Active optional sensitivity; distinct from original-prior lipid→TF and selected baseline.**

Separate direct-regulatory conditional mapping/scoring analysis using directional STITCH.

**Entry:** `scripts/moon/run_factor1_lipid_to_tf_relaxed.R`; `scripts/moon/ancillary/search_factor1_lipid_to_tf_relaxed_parameters.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Expanded-prior and reciprocal-direction analyses support the causal investigation. The December MOON panels replay the expanded TF-to-lipid four- and six-layer fits. See [section 03](../results/current_panels.md#section-03).

**Validation:** --validate-only checks exact pinned packages/source hashes,selected reference and direct-graph inputs without fit/writes; currentdecoupleR pin fails. Candidate/evidence audits are separate commands.

**Writes / overwrite behavior:** Selected and search outputs refuse existing nonempty directories.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Directional prior<br>Direct chemical→protein +protein prior | `results/causal_modelling/cosmos_mouse_pkn_stitch_directional/pkn_exploratory_stitch_directional.rds` | PKN<br>selected fit/search | Shipped in Git<br>Retained overlay ships; large rawSTITCH files are rebuild-only prerequisites. |
| Frozen factor/mapping/reference<br>Conditional feature/chemical assignments and selected saved comparator | `miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds`<br>`results/causal_modelling/factor1_relaxed_lipid_regulatory_mapping/`<br>`miscellaneous/older_results/causal_modelling/factor1_lipid_to_tf_relaxed_regulatory/runs/direct_strong_tfs_pruning4_layers4/run_state.rds`<br>`miscellaneous/older_results/causal_modelling/factor1_lipid_to_tf_relaxed_regulatory/score_layer_constrained/solutions/direct_strong_tfs_pruning4_layers4__p0.5__s0.5/` | frozen<br>fit/export/reference | Shipped in Git<br>Required compact states,ledgers and current evidence ship. |

| Output | Location | Mode |
| --- | --- | --- |
| Selected sensitivity | `results/causal_modelling/factor1_lipid_to_tf_relaxed/` | default existing; fresh output |
| Parameter search | `results/causal_modelling/factor1_lipid_to_tf_relaxed_parameter_search/` | separate search entry/config |

**Command examples** (not executed by this documentation audit):

No-write prerequisites; currentdecoupleR pin blocks.

```sh
Rscript scripts/moon/run_factor1_lipid_to_tf_relaxed.R --validate-only
```

New selected sensitivity fit after environment provisioning.

```sh
Rscript scripts/moon/run_factor1_lipid_to_tf_relaxed.R --output=results/runs/moon_relaxed
```

**Important distinctions:**

- Config: scripts/moon/config/factor1_lipid_to_tf_relaxed.json; searchconfigseparate.
- Unlike the stale older README claim, this active configuration DOES use the STITCH overlay.
- Candidate chemical topology seeds and post-score abundance-sign annotations are not receptor perturbations or independent TF validation.

**Code checked:** [scripts/moon/run_factor1_lipid_to_tf_relaxed.R](../scripts/moon/run_factor1_lipid_to_tf_relaxed.R), [scripts/moon/lib/relaxed_lipid_tf.R](../scripts/moon/lib/relaxed_lipid_tf.R), [scripts/moon/config/factor1_lipid_to_tf_relaxed.json](../scripts/moon/config/factor1_lipid_to_tf_relaxed.json), [scripts/moon/config/factor1_lipid_to_tf_relaxed_parameter_search.json](../scripts/moon/config/factor1_lipid_to_tf_relaxed_parameter_search.json).


## Workflow MOON_TF_TO_LIPID

**Selected TF→lipid replay — Active optional branch; saved result/reference checks available; current full-fit software gate fails.**

Refit selected baseline from frozen mapped factor inputs and compare it with the original selected result.

**Entry:** `scripts/moon/run_factor1_tf_to_lipid.R`; `scripts/moon/ancillary/validate_frozen_archives.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Expanded-prior and reciprocal-direction analyses support the causal investigation. The December MOON panels replay the expanded TF-to-lipid four- and six-layer fits. See [section 03](../results/current_panels.md#section-03).

**Validation:** Main --validate-only enforces exact package/commit/input contracts, reads prerequisites and stops before scoring/writes. Saved-artifact validator instead re-extracts from retained main+relaxed fits; default prints only, optional --output=NEW_JSON writes report.

**Writes / overwrite behavior:** Nonempty fit output refused; saved-artifact validator refuses existing report filename.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Full-precision factor observations<br>TF activities,lipid weights,RNA coherence and mapping | `miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_inputs.rds`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_pilot/inputs/factor1_lipid_node_mapping.csv` | frozen<br>fit/reference replay | Shipped in Git<br>Mandatory compact archived states are included via active_frozen_dependencies.json; not regenerated by17. |
| Base PKN and provenance<br>Signed prior plus node/edge/reaction evidence | `results/causal_modelling/cosmos_mouse_pkn/` | PKN<br>fit/export | Shipped in Git<br>Retained resource ships; no builder call by main runner. |
| Selected reference states<br>Exact saved scores,compression,graph and selectedsolution | `miscellaneous/older_results/causal_modelling/cosmos_factor1_parameter_search/runs/radius6_depth4_compressed/`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_parameter_search/topology_radius_6/compressed/compression.rds`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_compressed_review/threshold_search/C03/network_SIF.csv`<br>`miscellaneous/older_results/causal_modelling/cosmos_factor1_compressed_review/score_retention/radius6_depth4_compressed_scores_all.csv` | frozen<br>reference comparison | Shipped in Git<br>Minimal required files ship; remaining exploratory archive payloads can be ignored/local. |

| Output | Location | Mode |
| --- | --- | --- |
| Selected fit,exports | `results/causal_modelling/factor1_tf_to_lipid/` | default already populated; fresh --output required for rerun |

**Command examples** (not executed by this documentation audit):

No-write full-fit prerequisites; currently blocked at decoupleR pin.

```sh
Rscript scripts/moon/run_factor1_tf_to_lipid.R --validate-only
```

Saved hashes/reference/extraction checks; no fit or new scoring.

```sh
Rscript scripts/moon/ancillary/validate_frozen_archives.R
```

New fit/export only after pinned environment is provisioned.

```sh
Rscript scripts/moon/run_factor1_tf_to_lipid.R --output=results/runs/moon_selected_replay
```

**Important distinctions:**

- Config: scripts/moon/config/factor1_tf_to_lipid.json.
- Requires cosmosR1.21.2 commitb2ed195738479c4ad204cace37fd11ae2fd02bb8,decoupleR2.17.0,igraph2.3.3,jsonlite2.0.0.
- Installed metadata18Nov2026 hasdecoupleR2.9.7; this blocks full-fit validation without invalidating saved artifact checks.
- Does not run04,PKN builders or17; no expanded-marker RNA dependency.

**Code checked:** [scripts/moon/run_factor1_tf_to_lipid.R](../scripts/moon/run_factor1_tf_to_lipid.R), [scripts/moon/lib/workflow.R](../scripts/moon/lib/workflow.R), [scripts/moon/config/factor1_tf_to_lipid.json](../scripts/moon/config/factor1_tf_to_lipid.json), [scripts/moon/ancillary/validate_frozen_archives.R](../scripts/moon/ancillary/validate_frozen_archives.R), [docs/provenance/active_frozen_dependencies.json](../docs/provenance/active_frozen_dependencies.json).


## Workflow PKN

**Base PKN and separate directional overlay — Optional resource generation; retained priors/evidence ship; full source rebuild has additional packages/raw prerequisites.**

Build/audit signed prior resources separately from omic scoring.

**Entry:** `scripts/pkn/run_build.py`; `scripts/pkn/build_stitch_directional.py`; `scripts/pkn/validate_export.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Builds the mouse prior and directional overlay used by the optional Factor 1 replay and sensitivities. See [section 03](../results/current_panels.md#section-03).

**Validation:** validate_export.R --validate-only checks existing signed CSV graphs against installed COSMOS cleaner without conversion/writes. It is not a MOON/software-version full-fit gate.

**Writes / overwrite behavior:** run_build.py can overwrite its fixed base directory; no --validate-only/help parser. Overlay builder requires empty/new output. Default validate_export writes RDS and validation/session records.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Frozen source snapshots<br>Mouse-GEM,Rhea,regulation,SwissLipids,LINEX identity/reaction resources | `support/cosmos_mouse/raw/`<br>`results/causal_modelling/cosmos_pkn_audit/raw/` | frozen<br>base build | Shipped in Git<br>Retained base snapshots ship; do not infer that every optional upstream download ships. |
| Study feature inputs<br>Measured lipid DA/catalogue | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gonade_type_ttop.csv` | 03<br>base mapping | Shipped in Git<br>Shipped saved output, frozen: an older Workflow 03 fit (773 lipids at FDR < 0.05 vs 648 in the canonical ttop_full_list.RData) that no current workflow writes. Its SHA256 is recorded in results/causal_modelling/cosmos_mouse_pkn/mapping_metadata.json; use it only as the PKN feature universe, not for counts. |
| MOFA selected-feature context<br>Factor1 feature selection context | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/gene_lipid_correlations_factor1.csv` | 04<br>base mapping | Shipped in Git<br>Shipped saved output; builder does not invoke04. |
| Large directional STITCH downloads<br>Raw acting-partner/action/link evidence | `support/cosmos_mouse/raw/stitch_actions_10090_v5.0.tsv.gz`<br>`support/cosmos_mouse/raw/stitch_links_detailed_10090_v5.0.tsv.gz` | external<br>overlay rebuild only | Local-only; restore or regenerate<br>Local-only/ignored; source URLs+hashes retained. Existing overlay consumers do not need rawdownloads. |

| Output | Location | Mode |
| --- | --- | --- |
| Base resource | `results/causal_modelling/cosmos_mouse_pkn/` | base generation; fixed destination |
| Audit cache | `results/causal_modelling/cosmos_pkn_audit/` | retained source evidence |
| Directional overlay | `results/causal_modelling/cosmos_mouse_pkn_stitch_directional/` | separate builder; new empty output |

**Command examples** (not executed by this documentation audit):

No-fit/no-write validation of retained base CSV exports.

```sh
Rscript scripts/pkn/validate_export.R --validate-only
```

Full resource rebuild in fixed directory; never use as a no-write preflight.

```sh
python3 scripts/pkn/run_build.py
```

Separate overlay rebuild; requires local rawSTITCH files.

```sh
python3 scripts/pkn/build_stitch_directional.py --output=NEW_EMPTY_DIRECTORY
```

**Important distinctions:**

- Base order: build_mouse_gem→build_rhea_lipid_reactions→build_lipid_regulation→map_lipids→build_lipid_rules→assemble_mouse_pkn→audit_mouse_pkn→validate_export.R→write_build_manifest.
- Base runner does not call overlay/expanded builders or fitMOON.
- Python pygoslin/pinned dependencies and RcosmosR/jsonlite are separate setup requirements.

**Code checked:** [scripts/pkn/run_build.py](../scripts/pkn/run_build.py), [scripts/pkn/map_lipids.py](../scripts/pkn/map_lipids.py), [scripts/pkn/build_stitch_directional.py](../scripts/pkn/build_stitch_directional.py), [scripts/pkn/validate_export.R](../scripts/pkn/validate_export.R).


## Workflow 33

**Hormone replacement zonation and programme — Executable; verified run 17 December 2026**

Test whether testosterone or estradiol restore sex-biased liver zonation after gonadectomy, whether the 173 Figure 5 sex-polarised zonation genes reproduce in that independent cohort, and whether the hormones induce the Figure 2-3 regulatory programme zonally (manuscript Results sections 3 and 5; Figures 5G, 5H and S5E).

**Entry:** `scripts/workflows/33_gdx_hormone_zonation.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Manuscript references** — [Figure S5E](../results/current_panels.md#figs5e), [Figure S17C](../results/current_panels.md#figs17c).

**Validation:** --validate-only stops unless the 38-mouse hormone fit gives 14,149 genes and 57 sham sex-biased zonation genes, the 22-mouse vehicle fit (rule B) gives 12,883 genes, 22 mice and 99 sham sex-biased zonation genes, the male and female restoration rho (-0.871 from the vehicle fit, +0.779 and +0.606 from the hormone fit) and the Figure 5 replication (160 genes, rho 0.686 and 0.594) reproduce; writes nothing. The programme section additionally stops unless the hepatocyte refit still gives 14,959 genes and 902 sham sex-biased genes, and hz_fig5 stops if the Table S27 polarity convention changes.

**Writes / overwrite behavior:** Refuses an existing output directory and any path under results/current, results/figure_panels, data or scripts.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Hormone-cohort zone pseudobulk counts<br>Paired pericentral/periportal pseudobulks, 76 profiles from 38 mice in eight groups. | `data/RNA/cell_type_counts/gdx_hormone_zonation/counts.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_zonation/profiles.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_zonation/manifest.json` | 00c<br>all | Shipped in Git<br>Tracked; exported and round-trip verified by scripts/maintenance/export_cell_type_counts.R. |
| Vehicle-cohort zone pseudobulk counts<br>Paired pericentral/periportal pseudobulks of the 22 vehicle mice, 44 profiles. Supplies the two rule-B sham-versus-gonadectomy rows of Figure S17C and their sham sex axis. | `data/RNA/cell_type_counts/gdx_zonation/counts.csv`<br>`data/RNA/cell_type_counts/gdx_zonation/profiles.csv`<br>`data/RNA/cell_type_counts/gdx_zonation/manifest.json` | 00c<br>all | Shipped in Git<br>Tracked; exported and round-trip verified by scripts/maintenance/export_cell_type_counts.R. The original alignment of the cohort, as gdx_cell_types. |
| Hormone-cohort cell-type pseudobulk counts<br>Whole-cell-type pseudobulks of the same mice; only Hepatocytes are used. Refits Table S10a. | `data/RNA/cell_type_counts/gdx_hormone_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_cell_types/profiles.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_cell_types/manifest.json` | 00c<br>all | Shipped in Git<br>Tracked. A different cohort from gdx_cell_types, which holds the 22 vehicle mice only. |
| Figure 5 sex-polarised zonation genes<br>The 173 genes of Figure 5A-B (manuscript Table S27), tested in the gonadectomy cohort. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| FCG sex fit, MOFA weights and TF regulons<br>Reference gonadal sex programme: FCG hepatocyte sex t, MOFA Factor 1 gene and TF weights, ULM regulons. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/main_model_RNA_lipid_weight.RData`<br>`support/TF_regulons.RData` | 02<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Zonation, replication and programme tables | `<output>/tables/TableS10c_hormone_replacement_zonation.csv`<br>`<output>/tables/zonation_restoration.csv`<br>`<output>/tables/zonation_amplitude.csv`<br>`<output>/tables/fig5_zonation_replication.csv`<br>`<output>/tables/fig5_zonation_genes.csv`<br>`<output>/tables/hormone_zonation_statistics.csv`<br>`<output>/tables/hormone_zonation_regression_values.csv`<br>`<output>/tables/programme_factor1.csv`<br>`<output>/tables/programme_tf_activity.csv`<br>`<output>/tables/programme_tf_scores.csv` | --output |
| Panels | `<output>/panels/FigureS17C.pdf`<br>`<output>/panels/FigureS5E.pdf` | --output (skipped by --no-panels) |
| Published 17 December 2026 run | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/hormone_zonation/` | promoted copy |

**Command examples** (not executed by this documentation audit):

Recomputes and checks; writes nothing.

```sh
Rscript scripts/workflows/33_gdx_hormone_zonation.R --validate-only
```

Writes the tables and the three panels (about 3 min).

```sh
Rscript scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/workflow33_hormone_zonation_DATE
```

**Important distinctions:**

- The zone profiles were written by Workflow 00c in December 2026 and read by no analysis until this workflow.
- Group sizes are 3-6 mice, so the aggregate correlations carry the result; only one gene reaches FDR < 0.05 in any hormone arm. Do not report per-gene counts from the hormone arms.
- Factor 1 induction is equal in both zones (pericentral +0.233, periportal +0.216 for male GDX + T), so the programme result belongs with Figure 3, not Figure 5.
- zon_m_gdx and zon_f_gdx share the sham group with the sham sex axis, which inflates their |rho|; the hormone contrasts share no group with it. Those two rows are fitted on all 22 vehicle mice (rule B) and the four hormone rows on 38 (rule A); each row's rho is measured against the sham sex axis of its own fit, and the fit and n_mice columns say which.

**Code checked:** [scripts/workflows/33_gdx_hormone_zonation.R](../scripts/workflows/33_gdx_hormone_zonation.R), [scripts/core/hormone_zonation_panels.R](../scripts/core/hormone_zonation_panels.R), [scripts/core/cell_type_counts.R](../scripts/core/cell_type_counts.R), [scripts/maintenance/export_cell_type_counts.R](../scripts/maintenance/export_cell_type_counts.R).


## Workflow 34

**Acyl chain-length signature across cohorts — Executable; verified run 18 December 2026 (results/runs/chain_length_cohorts_20261218), re-validated 23 December 2026 with --validate-only after the lipid deduplication: every CL_EXPECTED guard and both reproduction checks pass on the current tables**

Test whether the acyl chain-length signature of gonadal sex (Figures 1 and 2, panels S8A/B) reproduces under gonadectomy and hormone replacement (csb177) and whether it is gonadal rather than X-chromosomal (XO vs XX), including the C22 N-acyl claim (reviewer letter, chain-length and C22 paragraphs). Transcriptomic counterpart is Workflow 27.

**Entry:** `scripts/workflows/34_chain_length_cohorts.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Reviewer-letter support: the acyl chain-length signature of gonadal sex, and the C22 N-acyl result, retested in the gonadectomy and hormone-replacement cohort (csb177) and against X-chromosome dosage (XO vs XX). Reuses the published chain parsing of scripts/figures/figure_s11.R and reproduces the S8A/B table before comparing cohorts. No panel or supplementary table of its own; saved run in results/runs/chain_length_cohorts_20261218 with its REPORT.md. Transcriptomic counterpart is Workflow 27. See [section 01](../results/current_panels.md#section-01), [section 03](../results/current_panels.md#section-03).

**Validation:** Stage 1 re-derives the published FCG chain table from ttop_full_list and compares all 146 chains with FigS11AB_acyl_chain_sex_bias.csv column by column, and asserts that the SE/SL and >26-carbon filters leave the FCG lipidome unchanged. Stage 4 reproduces the three saved FCG structural coefficients to 1e-8. CL_EXPECTED holds the quoted species and status counts and the four species-level correlations (-0.687, +0.526, +0.518, +0.035; the first and third moved from -0.511 and +0.419 when those two contrasts of Table S10b moved to the rule-B fit of all 22 vehicle mice); any change stops the workflow with the old and new value. Stage 5 asserts that C22 is still the only male-leaning N-acyl length in FCG.

**Writes / overwrite behavior:** Writes only under --output, and nothing at all under --validate-only; a full rerun requires a fresh directory.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG lipidomics fit (reference effect)<br>Testes vs Ovaries moderated t, 1,069 species from 43 mice. The reference effect and the stage 1 validation input. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>all | Shipped in Git<br>Tracked. |
| Hormone-replacement lipidomics fit<br>csb177 moderated t for seven contrasts over 1,129 species, 38 mice in eight groups. Fitted by scripts/figures/figure_s8.R; not refitted here. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS10b_hormone_replacement_lipids.csv` | 19<br>all | Shipped in Git<br>Tracked. |
| XO vs XX lipidomics fit<br>XO vs XX female moderated t, 799 species, 14 vs 10 females. No lipid reaches BH FDR < 0.05. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS5.csv` | 19<br>all | Shipped in Git<br>Tracked. |
| Hormone-cohort lipidomics roster<br>Sample to mouse to group map; supplies the eight group sizes used for the power statement. | `data/cohorts/gdx_hormone_replacement/lipidomics_samples_used.csv` | 19<br>all | Shipped in Git<br>Tracked. |
| Published FCG class enrichment<br>The eight classes with p < 0.05 are the eight the manuscript calls; read from here rather than hard-coded. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv` | 03<br>all | Shipped in Git<br>Tracked. |
| Published FCG chain table (validation target)<br>The 146-chain table written by scripts/figures/figure_s11.R. Stage 1 must reproduce it column by column. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/figure_script_source_data/FigS11AB_acyl_chain_sex_bias.csv` | frozen<br>all | Shipped in Git<br>Tracked. Written by scripts/figures/figure_s11.R and reused frozen as a validation target. The panels are now S8A/B; the file keeps its older name, and the workflow accepts either. |
| Published FCG structural coefficients (validation target)<br>Saved within-class carbon-number coefficients; stage 4 must reproduce all three to 1e-8. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipid_only_chain_length_effects.csv` | 06<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Per-chain statistics and coverage | `<output>/tables/chain_statistics_all_contrasts.csv`<br>`<output>/tables/chain_statistics_median_centred.csv`<br>`<output>/tables/chain_coverage.csv`<br>`<output>/tables/chain_coverage_by_class.csv` | --output |
| Comparison with the FCG gonadal effect | `<output>/tables/comparison_species_level.csv`<br>`<output>/tables/comparison_with_fcg_gonadal.csv`<br>`<output>/tables/comparison_median_centred.csv`<br>`<output>/tables/global_shift_diagnostic.csv` | --output |
| Class level and within-class structure | `<output>/tables/class_level_tests.csv`<br>`<output>/tables/class_level_correlation.csv`<br>`<output>/tables/class_eight_called.csv`<br>`<output>/tables/within_class_structure.csv`<br>`<output>/tables/within_class_regions.csv` | --output |
| C22 N-acyl result and required sample size | `<output>/tables/c22_nacyl_by_length.csv`<br>`<output>/tables/c22_summary.csv`<br>`<output>/tables/c22_power.csv`<br>`<output>/tables/sphingolipid_nacyl_by_length.csv` | --output |
| Figures | `<output>/figures/figure1_per_chain_by_contrast.pdf`<br>`<output>/figures/figure1_per_chain_by_contrast.png`<br>`<output>/figures/figure2_nacyl_length_by_contrast.pdf`<br>`<output>/figures/figure2_nacyl_length_by_contrast.png` | --output |

**Command examples** (not executed by this documentation audit):

Recomputes everything, runs both reproduction checks and every CL_EXPECTED guard; writes nothing.

```sh
Rscript scripts/workflows/34_chain_length_cohorts.R --validate-only
```

Writes the 17 tables and the two figures (under a minute).

```sh
Rscript scripts/workflows/34_chain_length_cohorts.R --output=results/runs/chain_length_cohorts_DATE
```

**Important distinctions:**

- There is no standalone gonadectomy lipidomics cohort in the repository. GDX vs sham exists only as the vehicle arms inside csb177 (m_g_v 4 vs m_s_v 4; f_g_v 5 vs f_s_v 6), so the gonadectomy and hormone contrasts share mice and vehicle controls and are not independent replications.
- No limma fit is computed here. Mode aggregation, internal-standard removal, QC-based deduplication and log2 were applied when the saved fits were made, so per-step feature counts cannot be recovered from this workflow.
- TIC normalisation makes abundances compositional. Female gonadectomy displaces 79.7% of the lipidome one way (signed-rank p = 3.5e-101), so sign-agreement percentages for that contrast largely restate the displacement; Spearman is rank-based and unaffected, and the median-centred tables show the difference.
- Group sizes are 3-6 mice per hormone arm and the per-chain correlations rest on 10 N-acyl chains. Quote the species-level correlation alongside. c22_power.csv gives the n per group needed at the observed effect size: 5 and 6 for the sham sex effect and male castration, 475 for the testosterone arm.
- The female arms are underpowered (49-271 per group), not negative. Do not report them as nulls.
- Three results do not reproduce and are recorded as failures in the run REPORT.md: the class-level correlation (Cer and HexCer run male in the csb177 shams), the within-class carbon and double-bond regressions (only BMP survives correction in FCG itself), and the TG 50:3 region. The SM 40:2 region does reproduce and moves with androgen.
- SE and SL classes and glycerolipid tokens above 26 carbons (TG estolide branches) are excluded so the cohorts stay comparable with the FCG reference; stage 1 only exercises the FCG lipidome, so changing those constants will not be caught there.

**Code checked:** [scripts/workflows/34_chain_length_cohorts.R](../scripts/workflows/34_chain_length_cohorts.R), [scripts/core/chain_decomposition.R](../scripts/core/chain_decomposition.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R).


## Workflow 35

**Knockdown x network cross-scoring (revision control, Task 1) — Executable; verified run 19 December 2026 (results/revision_controls/task01_knockdown_cross_scoring, 10,000 permutations, seed 20261219)**

Quantify how gene-specific the siRNA lipid responses are. The round-2 round was designed against both the Figure 3 network (Cyp2b9, Cyp2c38, Cyp2d9) and the Figure 5 network (Mtmr11, Sult3a1), so each gene is scored against every gene set in both, the 5 x 5 design matrix takes each column from the network that nominated that gene, and the own-gene cell is tested against a lipid-label permutation null in its design network. Answers the specificity concession in the Results and the reviewer question behind it.

**Entry:** `scripts/workflows/35_knockdown_network_cross_scoring.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control: how gene-specific the siRNA lipid responses are. The round-2 round was designed against both the Figure 3 network (Cyp2b9, Cyp2c38, Cyp2d9) and the Figure 5 network (Mtmr11, Sult3a1); each knockdown is cross-scored against all 766 global and all 173 sex-polarised zonation gene-lipid sets, the 5 x 5 design matrix takes each column from the nominating network, and the own-gene cell is tested against a 10,000-draw lipid-label permutation null. Recomputes the manuscript's own cross-scores and the count behind its "133 of 173 networks" statement; on the deduplicated lipid panel that count is 131 of 173, so the workflow does not reproduce the printed figure. No panel or supplementary table of its own; outputs in results/revision_controls/task01_knockdown_cross_scoring with the Task 1 section of results/revision_controls/REPORT.md. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** The closed-form ULM is compared with every tracked decoupleR score before anything else runs: 865 zonal and 3,830 global values, maximum absolute difference 8.9e-15 and 8.4e-15. A difference above 1e-6 stops the workflow. The run also asserts that every design gene has an own-gene set in the network that nominated it, so the 5 x 5 diagonal is complete. The manuscript's quoted cross-scores and its "133 of 173 networks" were written on the 1,254-feature lipidome and no longer reproduce: on the deduplicated panel the Mtmr11 set scores -7.522 under the Cyp2d9 knockdown (manuscript -7.661) and -6.646 under its own (manuscript -6.791), and the si-Mtmr11 count is 131 of 173, not 133. The manuscript needs all three corrected.

**Writes / overwrite behavior:** Writes only under --output; existing files in that directory are replaced.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Knockdown lipid limma t<br>554 lipids x 5 round-2 knockdowns; the readout the ULM regresses. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Global gene-lipid network<br>540,796 rows = 766 genes x 706 lipid targets, all of them gene-lipid. Supplies the in vivo Pearson r used as the ULM weight for Cyp2b9, Cyp2c38 and Cyp2d9. Before the lipid deduplication (Workflow 49) the same file held 636,732 rows = 769 genes x 828 targets, 635,963 of them gene-lipid; the odd target out was Uridine-5-diphosphoacetylglucosamine. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Tracked. |
| Zonal gene-lipid networks<br>Each of the 173 selected genes carries its complete 1,067-lipid correlation vector in its own gonad x zone context (1,251 before the lipid deduplication). Supplies the weights for Cyp2b9, Mtmr11 and Sult3a1. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_portal_full_SIF.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| The 173 sex-polarised zonation genes<br>Gene list and the context each gene is scored in (Testes pericentral 93, Testes periportal 39, Ovaries periportal 24, Ovaries pericentral 17). | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Tracked decoupleR scores (verification only)<br>865 and 3,830 published ULM scores. The workflow aborts unless its closed-form ULM reproduces both to 1e-6. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv` | 07<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Verification and inventory | `<output>/reproduction_check.csv`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |
| Full cross-scoring matrices | `<output>/scores_zonal_long.csv`<br>`<output>/scores_zonal_wide.csv`<br>`<output>/scores_zonal_wide_double_centred.csv`<br>`<output>/scores_global_long.csv`<br>`<output>/scores_global_wide.csv`<br>`<output>/scores_global_wide_double_centred.csv` | --output |
| Design matrix, per-network blocks and the decision table | `<output>/scores_5x5_design.csv`<br>`<output>/scores_5x5_zonal.csv`<br>`<output>/scores_5x5_global.csv`<br>`<output>/own_gene_specificity.csv`<br>`<output>/all_statistics.csv` | --output |
| Figures | `<output>/Task1_design_5x5.pdf`<br>`<output>/Task1_cross_scoring_heatmap.pdf`<br>`<output>/Task1_5x5_heatmaps.pdf` | --output |

**Command examples** (not executed by this documentation audit):

Full run: the two matrices, the decision table and both figures (about 18 minutes, dominated by the permutations).

```sh
Rscript scripts/workflows/35_knockdown_network_cross_scoring.R --output=results/revision_controls/task01_knockdown_cross_scoring --permutations=10000
```

Fast check: identical point estimates, coarser permutation p (about 20 seconds).

```sh
Rscript scripts/workflows/35_knockdown_network_cross_scoring.R --output=<fresh_dir> --permutations=200
```

**Important distinctions:**

- The round-2 experiment follows up BOTH networks and docs/workflow_plans/07_validation_experiments.md records the split: "Global candidates are Cyp2d9/Cyp2b9/Cyp2c38; zonal adaptive candidates are Sult3a1/Mtmr11 when available." The 5 x 5 design matrix therefore has a complete diagonal. Cyp2b9 also falls inside the 173 zonal genes; that arm is reported as off-design and kept out of the BH family so it cannot move the other genes' q values.
- decoupleR's ULM fits the readout on the weight vector across every feature of the matrix, with weight 0 outside the set; restricting the fit to the matched lipids instead gives a different number (Mtmr11 set, Cyp2d9 knockdown: -7.52 against -8.08). The matched-lipid variant is what Figures S9C and S9E report (Cyp2c38 -3.39, Cyp2d9 +0.72); the whole-matrix variant is what the saved validation score tables carry (-3.13, +0.51). Both are correct for what they are; do not mix them. All six values moved with the lipid deduplication; before it they were -7.66 against -8.31, -4.27 and -0.366, -4.00 and -0.46, and the Cyp2d9 pair also changed sign.
- Each permutation draw applies one lipid relabelling to all five knockdowns at once, so the between-knockdown correlation - the shared transfection response - is preserved. This workflow therefore tests gene-lipid pairing, not independence of the arms.
- Only Cyp2c38 is the most negative cell in both its row and its column of the design matrix. Cyp2d9 wins its column but not its row: its own knockdown hits the Mtmr11 Figure 5 set harder (-7.52) than the Mtmr11 knockdown does (-6.65). Mtmr11 wins its row but not its column. Cyp2b9 wins its column but not its row, Sult3a1 neither, and Sult3a1 scores positively on its own set.
- The direction of the decision rule (one-sided negative) follows the paper's own validation claim, not the permutation null. Sult3a1 and the off-design Cyp2b9 zonal arm score positively and are failures under that rule, not nulls; their two-sided p values are 0.061 and 0.089.
- Cyp2d9 is nominally null on its own Figure 3 set (+0.51, p = 0.61) and, since the lipid deduplication, fails the double-centred rule as well (one-sided permutation p = 0.059, BH q = 0.074). On the 1,254-feature lipidome it scored -0.46, p = 0.65 raw and passed at q = 2.0e-3; that pass is withdrawn and is one of the two conclusions the deduplication reversed. The other runs the other way: the Cyp2b9 design arm on the Figure 3 network now passes (q = 0.0075) where it used not to. The off-design Cyp2b9 zonal arm is unaffected and still fails.

**Code checked:** [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md), [results/revision_controls/task01_knockdown_cross_scoring/own_gene_specificity.csv](../results/revision_controls/task01_knockdown_cross_scoring/own_gene_specificity.csv).


## Workflow 35b

**Class-preserving permutation null for Workflow 35 (revision control, Task 1 sensitivity) — Executable; verified run 19 December 2026 (results/revision_controls/task01_knockdown_cross_scoring/sensitivity_class_preserving_null.csv, 10,000 draws, seed 20261219)**

Repeat the Workflow 35 own-gene specificity test with the lipid-label permutation restricted to within lipid class, and report the two nulls side by side. Lipids of the same class are correlated in both the in vivo r vector and the knockdown t vector, so a free permutation could in principle give an anti-conservative null; this run settles whether it does.

**Entry:** `scripts/workflows/35b_cross_scoring_class_preserving_null.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 1 sensitivity: the Workflow 35 own-gene permutation test repeated with the lipid relabelling restricted to within lipid class. The class-preserving null is narrower than the free one, so the reported p values are the conservative ones and all five verdicts stand. No panel or supplementary table of its own; output in results/revision_controls/task01_knockdown_cross_scoring/sensitivity_class_preserving_null.csv. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** Shares Workflow 35's closed-form ULM and its reproduction check against the tracked decoupleR scores. The point estimates (own_residual) are identical to Workflow 35's by construction; only the null changes.

**Writes / overwrite behavior:** Writes only sensitivity_class_preserving_null.csv under --output; it is placed beside the Workflow 35 results it checks and replaces any earlier copy.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Knockdown lipid limma t<br>554 lipids x 5 round-2 knockdowns; the readout the ULM regresses. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Global gene-lipid network<br>540,796 rows = 766 genes x 706 lipid targets, all of them gene-lipid. Supplies the in vivo Pearson r used as the ULM weight for Cyp2b9, Cyp2c38 and Cyp2d9. Before the lipid deduplication (Workflow 49) the same file held 636,732 rows = 769 genes x 828 targets, 635,963 of them gene-lipid; the odd target out was Uridine-5-diphosphoacetylglucosamine. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Tracked. |
| Zonal gene-lipid networks<br>Each of the 173 selected genes carries its complete 1,067-lipid correlation vector in its own gonad x zone context (1,251 before the lipid deduplication). Supplies the weights for Cyp2b9, Mtmr11 and Sult3a1. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_portal_full_SIF.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| The 173 sex-polarised zonation genes<br>Gene list and the context each gene is scored in (Testes pericentral 93, Testes periportal 39, Ovaries periportal 24, Ovaries pericentral 17). | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Tracked decoupleR scores (verification only)<br>865 and 3,830 published ULM scores. The workflow aborts unless its closed-form ULM reproduces both to 1e-6. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv` | 07<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Two-null comparison, one row per design gene | `<output>/sensitivity_class_preserving_null.csv` | --output |

**Command examples** (not executed by this documentation audit):

The saved run: free and class-preserving p and BH q for all five design genes.

```sh
Rscript scripts/workflows/35b_cross_scoring_class_preserving_null.R --output=results/revision_controls/task01_knockdown_cross_scoring --permutations=10000
```

**Important distinctions:**

- Lipid class is the token before "(" in the lipid ID: 554 lipids in 24 classes, seven of them singletons. A singleton is a fixed point under the class-preserving permutation, which is the conservative behaviour.
- Result: the class-preserving null is NARROWER than the free one (sd ratio 0.65 to 0.85), so Workflow 35's free permutation is the conservative choice, not the anti-conservative one. All five verdicts are unchanged at 0.05. The largest move is Cyp2d9, BH q 0.0020 to 0.0147, still passing.
- This is a sensitivity analysis, not a replacement: the reported p values in the Task 1 report remain Workflow 35's.

**Code checked:** [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md), [results/revision_controls/task01_knockdown_cross_scoring/sensitivity_class_preserving_null.csv](../results/revision_controls/task01_knockdown_cross_scoring/sensitivity_class_preserving_null.csv).


## Workflow 36

**Shared transfection response on the lipid side (revision control, Task 2) — Executable; verified run 19 December 2026 (results/revision_controls/task02_shared_transfection_response, 10,000 permutations, seed 20261219)**

Table S20 removed the shared transfection response from the transcript side of the knockdown experiments; the lipid side had no equivalent. This workflow measures the shared structure in both lipid readouts, removes it two ways (PC1 and the across-arm mean), and re-runs every Workflow 35 score and every stated chain test on each residualised readout under the same decision rule, so that raw and corrected are judged by the same standard.

**Entry:** `scripts/workflows/36_shared_transfection_response_lipids.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 2: the shared transfection response removed from the LIPID readouts, which Table S20 only ever removed from the transcript side. Measures the shared structure in the round-2 and five-enzyme lipid matrices, residualises each two ways (PC1 and the across-arm mean), and re-runs every Workflow 35 score and all four stated chain tests on each readout under the identical decision rule. No panel or supplementary table of its own; outputs in results/revision_controls/task02_shared_transfection_response with the Task 2 section of results/revision_controls/REPORT.md. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** Two reproduction checks run before any result is printed: the closed-form ULM against every tracked decoupleR score (865 zonal, 3,830 global) and the raw chain tests against their tracked p values. Either failing stops the workflow. The ULM, the double-centring and the permutation null are Workflow 35's, unchanged; only the readout differs, so raw and residualised verdicts are comparable by construction.

**Writes / overwrite behavior:** Writes only under --output; existing files in that directory are replaced.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Knockdown lipid limma t<br>554 lipids x 5 round-2 knockdowns; the readout Workflow 35 and Figures S9E/5F use. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Five-enzyme panel lipid effects<br>758 lipids x 5 siRNAs, column t; the readout Figures S8C and S8D and Table S15 use. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Tracked stated chain tests<br>The published Wilcoxon p values the raw recomputation must reproduce before anything else is reported. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/prespecified_chain_tests.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Global gene-lipid network<br>Supplies the in vivo Pearson r used as the ULM weight for the Figure 3 candidates. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Tracked. |
| Zonal gene-lipid networks and the selected zonation genes<br>Supply the weights for the Figure 5 candidates and the context each of the 173 genes belongs to. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Tracked decoupleR ULM scores<br>865 zonal and 3,830 global values; the closed-form ULM is checked against them before anything else runs. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv` | 07<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Verification and inventory | `<output>/reproduction_check.csv`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |
| (a) Shared structure | `<output>/round2_arm_correlations.csv`<br>`<output>/round2_pca.csv`<br>`<output>/enzyme_arm_correlations.csv`<br>`<output>/enzyme_pca.csv` | --output |
| (b) Scores on all three readouts | `<output>/scores_global_long.csv`<br>`<output>/scores_zonal_long.csv`<br>`<output>/scores_5x5_design.csv`<br>`<output>/own_gene_specificity_readouts.csv` | --output |
| (c) Stated tests and the tidy statistics | `<output>/prespecified_tests_readouts.csv`<br>`<output>/all_statistics.csv` | --output |
| Figures | `<output>/Task2_shared_structure.pdf`<br>`<output>/Task2_ulm_raw_vs_residual.pdf`<br>`<output>/Task2_prespecified_tests.pdf` | --output |

**Command examples** (not executed by this documentation audit):

Full run: both matrices, three readouts, all scores, the four chain tests and three figures (about an hour, dominated by the permutations).

```sh
Rscript scripts/workflows/36_shared_transfection_response_lipids.R --output=results/revision_controls/task02_shared_transfection_response --permutations=10000 --seed=20261219
```

Smoke run: every point estimate and both reproduction checks, with a coarse permutation p.

```sh
Rscript scripts/workflows/36_shared_transfection_response_lipids.R --output=<dir> --permutations=200
```

**Important distinctions:**

- Two residualisations are reported side by side because neither is obviously correct: PC1 removes the strongest shared direction whatever it is, the mean removes exactly what is common to all five arms. Where they disagree, that disagreement is the result.
- The task brief asks for three set tests; the repository records four (Cers6 to C16:0 N-acyl sphingolipids, Sgms1 to SM, Sgms1 to C16:0 as a negative control, and Scd1 to 16:1/18:1 glycerolipids). All four are reported and the discrepancy is flagged rather than resolved by dropping one.
- The permutation is applied to the residualised matrix, so the null is a null for the residualised statistic rather than the raw one.

**Code checked:** [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md), [results/revision_controls/task02_shared_transfection_response/own_gene_specificity_readouts.csv](../results/revision_controls/task02_shared_transfection_response/own_gene_specificity_readouts.csv), [results/revision_controls/task02_shared_transfection_response/prespecified_tests_readouts.csv](../results/revision_controls/task02_shared_transfection_response/prespecified_tests_readouts.csv).


## Workflow 37

**Within-arm dose-response on knockdown depth (revision control, Task 3) — Executable; verified run 19 December 2026 (results/revision_controls/task03_within_arm_dose_response). The result is a negative.**

Test whether a well's own residual target expression predicts the size of its lipid change, within a knockdown arm. CSB334 is the only round whose RNA-seq and lipidomics come from the same wells, so it is the only cohort that can carry the test; four stated enzyme-to-lipid pairings are taken from the repository's own chain tests and Elovl6 is skipped because it has none.

**Entry:** `scripts/workflows/37_within_arm_dose_response.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Revision control, Task 3: whether a well's own residual target expression predicts the size of its lipid change, within a knockdown arm. CSB334 is the only round whose RNA-seq and lipidomics come from the same wells, four stated enzyme-to-lipid pairings are taken from the repository's own chain tests, and Elovl6 is skipped for want of one. The result is a negative: within-arm knockdown depth varies 5 to 30 times less than the knockdown effect, every within-arm slope reverses sign, and none is distinguishable from zero. No panel or supplementary table of its own; outputs in results/revision_controls/task03_within_arm_dose_response with the Task 3 section of results/revision_controls/REPORT.md. See [section 03](../results/current_panels.md#section-03).

**Validation:** The lipid matrix and the chain-test set definitions come from scripts/core/validation_enzyme_kd.R, so the sets are the tracked ones rather than new ones. Each arm's three models and each of the four pooled estimates are reported whatever the outcome, with the interval; the two all-well models are labelled in the output as the knockdown-versus-control contrast, not as within-arm quantities, and the lme4 fit carries its singularity flag.

**Writes / overwrite behavior:** Writes only under --output; existing files in that directory are replaced.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| CSB334 salmon gene counts<br>24 wells x six arms. TMM log2 CPM per well, with every targeted transcript forced through the expression filter so no arm is lost to filtering. | `data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv` | curated<br>all | Shipped in Git<br>Tracked. |
| Enzyme-knockdown sample sheet<br>Maps each lipidomics run to its well, arm and plate block. | `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| Enzyme-knockdown lipidomics<br>758 lipids x 24 wells after ekd_merge(); log2 TIC-normalised intensities, the same matrix the tracked chain tests use. | `data/metabolomics/enzyme_kd_csb334_exp2_20261111_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>The data/ files ship in Git; the ../misc/ files are held outside Git, in the misc folder beside the repository. |

| Output | Location | Mode |
| --- | --- | --- |
| Stated sets and well-level data | `<output>/set_definitions.csv`<br>`<output>/target_expression.csv`<br>`<output>/well_level_data.csv` | --output |
| Models | `<output>/dose_response_per_arm.csv`<br>`<output>/dose_response_pooled.csv`<br>`<output>/all_statistics.csv` | --output |
| Figure and provenance | `<output>/Task3_dose_response.pdf`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |

**Command examples** (not executed by this documentation audit):

Full run: the four arms, three models each, four pooled estimates and the figure (about two minutes).

```sh
Rscript scripts/workflows/37_within_arm_dose_response.R --output=results/revision_controls/task03_within_arm_dose_response
```

**Important distinctions:**

- March and April rounds are excluded by design: their RNA-seq and lipidomics were run on different plates, so no well-level pairing exists and an arm-level average would answer a different question.
- Elovl6 is absent because it has no stated lipid set in the repository or the task brief. Choosing one after seeing the data would break the fixed-plan rule.
- The lme4 pooled fit is singular with four arms. It is reported with that flag rather than dropped, and neither pooled within-arm estimate should be quoted on its own: they disagree on the same 16 wells.

**Code checked:** [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md), [results/revision_controls/task03_within_arm_dose_response/dose_response_pooled.csv](../results/revision_controls/task03_within_arm_dose_response/dose_response_pooled.csv).


## Workflow 38

**Target-expression gate applied symmetrically (revision control, Task 4) — Executable; verified run 19 December 2026 (results/revision_controls/task04_target_expression_gate). Reproduces all seven tracked round-2 scores to 5.3e-15.**

Apply the manuscript's own culture-expression criterion to every knockdown arm rather than only to the one that failed, and recompute the hit rate among the arms it leaves standing. Also recomputes the round-1 concordance scores from the tracked round-1 lipidomics, which the reviewer letter quotes but no tracked file held, and reports the off-target burden of every arm on one definition across all three transfection rounds.

**Entry:** `scripts/workflows/38_target_expression_gate.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 4: the manuscript's culture-expression criterion applied to every knockdown arm rather than only to the one that failed. Recomputes the round-1 concordance scores from the tracked round-1 lipidomics, which the reviewer letter quotes but no tracked file held, and the off-target burden of every arm on one definition across all three transfection rounds. The gate removes five of the seven hits, including both Cyp2c38 arms, and control-well CPM does not predict concordance. No panel or supplementary table of its own; outputs in results/revision_controls/task04_target_expression_gate with the Task 4 section of results/revision_controls/REPORT.md. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** Before any result is reported, the workflow recomputes the two tracked matched-lipid panel scores of Figures S9E and 5F and the five tracked whole-matrix design scores of Workflow 35 from the same inputs; a difference above 1e-8 stops the run. The verified run reproduced all seven to 5.3e-15. The matched-lipid fit is not reimplemented here: it calls fig3fg_matched_ulm, the function the panels themselves use.

**Writes / overwrite behavior:** Writes only under --output; existing files in that directory are replaced.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Round-1 lipidomics<br>456 features per round. Fitted here for the first time: log2 intensities, limma with one coefficient per siRNA and an additive replicate block, each siRNA against its round's own lipidomics control (luciferase on 19 March, Neg2 on 25 March). | `data/metabolomics/transfections_hepatocytes_20250319_merged.csv`<br>`data/metabolomics/transfections_hepatocytes_20250325_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>The data/ files ship in Git; the ../misc/ files are held outside Git, in the misc folder beside the repository. |
| Round-1 RNA-seq counts and sample sheets<br>12 and 16 samples. Supply the round-1 off-target burden, which the tracked shared-response analysis never covered. | `data/RNA/primary_hepatocytes/20250319transfections/merged_counts_matrix_20250319transfections_with_gene_symbols.csv`<br>`data/RNA/primary_hepatocytes/20250319transfections/metadata.csv`<br>`data/RNA/primary_hepatocytes/20250325transfections/merged_counts_matrix_20250325transfections_with_gene_symbols.csv`<br>`data/RNA/primary_hepatocytes/20250325transfections/metadata.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Table S19<br>Control-well CPM, knockdown efficiency and status for all 27 arms, computed the same way for every round. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv` | 19<br>all | Shipped in Git<br>Tracked. |
| Round-2 lipid t-table and the matched-lipid panel values<br>554 lipids x 5 round-2 knockdowns, and the two tracked matched-lipid scores of Figures S9E and 5F that the reproduction check must return. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Global gene-lipid network<br>Supplies the in vivo Pearson r used as the ULM weight for the Figure 3 candidates. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Tracked. |
| Zonal gene-lipid networks and the selected zonation genes<br>Supply the weights for the Figure 5 candidates and the context each gene belongs to. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_Ovaries_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_central_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_testes_portal_full_SIF.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| FCG hepatocyte zonal pseudobulk counts<br>20,123 genes x 86 pseudobulks. Mean CPM across pseudobulks is the in vivo expression each arm's culture CPM is set beside. | `data/RNA/pseudobulk_csv/current_fcg_zonation/counts_part001.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Tracked round-2 and CSB336 off-target burden<br>Genes tested, genes at FDR < 0.05, correlation with the shared component, interferon median log2FC and target-specific gene counts for the April arms, on the definition the reviewer letter uses. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/knockdown_shared_response/FigureS10A_april_knockdown_summary.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Workflow 35 design scores<br>The five whole-matrix round-2 design scores the reproduction check must return. | `results/revision_controls/task01_knockdown_cross_scoring/scores_5x5_design.csv` | 35<br>all | Shipped in Git<br>Tracked. |
| CSB334 genome-wide knockdown limma<br>The later enzyme cohort, already fitted against Neg2; supplies its off-target burden without refitting. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20a_csb334_Cers6_Elovl1_Elovl6_Scd1_Sgms1_knockdowns_limma_vs_Neg2.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| CSB336 genome-wide knockdown limma<br>The second later enzyme cohort, same treatment. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv` | 07<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Verification and inventory | `<output>/reproduction_check.csv`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |
| Round-1 fits and concordance | `<output>/round1_lipid_fits.csv`<br>`<output>/concordance_scores.csv`<br>`<output>/round1_versus_letter.csv` | --output |
| The gate | `<output>/arm_table.csv`<br>`<output>/gate_summary.csv`<br>`<output>/expression_comparison.csv`<br>`<output>/expression_versus_concordance.csv`<br>`<output>/all_statistics.csv` | --output |
| Off-target burden and figure | `<output>/off_target_burden.csv`<br>`<output>/Task4_gate.pdf` | --output |

**Command examples** (not executed by this documentation audit):

Full run: round-1 limma fits, concordance for every scorable arm, the gate, the Spearman and the genome-wide round-1 off-target fits (about three minutes).

```sh
Rscript scripts/workflows/38_target_expression_gate.R --output=results/revision_controls/task04_target_expression_gate
```

The same run with the manuscript's own non-expression threshold as the gate.

```sh
Rscript scripts/workflows/38_target_expression_gate.R --output=<dir> --gate=0.1
```

**Important distinctions:**

- The 19 March lipid contrasts use luciferase as the control because that round ran no Neg2 lipid wells. Its RNA contrasts and its Table S19 CPM use Neg2, as every other round does, and the luciferase arm is reported in the burden table but kept out of the shared-component mean.
- Abcb1a carries lipid edges in neither network, so no ULM of either kind exists for it and none is invented. An earlier +4.42 is not reproducible from any tracked file.
- The round-1 scores are the ones recomputed here from the tracked lipidomics; earlier values (-3.45, -2.93, -2.89) agree in sign and order but not in magnitude.
- The March rounds have two replicates per arm; their FDR counts are compared within a round, never across rounds on absolute scale.
- The off-target burden now covers all 27 RNA-seq arms in the paper: the three 2025 transfections, refitted here for round 1, and the two later enzyme cohorts CSB334 and CSB336, whose tracked limma-versus-Neg2 tables are reused rather than refitted. The burden ranking is reproducible: the five genes transfected in both round 1 and round 2 keep the identical rank order of target-specific genes across the two independent transfections (Spearman rho = 1.00), Cyp2c38 lowest in both (72 and 96) and Mtmr11 next (159 and 170). Counts depend on replicate number, which differs between experiments, so they are comparable within an experiment and the ranking is the stronger evidence.

**Code checked:** [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md), [results/revision_controls/task04_target_expression_gate/gate_summary.csv](../results/revision_controls/task04_target_expression_gate/gate_summary.csv), [results/revision_controls/task04_target_expression_gate/reproduction_check.csv](../results/revision_controls/task04_target_expression_gate/reproduction_check.csv).


## Workflow 39

**Within-sex gene-lipid correlations (revision control, Task 5) — Executable; verified run 22 December 2026 on the deduplicated panel (results/revision_controls/task05_within_sex_correlations). Reproduces all 540,796 published coefficients to 1.1e-13. The result is a negative.**

Recompute all 540,796 Figure 3 gene-lipid edges within each gonadal sex and as a partial correlation adjusting for gonadal sex, split each edge's covariance into between-sex and within-sex parts, and rescore the Figure S9E and 5F validations against each version of the network. Answers whether the published coefficients describe coupling within an animal or shared sex bias.

**Entry:** `scripts/workflows/39_within_sex_gene_lipid_correlations.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 5: whether the Figure 3 gene-lipid coefficients describe coupling within an animal or shared gonadal-sex bias. All 540,796 edges are recomputed within each sex and adjusted for sex, each edge's covariance is split into between-sex and within-sex parts, and the Figure S9C and S9E validations are rescored against each version of the network. On the edges the published network displays, 0.92% survive in both sexes and the median coefficient falls from 0.71 to 0.24; the Cyp2c38 validation is null against every within-sex network. The Figure 5 zonal networks are within-sex by construction and are checked rather than recomputed. No panel or supplementary table of its own; outputs in results/revision_controls/task05_within_sex_correlations with the Task 5 section of results/revision_controls/REPORT.md. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** The pooled recomputation must return every published coefficient of the tracked Figure 3 network -- 540,796 of them since the lipid deduplication, 636,732 before it -- to within 1e-10, and the pooled rescoring must return both tracked matched-lipid ULM scores to within 1e-8; either failing stops the run. The gate counts the tracked network's own edges rather than a fixed number, so it survives a change in panel size. The verified run reached 1.1e-13 and 4.0e-15. The ULM itself is not reimplemented: the workflow calls fig3fg_matched_ulm, the function the panels use. Every stratum's summary carries the median |r| that stratum's sample size produces under independence, so a within-sex median is not read as a weakened signal when it is the noise floor.

**Writes / overwrite behavior:** Writes only under --output; existing files in that directory are replaced.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Global gene-lipid network<br>The edge roster and the published coefficient the recomputation must return. 766 genes x 706 lipid targets. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Tracked. |
| Hepatocyte pseudobulk scaled RNA<br>The expression side of every edge, 43 hepatocyte samples; the same matrix Workflow 04 correlated. | `data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Cleaned FCG lipid table<br>The lipid side of every edge, one row per mouse; log2 transformed here exactly as Workflow 04 does. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| RNA sample metadata<br>Gonadal type per sample: 21 Ovaries and 22 Testes, the strata the edges are recomputed in. | `data/RNA/meta_data_df.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Knockdown lipid limma t<br>The readout for the ULM rescoring; the weights change between networks and nothing else does. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Tracked Figure S9E matched-lipid ULM<br>The two published scores the pooled rescoring must return. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv` | 07<br>all | Shipped in Git<br>Tracked. |
| Selected zonation genes<br>The sex-polarised zonation-biased genes and their contexts. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| One Figure 5 zonal network<br>Checked against a recomputation inside one gonad type, to verify that the zonal networks are within-sex by construction. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| FCG zone pseudobulk counts<br>Supplies the ovaries-pericentral expression for that check. The matrix the published zonal networks used, data/RNA/scaled_RNA_zonation.csv, is not tracked. | `data/RNA/pseudobulk_csv/current_fcg_zonation/counts_part001.csv` | curated<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Verification and inventory | `<output>/reproduction_check.csv`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |
| Per-edge coefficients and covariance split | `<output>/edge_coefficients.csv.gz`<br>`<output>/undefined_edges.csv` | --output |
| Summaries | `<output>/stratum_summary.csv`<br>`<output>/class_summary.csv`<br>`<output>/ulm_validation_by_network.csv`<br>`<output>/zonal_network_check.csv`<br>`<output>/all_statistics.csv` | --output |
| Figure | `<output>/Task5_within_sex.pdf` | --output |

**Command examples** (not executed by this documentation audit):

Full run: four coefficients and a covariance split for every edge, the summaries, the rescoring and both figure pages (about three minutes).

```sh
Rscript scripts/workflows/39_within_sex_gene_lipid_correlations.R --output=results/revision_controls/task05_within_sex_correlations
```

**Important distinctions:**

- The Figure 5 zonal networks are not recomputed because they are built inside one gonad type and one zone already, so they are within-sex by construction. That design is checked, not asserted: cormat_ova_central recomputed from the tracked zone pseudobulk over the 21 ovaries-pericentral animals agrees with the published weights at r = 0.981, median |difference| 0.014 over 14,059 edges.
- WITHDRAWN by Workflow 39b: this entry previously recorded a repository gap, that the published zonal networks were built from data/RNA/scaled_RNA_zonation.csv and were not exactly recomputable. That was wrong. The absent path is a template string in scripts/core/engines/05_zonation_analysis_legacy.R line 83 that zmu_runtime05 rewrites to the run's input directory before sourcing; the matrix is tracked at data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv (registry key current_fcg_zonation_csv) and is regenerated from the tracked pseudobulk transport by Workflow 05's default input. Workflow 39b reproduces all 21,318 published cormat_ova_central_full weights exactly (max 1.17e-15, r = 1.000000). The 0.981 above measures the substitute matrix used here, not the repository.
- Edges whose gene has no variance inside a stratum have no coefficient there: 2,484 edges over 3 genes in females, 3,312 over 4 genes in males. They are carried as missing and counted.
- The partial correlation adjusts for gonadal sex only, not for sex chromosome complement, which the FCG design varies independently.
- edge_coefficients.csv.gz is written at six significant digits, far more than the analysis uses, to keep the file inside the repository's size rule.

**Code checked:** [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md), [results/revision_controls/task05_within_sex_correlations/stratum_summary.csv](../results/revision_controls/task05_within_sex_correlations/stratum_summary.csv), [results/revision_controls/task05_within_sex_correlations/ulm_validation_by_network.csv](../results/revision_controls/task05_within_sex_correlations/ulm_validation_by_network.csv).


## Workflow 39b

**The sex axis: rank and identifiability (revision control, Task 5b) — Executable; verified run 22 December 2026 on the deduplicated panel (results/revision_controls/task05b_sex_axis_rank). Reproduces all 540,796 published Figure 3 coefficients to 1.1e-13 and all 18,173 published zonal weights to 1.5e-13. Sets no threshold and overturns no earlier verdict.**

A labelled post-hoc extension of Task 5. Splits every Figure 3 edge exactly into the part a two-group gonadal contrast can produce on its own (rank one in the two per-feature sex-bias vectors) and the within-gonad remainder, measures how much of the published network's topology the axis alone recovers, quantifies how much within-gonad variation each knocked-down gene actually had, and tests whether the FCG design's independent chromosomal axis buys any identifiability. Also withdraws the repository gap Task 5 recorded for the Figure 5 zonal networks.

**Entry:** `scripts/workflows/39b_sex_axis_rank_and_identifiability.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 5b: a labelled post-hoc extension of Task 5, asking not whether the Figure 3 edges survive stratification but what the network identifies beyond gonadal sex itself. With two gonad groups the between-group structure is exactly rank one in the gene and lipid sex-bias vectors, and on the displayed edges that rank-one axis accounts for an R-squared of 0.954, gives the correct sign on 99.6%, and recovers 9,351 of the 13,360 displayed edges from the two vectors alone. The knocked-down genes had little within-gonad variation to test: 98.4% of Cyp2b9's variance and 87.4% of Cyp2c38's lies between gonads, so their within-sex nulls are uninformative rather than negative, while Scd1, the one arm with within-sex range, is the one whose chain test survives throughout. The independent chromosomal axis adds almost nothing (R-squared 0.717 to 0.726), but 1,419 displayed edges hold |r| >= 0.4 with the same sign in both gonads and are identifiable edge by edge. Also withdraws the repository gap Task 5 recorded for the Figure 5 zonal networks, whose 21,318 weights reproduce exactly from a tracked matrix. No panel or supplementary table of its own. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** Every pooled coefficient of the tracked Figure 3 network -- 540,796 of them since the lipid deduplication, 636,732 before it -- must return that network to within 1e-10 or the run stops; the gate counts the tracked edges rather than a fixed number, and the verified run reached 1.1e-13. The closed-form axis correlation sign(Dx Dy) sqrt(lambda_x lambda_y) must equal the exact between-group cross-product to within 1e-9, so that r_pooled = r_axis + r_within is an identity rather than an approximation, and the two features' between-group constants must agree. The correction of record is itself a reproduction check: all 18,173 published cormat_ova_central_full weights are recomputed from the tracked zone matrix and returned to 1.5e-13.

**Writes / overwrite behavior:** Writes only into --output; creates it if absent.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Global gene-lipid network<br>The edge roster and the published coefficient the decomposition must sum to. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 04<br>all | Shipped in Git<br>Tracked. |
| Hepatocyte pseudobulk scaled RNA<br>The expression side of every edge, 43 hepatocyte samples. | `data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Cleaned FCG lipid table<br>The lipid side of every edge, and the ovaries lipids for the zonal reproduction. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| RNA sample metadata<br>Gonadal type per sample: the axis whose rank is at issue. | `data/RNA/meta_data_df.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| FCG group per mouse<br>Gonad and sex chromosome complement per mouse (XXO 10, XYO 11, XXT 11, XYT 11); supplies the second axis. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/samples.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| Published Figure 5 zonal network<br>The weights the correction of record reproduces. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks/cormat_ova_central_full_SIF.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Current FCG zone matrix<br>The tracked matrix the zonal networks are built from; registry key current_fcg_zonation_csv. | `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv` | curated<br>all | Shipped in Git<br>Tracked. Task 5 wrongly recorded this input as absent. |
| Task 3 within-arm statistics<br>Knockdown effect sizes, read when present for the dynamic-range comparison and skipped when not. | `results/revision_controls/task03_within_arm_dose_response/all_statistics.csv` | 37<br>all | Shipped in Git<br>Tracked; optional. |

| Output | Location | Mode |
| --- | --- | --- |
| Verification and inventory | `<output>/input_inventory.csv`<br>`<output>/zonal_reproduction.csv`<br>`<output>/sessionInfo.txt` | --output |
| Per-edge decomposition | `<output>/edge_axis_decomposition.csv.gz`<br>`<output>/both_gonads_consistent.csv` | --output |
| Summaries | `<output>/axis_explained.csv`<br>`<output>/topology_recovery.csv`<br>`<output>/feature_variance.csv`<br>`<output>/knockdown_range_comparison.csv`<br>`<output>/chromosomal_axis.csv`<br>`<output>/all_statistics.csv` | --output |
| Figure | `<output>/Task5b_axis.pdf` | --output |

**Command examples** (not executed by this documentation audit):

Full run: the zonal reproduction, the exact rank-one split of every edge, the topology-recovery and per-feature variance summaries, the chromosomal axis and both figure pages (about four minutes).

```sh
Rscript scripts/workflows/39b_sex_axis_rank_and_identifiability.R --output=results/revision_controls/task05b_sex_axis_rank
```

**Important distinctions:**

- A labelled post-hoc extension, prompted by the observation that co-regulation may be the biology rather than the confound. It carries no decision rule and does not revisit Task 5's verdict, which stands as recorded.
- CORRECTION OF RECORD: withdraws the repository gap Task 5 recorded for the Figure 5 zonal networks. All 21,318 published weights are reproduced exactly from the tracked matrix (max 1.17e-15, r = 1.000000).
- r_axis is exact arithmetic, not a model: it is the edge's coefficient with the within-gonad cross-product set to zero. Because it is a function of two per-feature numbers it carries no pairwise information, so anything the network identifies about which gene pairs with which lipid must lie in r_within.
- The chromosomal axis is estimated from 10 or 11 mice per cell; a null there is weak evidence and is reported as a measurement, not an absence.
- edge_axis_decomposition.csv.gz is written at six significant digits to stay inside the repository's file-size rule.

**Code checked:** [results/revision_controls/task05b_sex_axis_rank/all_statistics.csv](../results/revision_controls/task05b_sex_axis_rank/all_statistics.csv), [results/revision_controls/task05b_sex_axis_rank/axis_explained.csv](../results/revision_controls/task05b_sex_axis_rank/axis_explained.csv), [results/revision_controls/task05b_sex_axis_rank/topology_recovery.csv](../results/revision_controls/task05b_sex_axis_rank/topology_recovery.csv), [results/revision_controls/task05b_sex_axis_rank/knockdown_range_comparison.csv](../results/revision_controls/task05b_sex_axis_rank/knockdown_range_comparison.csv), [results/revision_controls/task05b_sex_axis_rank/chromosomal_axis.csv](../results/revision_controls/task05b_sex_axis_rank/chromosomal_axis.csv), [results/revision_controls/task05b_sex_axis_rank/zonal_reproduction.csv](../results/revision_controls/task05b_sex_axis_rank/zonal_reproduction.csv), [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md).


## Workflow 40

**Composition-adjusted and continuous zonation (revision control, Task 6) — Executable; verified run 19 December 2026 and re-run on the deduplicated lipid panel 22 December 2026 (results/revision_controls/task06_composition_adjusted_zonation). Reproduces all 20,123 genes x 7 contrasts to 6.0e-14 and reselects exactly the 173 Table S13 genes. Verdict: mixed. One part is skipped for want of a tracked input.**

Tests whether the sex-by-zone results are an effect of differing hepatocyte zonal composition between gonad types. Refits the published zonation model, adds the per-animal pericentral fraction as a covariate, reapplies the published gene selection, reruns the gene-lipid step as a partial correlation and rebuilds Figure 5C, and uses the tracked continuous per-nucleus score to ask where the binary cut falls in each gonad.

**Entry:** `scripts/workflows/40_composition_adjusted_zonation.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 6: whether the sex-by-zone results follow from differing hepatocyte zonal composition. The premise holds, pericentral fraction being 0.539 in ovaries against 0.497 in testes (p = 0.005), so the test is run rather than waved away. The refit reproduces the published t table to 6.0e-14 and reselects exactly the 173 Table S13 genes; adding the per-animal pericentral fraction keeps 172 of them, and 97.7% to 99.4% across five composition scores. That test is weak by construction, since a mouse-level covariate is nearly orthogonal to a within-mouse contrast (interaction t correlates at r = 0.9999), and the continuous score carries the real answer: the pericentral-periportal cut falls at the same position in both gonad types, while the distribution of nuclei around it shifts. The gene-lipid layer does move, 187 of 1,069 lipids changing class and Figure 5C proportions correlating at rho = 0.676, below the stated 0.80, so the verdict is mixed; the movement is towards more association, not less. The per-gene continuous model is skipped for want of tracked per-nucleus expression. No panel or supplementary table of its own. See [section 04](../results/current_panels.md#section-04), [section 05](../results/current_panels.md#section-05).

**Validation:** The refit must return the published t table for all 20,123 genes across 7 contrasts to within 1e-8 or the run stops; the verified run reached 6.0e-14. The published selection rule applied to that refit must return exactly the 173 Table S13 genes, which it does, so the chain from the tracked matrix to Table S13 is reproduced before the covariate is added.

**Writes / overwrite behavior:** Writes only into --output; creates it if absent.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Current FCG zone matrix<br>20,123 genes x 86 zone pseudobulks; the expression side of the model. | `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Zone pseudobulk metadata<br>Mouse, zone and gonad per profile; supplies the four conditions and the blocking factor. | `data/RNA/zonation/current/fcg/meta_data_df_zonation.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Published zonation t table<br>The reproduction target: 7 contrasts the refit must return. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/t_table_zonation.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Selected zonation genes<br>The 173 published genes the adjusted selection is compared with. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Optimal threshold metrics<br>Supplies the published interaction threshold, \|t\| > 4.40. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/optimal_threshold_metrics.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Published lipid category matrix<br>The gonad bias of each lipid, which is not recomputed. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/lipid_category_binary_matrix.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Published Figure 5C proportions<br>The published class proportions the adjusted ones are compared with. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/panel_source_data/Fig5C_faithful_butterfly_proportions.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Per-mouse zonal composition<br>The covariate: pericentral fraction per animal, under five scoring variants. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/tables/per_mouse_composition.csv` | 29<br>all | Shipped in Git<br>Tracked. |
| Per-nucleus zonation score<br>The continuous gradient, 280,620 nuclei, for the cut-point check. | `data/cohorts/fcg/zonation_score_per_nucleus.csv.gz` | curated<br>all | Shipped in Git<br>Tracked. |
| Cleaned FCG lipid table<br>The lipid side of the gene-lipid step. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |

| Output | Location | Mode |
| --- | --- | --- |
| Verification and inventory | `<output>/reproduction_check.csv`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |
| Adjusted model and selection | `<output>/t_table_adjusted.csv`<br>`<output>/gene_selection.csv`<br>`<output>/gene_membership_changes.csv`<br>`<output>/composition_sensitivity.csv` | --output |
| Lipid step and Figure 5C | `<output>/lipid_zonation_adjusted.csv`<br>`<output>/figure5c_proportions.csv` | --output |
| Continuous gradient | `<output>/continuous_cutpoint.csv`<br>`<output>/all_statistics.csv` | --output |
| Figure | `<output>/Task6_composition.pdf` | --output |

**Command examples** (not executed by this documentation audit):

Full run: the reproduction refit, the adjusted model, five sensitivity refits, the lipid step and the continuous check (about twenty minutes, dominated by six limma fits with duplicateCorrelation).

```sh
Rscript scripts/workflows/40_composition_adjusted_zonation.R --output=results/revision_controls/task06_composition_adjusted_zonation
```

**Important distinctions:**

- The covariate is constant within a mouse and so is nearly orthogonal to a within-mouse zonation contrast: the interaction t correlates at r = 0.9999 before and after adjustment. Part (a) passing means this adjustment does not disturb the gene calls, not that the calls have been shown robust to composition in general. Part (c) addresses the concern directly.
- The verdict is mixed: 99.4% of the 173 genes are reselected (rule: >= 70%) but the Figure 5C proportions rank-correlate at rho = 0.676 (rule: >= 0.80). That rho is driven by classes holding one or two lipids; over the 15 classes holding at least 10 species it is 0.746 (97 of the 116 cells). The stated threshold is not revised.
- Adjusting for composition moves lipids towards association, not away: 520 associated lipids become 571.
- SKIPPED: the per-gene sex-by-position spline. It needs per-nucleus expression, and the tracked pseudobulk transport declares individual_nuclei: false. REPOSITORY GAP: the repository lets a reader verify the zonation assignment and the pseudobulk that follows, but not re-bin the nuclei on a continuous grid. It limits re-analysis, not the reproduction of a published number.
- The lipid gonad bias is not recomputed, since a bulk lipid measurement carries no nuclear composition.

**Code checked:** [results/revision_controls/task06_composition_adjusted_zonation/all_statistics.csv](../results/revision_controls/task06_composition_adjusted_zonation/all_statistics.csv), [results/revision_controls/task06_composition_adjusted_zonation/gene_selection.csv](../results/revision_controls/task06_composition_adjusted_zonation/gene_selection.csv), [results/revision_controls/task06_composition_adjusted_zonation/composition_sensitivity.csv](../results/revision_controls/task06_composition_adjusted_zonation/composition_sensitivity.csv), [results/revision_controls/task06_composition_adjusted_zonation/figure5c_proportions.csv](../results/revision_controls/task06_composition_adjusted_zonation/figure5c_proportions.csv), [results/revision_controls/task06_composition_adjusted_zonation/continuous_cutpoint.csv](../results/revision_controls/task06_composition_adjusted_zonation/continuous_cutpoint.csv), [results/revision_controls/task06_composition_adjusted_zonation/reproduction_check.csv](../results/revision_controls/task06_composition_adjusted_zonation/reproduction_check.csv), [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md).


## Workflow 45

**siRNA seed-match test of the arm-specific knockdown response — Executable; verified run 19 December 2026 (results/revision_controls/sirna_seed_offtarget). Written twice, in Python and in R, agreeing to the printed digits. Cyp2c38 is the only April arm with no detectable seed-driven off-targeting.**

Separates duplex off-targeting from downstream consequence in the knockdown RNA-seq. Silencer Select duplexes silence unintended transcripts through guide positions 2-8 pairing with a 3'UTR, so an arm's down-regulated arm-specific genes either carry that duplex's seed match (off-targets of the chemistry) or do not (downstream of losing the intended target). Answers Reviewer 2 point 5's direct-versus-indirect question without a new experiment.

**Entry:** `scripts/workflows/45_sirna_seed_offtarget.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Supporting role** — Revision control: seed-match test of the arm-specific knockdown response, separating siRNA off-targets from downstream consequences of losing the target without a new experiment. Of 16,351 tested genes, 13,426 have a GENCODE vM34 3'UTR. By the stated primary rule Cyp2b9, Cyp2d9 and Mtmr11 are seed-driven and Cyp2c38 and Sult3a1 are not; the length-adjusted secondary test moves Sult3a1 across and leaves Cyp2c38 the only arm with no detectable seed-driven off-targeting, which is what the Reviewer 2 point 5 answer is written around. No panel or supplementary table of its own. See [section 03](../results/current_panels.md#section-03).

**Validation:** Each duplex's derived 7mer-m8 site must occur in that duplex's own sense strand; the script stops otherwise, and all eleven pass. The analysis was implemented twice, once in Python and once in R, and the two agree to the printed digits.

**Writes / overwrite behavior:** Writes only into --output; creates it if absent. Reuses a tracked seed_match_matrix.csv when present.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| siRNA duplexes<br>The 11 Thermo Fisher Scientific Silencer Select duplexes used in the paper, sense and antisense; supplies each guide seed. The manuscript's Key Resources Table already carried the matching Silencer Select IDs but not the sequences. | `data/RNA/primary_hepatocytes/sirna_duplexes.csv` | curated<br>all | Shipped in Git<br>Tracked. The April 2025 round reused the March duplexes for the five shared targets. |
| April knockdown classifications<br>Per-gene log2FC and BH FDR for the five April arms, 16,351 genes; defines the shared response and the arm-specific sets. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/knockdown_shared_response/FigureS10A_classifications.csv.gz` | 19<br>all | Shipped in Git<br>Tracked. |
| Seed-match matrix<br>Per-gene 3'UTR length and 7mer-m8 match for all 11 duplexes, derived from GENCODE vM34. Tracked so every statistic is reproducible from the repository alone. | `results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv` | 45<br>all | Shipped in Git<br>Tracked, so every statistic is reproducible from the repository alone. Rebuilt only when --gencode gives the GENCODE vM34 pc_transcripts FASTA, a public download that is not tracked and is the release the bulk RNA-seq was quantified against. |

| Output | Location | Mode |
| --- | --- | --- |
| Seeds and enrichment | `<output>/duplex_seeds.csv`<br>`<output>/seed_enrichment.csv` | --output |
| Controls | `<output>/cross_seed_odds_ratios.csv`<br>`<output>/genes_quoted_in_the_letter.csv` | --output |
| Derived annotation and provenance | `<output>/seed_match_matrix.csv`<br>`<output>/sessionInfo.txt` | --output |

**Command examples** (not executed by this documentation audit):

Full run from the tracked seed-match matrix; seconds.

```sh
Rscript scripts/workflows/45_sirna_seed_offtarget.R --output=results/revision_controls/sirna_seed_offtarget
```

Rebuilds the seed-match matrix from the public FASTA first, then runs; a few minutes.

```sh
Rscript scripts/workflows/45_sirna_seed_offtarget.R --gencode=<gencode.vM34.pc_transcripts.fa.gz>
```

**Important distinctions:**

- The plan and decision rule are as recorded. An arm is called seed-driven if its own-seed Fisher q < 0.05 and its own seed beats at least 9 of the other 10 duplex seeds on the same gene list.
- By that primary rule Cyp2b9 (q = 0.0028), Cyp2d9 (q = 0.028) and Mtmr11 (q = 0.028) are seed-driven and Cyp2c38 (q = 0.69) and Sult3a1 (q = 0.69) are not. The length-adjusted secondary test moves Sult3a1 in (adjusted OR 1.65, p = 0.026) and leaves Cyp2c38 the only arm negative under both. The threshold was not revised after seeing this.
- Arm-specific down genes have shorter 3'UTRs than background (median log10 length 2.90-3.01 against 3.13), which depresses the raw odds ratio, so the primary test is the conservative one.
- None of the genes quoted for Cyp2c38 in the reviewer response carries the seed match, nor do the paralogues Cyp2c29 and Cyp2c37. For Cyp2d9, Acsl6 and Cyb5a do; the other eight quoted genes do not.
- NOT CLAIMED: the arm-specific sets are not enriched in the Figure 3 gene-lipid network for either CYP (Cyp2c38 1.30x, p = 0.34; Cyp2d9 1.02x, p = 0.49). Claims rest on the identity of the genes, never on over-representation.
- Round 1 cannot be tested yet: Workflow 38 refits the two March cohorts in memory and saves no per-gene tables. The eleven duplexes cover those arms, so the test runs as soon as those tables are emitted.

**Code checked:** [data/RNA/primary_hepatocytes/sirna_duplexes.csv](../data/RNA/primary_hepatocytes/sirna_duplexes.csv), [results/revision_controls/sirna_seed_offtarget/seed_enrichment.csv](../results/revision_controls/sirna_seed_offtarget/seed_enrichment.csv), [results/revision_controls/sirna_seed_offtarget/cross_seed_odds_ratios.csv](../results/revision_controls/sirna_seed_offtarget/cross_seed_odds_ratios.csv), [results/revision_controls/sirna_seed_offtarget/genes_quoted_in_the_letter.csv](../results/revision_controls/sirna_seed_offtarget/genes_quoted_in_the_letter.csv), [results/revision_controls/sirna_seed_offtarget/duplex_seeds.csv](../results/revision_controls/sirna_seed_offtarget/duplex_seeds.csv), [results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv](../results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv).


## Workflow 42

**MALDI-MSI contrasts resampled at the core and mouse level (revision control, Task 8) — Executable; verified run 19 December 2026. The premise of the concern does not hold: Figure 4H already takes one mean per ion x mouse x zone, reproduced to 4.66e-15 with 0 of 497 ions changing category. Four of five stated rules pass; R3 fails and is reported in full.**

Asks whether the Figure 4H contrasts depend on treating MALDI pixels as replicates. Audits the unit the published statistics actually use, reproduces Figure 4H from the tracked core-zone means, bootstraps and leave-one-out resamples at the mouse level, compares pixel-weighted with equal-weight aggregation, quantifies what pixel-level testing would have done to the p values, and establishes the n behind Figure 4F from tracked tables.

**Entry:** `scripts/workflows/42_maldi_resampled_contrasts.R`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Supporting role** — Revision control, Task 8: the MALDI Figure 4H contrasts resampled at core and mouse level. The premise did not hold, 3H being mouse-level already and reproducing to 4.66e-15, so the stronger control was run instead: bootstrap intervals over mice for the four reported counts, and a leave-one-out check that moves one count by 0.409 against a 0.25 rule, so R3 fails while the continuous effects are unmoved. Pseudo-replication is quantified directly: taurocholate female-versus-male pericentral p = 0.85 between mice against 1.5e-113 across pixels. Figure 4F n confirmed as 6 mice (Experiment 4) and 2 (Experiment 2). No panel of its own. See [section 04](../results/current_panels.md#section-04).

**Validation:** Rule R1: the reproduction of Figure 4H from the tracked core-zone means must match the published log2FC to better than 1e-4. Observed 4.66e-15 with 0 of 497 ions changing category, so the published panel is confirmed to be a mouse-level statistic before any resampling is done.

**Writes / overwrite behavior:** Writes only into --output; creates it if absent. Never writes to data/maldi_msi.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Experiment 4 sample sheet<br>6 rows, core to sex. One tissue-microarray core per mouse, so core and mouse are the same resampling unit in this experiment. | `data/maldi_msi/expt4/samples.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Experiment 4 core-zone means<br>13,536 rows = 2 zone methods x 6 cores x 2 zones x 564 ions, with pixel counts; the unit every Figure 4H statistic is built on. | `data/maldi_msi/expt4/core_zone_means.csv` | 24<br>all | Shipped in Git<br>Tracked. |
| Experiment 4 notebook results<br>QC flags and the published tests; 497 of 564 ions are unflagged under both zone methods. | `data/maldi_msi/expt4/notebook_results_fish.csv`<br>`data/maldi_msi/expt4/notebook_results_leiden.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Experiment 4 pixels<br>550,497 pixels with zone calls and one ion intensity (taurocholate m/z 514.28); supplies the pixel-level versus mouse-level demonstration and the Figure 4F pixel counts. | `data/maldi_msi/expt4/pixels.csv.gz` | curated<br>all | Shipped in Git<br>Tracked. Carries only one ion, which is why a pixel-level recomputation across all 564 ions is impossible from the repository. |
| Experiment 2 sections and pixels<br>One whole section per sex; supplies the Experiment 2 half of the Figure 4F n. | `data/maldi_msi/expt2/sections.csv`<br>`data/maldi_msi/expt2/section_zone_means.csv`<br>`data/maldi_msi/expt2/pixels.csv.gz` | curated<br>all | Shipped in Git<br>Tracked. n = 1 mouse per sex, so no between-mouse resample exists there. |

| Output | Location | Mode |
| --- | --- | --- |
| Unit audit and reproduction | `<output>/A_unit_audit_pixels_per_mean.csv` | --output |
| Mouse-level bootstrap | `<output>/B_bootstrap_category_counts_fish_zone.csv`<br>`<output>/B_bootstrap_category_counts_maldi_zone.csv`<br>`<output>/B_bootstrap_ions_fish_zone.csv`<br>`<output>/B_bootstrap_ions_maldi_zone.csv` | --output |
| Leave-one-mouse-out | `<output>/C_leave_one_mouse_out_fish_zone.csv`<br>`<output>/C_leave_one_mouse_out_maldi_zone.csv` | --output |
| Weighting and pseudo-replication | `<output>/D_pixel_weighted_fish_zone.csv`<br>`<output>/D_pixel_weighted_maldi_zone.csv`<br>`<output>/E_pixel_vs_mouse_level.csv` | --output |
| Power, Figure 4F n, rules | `<output>/F_mouse_level_power_fish_zone.csv`<br>`<output>/F_mouse_level_power_maldi_zone.csv`<br>`<output>/G_figure4g_n.csv`<br>`<output>/prespecified_rules_outcome.csv` | --output |
| Tidy statistics, panel and provenance | `<output>/task08_statistics.csv`<br>`<output>/panels/Task08_resampling.pdf`<br>`<output>/input_provenance.csv`<br>`<output>/session_info.txt` | --output |

**Command examples** (not executed by this documentation audit):

Input inventory and the R1 reproduction only; seconds.

```sh
Rscript scripts/workflows/42_maldi_resampled_contrasts.R --validate-only
```

Full run including 2,000 mouse-level bootstrap replicates, seed 42.

```sh
Rscript scripts/workflows/42_maldi_resampled_contrasts.R --output=results/revision_controls/task08_maldi_resampling
```

**Important distinctions:**

- The concern the task was written to address does not apply: Workflow 24 already aggregates to one mean per ion x mouse x zone before testing. The task was therefore run as the stronger control, asking whether the six-mouse design survives mouse-level resampling.
- Bootstrap intervals, Figure 4H FISH zones, published count [95% percentile interval]: female pericentral 115 [104-126], female periportal 57 [41-78], male pericentral 22 [15-34], male periportal 41 [30-62]. R2a 0.978 and R2b 0.996 both pass.
- R3 FAILS and is reported in full: the largest relative change in a category count over the six leave-one-mouse-out refits is 0.409 against a rule of 0.25 (0.320 with Leiden zones), driven by the two smallest categories. The continuous effects are unmoved (Pearson r >= 0.998 zonation, >= 0.985 sex, in every refit), so what is fragile is the threshold rule on small counts, not the measurement. The threshold was not revised.
- Pseudo-replication quantified on real data: for taurocholate, female versus male pericentral is null between mice (p = 0.85) but reaches p = 1.5e-113 if pixels are treated as replicates; effect sizes agree and only the p values differ. R5 reports 303.6 orders of magnitude after flooring an underflowed p at .Machine$double.xmin.
- Figure 4F n, computed from tracked tables and agreeing with the existing Table S30 row: Experiment 4 is 6 mice (3 female, 3 male), one TMA core each, 550,497 pixels of which 477,404 are zoned; Experiment 2 is 2 mice, one whole section each, 380,950 pixels of which 341,698 are zoned.
- SKIPPED, declared in the plan: a pixel-level recomputation across all 564 ions, because only one ion's per-pixel intensities are tracked; and any Experiment 2 between-mouse resample, because n = 1 per sex.

**Code checked:** [results/revision_controls/task08_maldi_resampling/task08_statistics.csv](../results/revision_controls/task08_maldi_resampling/task08_statistics.csv), [results/revision_controls/task08_maldi_resampling/prespecified_rules_outcome.csv](../results/revision_controls/task08_maldi_resampling/prespecified_rules_outcome.csv), [results/revision_controls/task08_maldi_resampling/B_bootstrap_category_counts_fish_zone.csv](../results/revision_controls/task08_maldi_resampling/B_bootstrap_category_counts_fish_zone.csv), [results/revision_controls/task08_maldi_resampling/C_leave_one_mouse_out_fish_zone.csv](../results/revision_controls/task08_maldi_resampling/C_leave_one_mouse_out_fish_zone.csv), [results/revision_controls/task08_maldi_resampling/E_pixel_vs_mouse_level.csv](../results/revision_controls/task08_maldi_resampling/E_pixel_vs_mouse_level.csv), [results/revision_controls/task08_maldi_resampling/G_figure4g_n.csv](../results/revision_controls/task08_maldi_resampling/G_figure4g_n.csv), [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md).


## Workflow 43

**Mediation of gonadal sex on the lipidome through sex-biased enzymes (revision control, Task 9) — Executable; verified run 22 December 2026 on the deduplicated panel (seed 20261219). Negative: the stated claim gate is closed. Reported in full, with every pair written out whatever it shows.**

Asks formally whether the lipid-metabolic enzyme panel's enzymes carry the gonadal-sex effect on the lipidome, or merely accompany it. Fits a linear structural equation model per enzyme-lipid pair in the FCG cohort, where exposure, mediator and outcome are measured in the same animal, bootstraps the indirect effect, derives the Imai sensitivity parameter rho*, and repeats the whole thing out of sample in the gonadectomy cohort.

**Entry:** `scripts/workflows/43_mediation_sex_enzyme_lipid.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Supporting role** — Revision control, Task 9: mediation of gonadal sex through the sex-biased enzymes, 10,000 bootstraps with an Imai rho sensitivity analysis, repeated in the gonadectomy cohort. NEGATIVE, and the claim gate is closed. In FCG (n = 43) 239 of 867 pairs are BH-significant but the median proportion mediated is 0.163, and 740 of 867 direct effects still exclude zero; the gonadectomy replication gives 0 of 867 in all three contrasts; median |rho*| is 0.445, so a moderate confounder abolishes the indirect effect. Independently re-fitted with naive lm() on 25 random pairs, maximum absolute difference 6.0e-15. The enzymes are therefore described as candidate effectors. No panel or supplementary table of its own. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02).

**Validation:** Two algebraic identities are checked in every contrast and must hold to machine precision: ACME + ADE = total effect (largest observed gap 2.7e-15 across 3,544 pair-contrast rows) and a * sigma1 * rho-tilde / sigma2 = a * b, the Imai Theorem 2 form of the indirect effect (1.4e-15). The per-mouse linkage of both cohorts is asserted before any model is fitted, and the run stops rather than pairing animals by assumption.

**Writes / overwrite behavior:** Writes only into --output; creates it if absent. Reads every input read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG per-mouse linkage<br>43 mice (21 ovaries, 22 testes; XX 21, XY 22) with rna_sample_id and lipid_sample_id side by side. This table is what makes mediation possible at all: without a per-mouse link between the transcriptome and the lipidome there is no exposure-mediator-outcome triple. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/samples.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| FCG hepatocyte pseudobulk expression<br>Mediator. Split across three parts by column; merged on the gene column and subset to the enzyme roster. | `data/RNA/scaled_RNA_1.csv`<br>`data/RNA/scaled_RNA_2.csv`<br>`data/RNA/scaled_RNA_3.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| FCG lipid intensities<br>Outcome, one row per mouse; log2 transformed in the script. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 31<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| FCG RNA metadata<br>Independent cross-check that the gonadal type attached to each RNA sample matches the linkage table; the run stops if it does not. | `data/RNA/meta_data_df.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| GDX hepatocyte pseudobulk expression<br>Mediator in the out-of-sample cohort; 22 vehicle mice with hepatocyte columns. | `data/RNA/scaled_RNA_gdxhr_1.csv`<br>`data/RNA/scaled_RNA_gdxhr_2.csv`<br>`data/RNA/scaled_RNA_gdxhr_3.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| GDX lipid intensities<br>Outcome in the out-of-sample cohort, one column per mouse; the mouse identity and group are recovered from the column names and checked against the RNA metadata. | `data/metabolomics/gdx_hormone_csb177_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>The data/ files ship in Git; the ../misc/ files are held outside Git, in the misc folder beside the repository. |
| GDX RNA metadata<br>Group per mouse; the second, independent route to the GDX linkage. | `data/RNA/meta_data_df_gdxhr.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| A priori enzyme panel<br>The 97 lipid-metabolic enzymes of Figure S7 and Table S15, with the hepatocyte expression flag. Fixes the mediator roster independently of the estimates, so the pairs are not chosen on the mediation result. | `data/RNA/enzyme_panel/enzyme_panel_97_list.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| Published gene-lipid network<br>The full 769 x 828 coefficient matrix, not a thresholded edge list; used only to choose which enzyme-lipid pairs to test, at \|r\| >= 0.65. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 03<br>all | Shipped in Git<br>Tracked. This filter is computed in the FCG animals, so the FCG estimates are post-selection and the GDX cohort is the out-of-sample test. The plan says so. |

| Output | Location | Mode |
| --- | --- | --- |
| Roster and linkage | `<output>/pair_roster.csv`<br>`<output>/sample_linkage.csv`<br>`<output>/input_inventory.csv` | --output |
| Per-pair estimates | `<output>/mediation_estimates.csv` | --output |
| Summaries and decision | `<output>/contrast_summary.csv`<br>`<output>/decision_rule.csv`<br>`<output>/sensitivity_curve_example.csv` | --output |
| Tidy statistics, panel and provenance | `<output>/all_statistics.csv`<br>`<output>/Task9_mediation.pdf`<br>`<output>/sessionInfo.txt` | --output |

**Command examples** (not executed by this documentation audit):

Fast pass over all 867 pairs and four contrasts; minutes.

```sh
Rscript scripts/workflows/43_mediation_sex_enzyme_lipid.R --boot=200
```

Full run: 10,000 bootstrap resamples of mice stratified by exposure group, seed 20261219.

```sh
Rscript scripts/workflows/43_mediation_sex_enzyme_lipid.R --output=results/revision_controls/task09_mediation
```

**Important distinctions:**

- Roster: 97 panel enzymes -> 89 expressed -> 64 also among the network's 766 genes; 706 network lipid targets -> 458 measured in both cohorts; of 29,312 candidate pairs, the 867 at |network r| >= 0.65 (23 enzymes x 208 lipids). The same 867 pairs are tested in every contrast. Before the lipid deduplication the roster read 62 enzymes, 828 network lipids -> 481, and 886 pairs (22 x 210).
- Stated decision rule, never revised after a result: D1 requires at least 50% of FCG pairs BH-significant with the ACME sign matching the total effect; D2 requires at least 25% of the same pairs to replicate in sham-operated GDX mice; D3 calls the result fragile below a median |rho*| of 0.3 and robust at or above 0.5.
- FCG (n = 43): 239 of 867 pairs reach BH q < 0.05, but the median proportion mediated is only 0.163 and 740 of 867 direct effects still exclude zero. D1 = 0.275, not supported.
- GDX replication is null in all three contrasts: 0 of 867 pairs BH-significant in sham testes versus sham ovaries (n = 12; smallest q 0.347), in male gonadectomy (n = 11) or in ovariectomy (n = 11). Sign agreement with FCG is 481 of 867 (exact binomial p = 0.0014) - above chance, but not replication. D2 = 0.000.
- Sensitivity: rho*, the error correlation at which the indirect effect crosses zero, is cor(e1, e2) in the linear model (Imai, Keele & Yamamoto 2010, Theorem 2). Its median is 0.445 over the FCG-significant pairs and only 100 of 867 pairs reach 0.5, so a moderate unmeasured confounder abolishes the indirect effect. Even the largest indirect effect in the data, Elovl3 -> SM(18:1;O2/24:4) with proportion mediated 0.697, has rho* = -0.425.
- The claim gate is therefore CLOSED. These enzymes should be described as candidate effectors, not as the channel through which gonadal sex acts on the lipidome.
- The mediation package is not installed in this library; the bootstrap and the rho sensitivity are implemented in the script rather than installing anything. The closed-form Frisch-Waugh-Lovell solution was checked against naive per-pair lm() fits on 25 random pairs: a, b, c', the total effect, the ACME and rho* all agree to within 6e-15.
- The same conclusion is reached by a different route in revision-control Task 5 (Workflow 39): the gonadal-sex axis dominates and within-pair coupling is weak. The two sections should be written to agree rather than counted as independent evidence.

**Code checked:** [results/revision_controls/task09_mediation/all_statistics.csv](../results/revision_controls/task09_mediation/all_statistics.csv), [results/revision_controls/task09_mediation/decision_rule.csv](../results/revision_controls/task09_mediation/decision_rule.csv), [results/revision_controls/task09_mediation/contrast_summary.csv](../results/revision_controls/task09_mediation/contrast_summary.csv), [results/revision_controls/task09_mediation/mediation_estimates.csv](../results/revision_controls/task09_mediation/mediation_estimates.csv), [results/revision_controls/task09_mediation/pair_roster.csv](../results/revision_controls/task09_mediation/pair_roster.csv), [results/revision_controls/task09_mediation/sample_linkage.csv](../results/revision_controls/task09_mediation/sample_linkage.csv), [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md).


## Workflow 41

**Internal-standard renormalisation of the lipidomics (revision control, Task 7) — Executable; verified run 19 December 2026. Mixed: the stated primary arm fails in three of seven cohorts and the Figure 1D cohort cannot be tested at all, both reported in full.**

Asks whether the lipid conclusions depend on the facility pipeline's own normalisation. Re-runs the identical species-level limma fits and lipid-class ULM after renormalising each sample to its spiked EquiSPLASH / SPLASH internal standards, in every cohort whose tracked export still carries standard rows, and reports the published arm and the renormalised arm side by side.

**Entry:** `scripts/workflows/41_internal_standard_renormalisation.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Supporting role** — Revision control, Task 7: internal-standard (EquiSPLASH/SPLASH) renormalisation of the lipidomics, plus a Figure 1D class ULM. Figure 1D itself cannot be tested, because the FCG export carries no internal-standard rows in any tracked file and nothing was substituted. Seven other cohorts do carry standards (103 in all). The stated primary arm, one offset per sample per ion mode, fails the class-ULM correlation in 3 of 7 cohorts and is reported as a failure with the threshold unmoved; the cause is the mode split, and the stated pooled arm passes in 6 of 7. Every sex contrast survives in both arms (r 0.942-0.999, 95.2-100% sign retention) and both published nulls hold; the cost is power, not direction. In CF453 the diet effect is about 1 log2 larger against the standards, the TIC-denominator confound of a steatosis model. No panel or supplementary table of its own. See [section 01](../results/current_panels.md#section-01), [section 06](../results/current_panels.md#section-06).

**Validation:** Three arithmetic predictions were written into the plan and then checked numerically. The pipeline normalisation is a single scalar per sample: on the one run shipping both raw and TIC exports of the same 38 injections, the largest within-sample standard deviation of log2(TIC) minus log2(raw) is 3.6e-06. A per-sample renormalisation therefore shifts every lipid's log2 fold change by one constant: the largest departure in the single-scalar arm is 1.9e-14, and it is deliberately non-zero (0.88 and 1.02) in the mode-split and class-matched arms, which apply different offsets to different blocks of lipids by construction. The class ULM carries an intercept, so a shift common to every lipid leaves the class scores unchanged to 4.4e-16. The pipeline arm reproduces the published CF453 table over 5,645 values and the published Cyp2c38 knockout log2 fold changes over 4,948 values, both to machine precision.

**Writes / overwrite behavior:** Writes only into --output; creates it if absent. Reads every cohort input read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| FCG lipidomics export<br>Scanned for internal-standard rows and found to carry none (1,386 rows, 0 with Metabolite name beginning 'IS:' or Ontology 'IS'). This is why the Figure 1D class-level ULM cannot be renormalised; nothing was substituted for the missing standards. | `data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv`<br>`data/metabolomics/Lipid_data_file_JPC_cleaned.csv` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| CF453 / WDSD lipidomics<br>Figure 6 cohort: 14 internal standards (9 negative mode, 5 positive), 1,129 lipids, 28 mice. The cohort where renormalisation changes something substantive, because a total-ion-current denominator compresses the diet effect in a steatosis model. | `data/metabolomics/cf453_liver_diet_20260617/lipidomics_cf453.csv` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| Cyp2c38 knockout in vivo lipidomics<br>Figure 3 cohort: 16 standards, 1,237 lipids, 32 mice. The cohort that fails the stated rule most clearly in the mode-split arm. | `data/metabolomics/cyp2c38ko_liver_20260609/lipidomics_cyp2c38ko.csv` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| Gonadectomy lipidomics<br>Vehicle arms only: 3 standards, 1,138 lipids, 22 mice. The smallest standard roster, kept because it is an in vivo sex contrast. | `data/metabolomics/lipidomics_gdxhr.csv` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| XX versus XO lipidomics<br>Figure S1F cohort: 18 standards, 881 lipids, 24 mice. Carries one of the two published nulls, which holds in every arm. | `data/metabolomics/xx_vs_xo_20260619/raw/neg/Normalized_TIC/Normalized-TIC_curated.txt`<br>`data/metabolomics/xx_vs_xo_20260619/raw/pos/Normalized_TIC/Normalized-TIC_curated.txt` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. MS-DIAL exports with a four-line preamble before the header. |
| Sorted hepatocyte lipidomics, Experiment 1<br>Figure S15A, E-F cohort: 20 standards, 914 lipids, 20 fractions. Both sex contrasts are untouched by renormalisation. | `data/metabolomics/sorted_hepatocytes_exp1_20261106/raw/neg/Normalized_TIC/Normalized-TIC_curated_TIC.txt`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106/raw/pos/Normalized_TIC/Normalized-TIC_curated_TIC.txt` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| Enzyme knockdown lipidomics, Experiment 2<br>In vitro knockdown cohort: 14 standards, 758 lipids, 24 wells. Passes the stated rule. | `data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/neg/Normalized_TIC/Normalized-TIC_curated_TIC.txt`<br>`data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/pos/Normalized_TIC/Normalized-TIC_curated_TIC.txt` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| Lipid treatment lipidomics, Experiment 3<br>In vitro treatment cohort: 18 standards, 700 lipids, 28 wells. The only run that ships both a raw and a TIC-normalised export of the same injections, which is what lets the script prove the pipeline normalisation is a single per-sample scalar. | `data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/neg/Normalized_TIC/Normalized-TIC_curated_TIC.txt`<br>`data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/pos/Normalized_TIC/Normalized-TIC_curated_TIC.txt`<br>`data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/pos/RawData/RawData_curated_raw.txt` | curated<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| Published CF453 lipid results<br>Comparator. The script's pipeline arm must reproduce this table before any renormalised arm is believed; it does, over 5,645 lipid x contrast values. | `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/lipid_results.csv` | 06<br>all | Shipped in Git<br>Tracked. |
| Published Cyp2c38 knockout differential results<br>Second comparator, and the source of the five published signed network ULM scores the script re-derives under each normalisation. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/differential_primary_all.csv` | 03<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Inventory and standard roster | `<output>/input_inventory.csv`<br>`<output>/internal_standards.csv`<br>`<output>/internal_standard_offsets.csv` | --output |
| Per-lipid results under both normalisations | `<output>/species_level_results.csv`<br>`<output>/ulm_class_scores.csv` | --output |
| Decision rule as it fell | `<output>/decision_rule.csv` | --output |
| Tidy statistics, panel and provenance | `<output>/all_statistics.csv`<br>`<output>/Task7_internal_standard.pdf`<br>`<output>/sessionInfo.txt`<br>`<output>/SECTION.md` | --output |

**Command examples** (not executed by this documentation audit):

Skips the bootstrap intervals on the Spearman correlations; minutes.

```sh
Rscript scripts/workflows/41_internal_standard_renormalisation.R --quick
```

Full run over all seven cohorts and six normalisation arms, 2,000 bootstrap draws.

```sh
Rscript scripts/workflows/41_internal_standard_renormalisation.R --output=results/revision_controls/task07_internal_standard
```

**Important distinctions:**

- The gap, stated plainly: the FCG export carries no internal-standard rows in any tracked file, so the Figure 1D class-level ULM cannot be renormalised. The standards were spiked and are present in every later export from the same facility, but they are absent from the matrix the laboratory supplied. No proxy standard, simulated intensity or reconstructed standard was substituted.
- Seven cohorts do carry standards, 103 in total, and all 103 are informative: each varies more across biological samples (CV 8.4 to 80.6 per cent) than across pooled QC injections (CV 1.1 to 28.7 per cent).
- Stated rule, never revised: P1 class-ULM Pearson r at least 0.90, P2 every class significant under the pipeline keeps its sign, P3 no class becomes significant with the opposite sign. Primary arm IS_global, one median-of-standards offset per sample per ion mode.
- The primary arm fails in three of seven cohorts and that is reported as a failure: CF453 P1 0.887, Lipid treatment Exp3 0.891, Cyp2c38 knockout 0.666 with P2 0.778 and two new opposite-sign classes.
- The failures come from the ion-mode split, not from the standards. The stated IS_pooled arm, one offset per sample, passes the same unchanged rule in six of seven cohorts (P1 0.900 to 0.999; the knockout cohort moves from 0.666 to 0.990 and CF453 from 0.887 to 0.979). Its single failure is GDX on P3 alone, one class on a contrast the manuscript does not report.
- What matters for the paper is positive. Every sex contrast keeps its pattern in every cohort: class-ULM r 0.942 to 0.999 and 95.2 to 100 per cent sign retention, with internal-standard offsets at or below 0.22 log2 and intervals spanning zero in all sex contrasts except the Western-diet one. Both published nulls hold under both normalisations: zero lipids at q below 0.05 in all four Cyp2c38 knockout contrasts and zero in the XX versus XO karyotype contrast.
- New substantive finding in CF453: against the standards the Western-diet effect is about 1 log2 larger in males (+1.08, 95 per cent CI +0.73 to +1.42, p = 1.2e-06) than the TIC-normalised table reports, the expected behaviour of a total-ion-current denominator in a steatosis model. At class level, TG in the sex-by-diet interaction moves from +1.35 (q = 0.25) to +4.82 (q below 0.001): the male-specific Western-diet triacylglycerol gain becomes clearer under the standards, not weaker.
- The honest cost is power, not direction: the count of lipids at BH q below 0.05 falls by roughly a quarter to a half in every cohort, because the denominator is estimated from a dozen spiked features instead of about a thousand measured ones. Effect sizes, ordering and sign are preserved.
- The five published Cyp2c38 network ULM scores keep their sign under every arm, but the male-network score attenuates from -3.73 to -0.17 in the mode-split arm; that attenuation is reported rather than smoothed over.

**Code checked:** [scripts/workflows/41_internal_standard_renormalisation.R](../scripts/workflows/41_internal_standard_renormalisation.R), [docs/workflow_plans/41_internal_standard_renormalisation.md](../docs/workflow_plans/41_internal_standard_renormalisation.md), [results/revision_controls/task07_internal_standard/SECTION.md](../results/revision_controls/task07_internal_standard/SECTION.md), [results/revision_controls/task07_internal_standard/all_statistics.csv](../results/revision_controls/task07_internal_standard/all_statistics.csv), [results/revision_controls/task07_internal_standard/decision_rule.csv](../results/revision_controls/task07_internal_standard/decision_rule.csv), [results/revision_controls/task07_internal_standard/input_inventory.csv](../results/revision_controls/task07_internal_standard/input_inventory.csv), [results/revision_controls/task07_internal_standard/internal_standards.csv](../results/revision_controls/task07_internal_standard/internal_standards.csv), [results/revision_controls/task07_internal_standard/species_level_results.csv](../results/revision_controls/task07_internal_standard/species_level_results.csv), [results/revision_controls/task07_internal_standard/ulm_class_scores.csv](../results/revision_controls/task07_internal_standard/ulm_class_scores.csv).


## Workflow 46

**Sex-biased, GH-responsive liver chromatin behind the gonadal-sex and sex-polarised zonation programmes (revision control, Task 11) — Executable; verified run 19 December 2026 and re-run 20 December 2026 (every CSV byte-identical). Mixed: R1, R3 and R4 supported, R2 returned 'no GH specificity detected' and runs inverted; all reported in full. Contributes two sheets to Table S32, so every chromatin number quoted in the manuscript rests on a published file.**

Tests the manuscript's gonadal-sex-biased hepatocyte programme and its sex-polarised zonation programme against the best-characterised published driver of mouse liver sex bias, the sex difference in growth hormone secretion acting through STAT5, using the Rampersaud et al. (eLife 2023;12:RP91367) reference set of 70,211 mouse liver DNase-hypersensitive sites. Uses the same gene-assignment rule as Figure S6D so the GH/STAT5 chromatin result is directly comparable with the AR and ERalpha cistrome result the reviewer is pressing on.

**Entry:** `scripts/workflows/46_waxman_dhs_sex_chromatin.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 11: the gonadal-sex and sex-polarised zonation programmes against sex-biased, GH-responsive liver chromatin, using the Rampersaud et al. reference set of 70,211 mouse liver DNase-hypersensitive sites under the same gene-assignment rule, gene universe and liftOver chain as the Figure S6D steroid-receptor comparison. All seven stated primaries survive BH. R1 supported: male-biased genes at male-biased sites OR 2.68, female 5.97, monotone across all ten deciles (rho = 0.226). R2 NOT supported and inverted: 0 of 3 contrasts, the pulse-dynamic, STAT5-bound and hypophysectomy-responsive subsets all below 1, a direction also present in the published resource's own gene assignments. R3 supported: zonation genes at matching-sex chromatin, adjusted OR 2.40. R4 supported: sex-biased DHS fold 2.21 against AR 1.37 and ERalpha 1.30. The AR/ERalpha recomputation reproduces Figure S6D exactly, and the zonation specificity control is not clean (rho = 0.039 for a sex-free zonation axis), both reported rather than reconciled. Contributes two sheets to Table S32. See [section 02](../results/current_panels.md#section-02), [section 05](../results/current_panels.md#section-05).

**Validation:** The genome build was established from the files rather than assumed: for the 14,387 DHS target-gene transcription start sites matching exactly one protein-coding GENCODE vM23 locus on the same chromosome, the median absolute offset is 187,362 bp as published and 27 bp after lifting mm9 to mm10, and the GSE130912 peaks overlap the DHS set at 76.9-84.9 per cent in mm9 against 9.4-10.0 per cent after lifting. The AR and ERalpha recomputation reproduces the Figure S6D note exactly: 1,137 of 4,042 sex-biased genes with an AR site (28.1 per cent, p = 6.7e-24) and 2,314 with an ERalpha site (57.2 per cent, p = 3.5e-51), and dividing by the rate in all matched genes rather than in the complement recovers the published 1.27-fold and 1.23-fold, which is the whole of the difference between the two fold columns. Every gene-level and DHS-level statistic in SECTION.md was independently recomputed from the tracked result tables in Python on 19 December 2026 and matched.

**Writes / overwrite behavior:** Writes into --output and --public, creating both if absent, and overwrites the two Table S32 sheets named under --supptable. Reads the download directory and every repository input read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| eLife 91367 Supplementary File 1A DHS reference set<br>70,211 mouse liver DHS in mm9 with sex specificity, GH-pulse dynamic/static class, STAT5 occupancy, hypophysectomy and GH-injection responses, DHS class, the authors' own TAD-based target gene and sex-bias call, and RiPPM-normalised read counts per condition. 2,729 male-biased (834 dynamic / 1,895 static), 1,366 female-biased, 66,116 sex-independent. | `data/external/rampersaud_2023/elife91367_supp1A_dhs_reference_slice.csv.gz` | external<br>all | Shipped in Git<br>Tracked as a 34-column gzipped slice (3.1 MB). The workflow itself reads the source workbook from an untrusted download directory (--downloads), so a re-run needs the public download; every number quoted anywhere rests on the tracked slice and the tracked result tables. |
| GSE130912 B6/CAST liver DNase-seq merged peak sets<br>Strain check only: whether the sex-biased DHS are detectable in Mus musculus castaneus as well as C57BL/6J, since the Western-diet cohort is a CAST x B6 F1. Merged peak lists with no differential statistics, so presence/absence is the only answerable question. | `resource:GSE130912 merged DNase-seq peak BEDs (Female/Male x B6/CAST), read from the download directory given by --downloads` | external<br>all | External package/resource<br>Not copied into the repository; read from the download directory. Every derived number is in results/revision_controls/task11_waxman_dhs/strain_b6_cast.csv. |
| AR / ERalpha binding overlap table<br>Supplies the 20,123-gene universe, the gonadal-sex limma t / logFC / adjusted p, the GENCODE-match flag and the AR and ERalpha site flags, so the head-to-head in R4 runs on an identical universe and rule. The logFC column is a difference of per-gene z-scores, in SD, not a log2 fold change. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS7_AR_ERa_binding_overlap.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| Zonation gene statistics<br>The zone-by-sex interaction t, the sex-free portal-versus-central t used as a specificity control, and the 173 sex-polarised zonation genes (170 in the matched universe). | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_all_gene_t_statistics.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| A priori enzyme panel<br>The 97-enzyme lipid-metabolic panel, 94 of which fall in the matched universe; a secondary test with no decision rule. | `data/RNA/enzyme_panel/enzyme_panel_97_list.csv` | curated<br>all | Shipped in Git<br>Tracked. |
| GENCODE vM23 gene models and mm9 to mm10 chain<br>Gene loci for the +/-10 kb rule and the liftOver chain. Both already tracked for Figure S6D, so nothing was improvised: 70,210 of 70,211 DHS lifted, the one failure dropped rather than guessed. | `data/external/annotation/gencode_vM23_genes_mm10.tsv.gz`<br>`data/external/annotation/mm9ToMm10.over.chain.gz` | curated<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Inventory and genome-build determination | `<output>/input_inventory.csv`<br>`<output>/genome_build_check.csv` | --output |
| Gene-level and DHS-level annotated tables | `<output>/gene_level_table.csv`<br>`<output>/sex_biased_dhs_annotated.csv` | --output |
| Tests, multiplicity and the decision rule as it fell | `<output>/enrichment_tests.csv`<br>`<output>/multiplicity_primary.csv`<br>`<output>/decision_rule.csv`<br>`<output>/strain_b6_cast.csv` | --output |
| Tidy statistics, panel and provenance | `<output>/all_statistics.csv`<br>`<output>/Task11_waxman_dhs.pdf`<br>`<output>/sessionInfo.txt`<br>`<output>/SECTION.md` | --output |
| Public input slice | `data/external/rampersaud_2023/elife91367_supp1A_dhs_reference_slice.csv.gz`<br>`data/external/rampersaud_2023/README.md` | --public |
| Table S32 sheets: sex-biased liver chromatin | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/TableS32_sex_biased_liver_chromatin_tests.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/TableS32_sex_biased_liver_chromatin_genes.csv` | --supptable |

**Command examples** (not executed by this documentation audit):

Inventories the 28 candidate files with bytes and sha256 and determines the genome build, without computing any estimand. This stage was run first, as the plan requires.

```sh
Rscript scripts/workflows/46_waxman_dhs_sex_chromatin.R --stage=inventory
```

Full run: liftOver, gene assignment, 25 enrichment tests, the continuous and adjusted analyses, the strain check and the four-panel figure. 27 s single-threaded.

```sh
Rscript scripts/workflows/46_waxman_dhs_sex_chromatin.R --output=results/revision_controls/task11_waxman_dhs
```

Writes the two Table S32 sheets alongside the control outputs, from the same objects in the same run. Pass --supptable= (empty) to skip them.

```sh
Rscript scripts/workflows/46_waxman_dhs_sex_chromatin.R --supptable=results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables
```

**Important distinctions:**

- One fixed annotation rule, taken unchanged from Figure S6D: a gene carries a site if any peak overlaps its GENCODE vM23 locus extended by 10 kb on both sides. Not a new rule, which is what makes the head-to-head against AR and ERalpha fair: same universe, same windows, same chain, same test, only the peak set changes.
- Stated rule, fixed in writing after the inventory and the build determination and before any estimand was computed, never revised: R1 sex-bias alignment (both tests odds ratio above 1 with the interval lower bound above 1), R2 GH-responsiveness (at least 2 of 3 DHS-level contrasts likewise), R3 zonation (adjusted odds ratio with the interval excluding 1), R4 head-to-head (sex-biased-DHS fold lower bound above both steroid point estimates). BH over exactly seven primaries; the largest adjusted p is 5.3e-05.
- R1 supported. Male-biased genes carry a male-biased DHS at odds ratio 2.68 (2.35-3.07) and female-biased genes a female-biased DHS at 5.97 (5.04-7.05). Directional: the discordant pairings go the other way (0.50) or are far weaker (1.46), the robust tier strengthens both, and locus-width adjustment changes nothing material. Continuous and monotone across all ten deciles: Spearman rho 0.226 (0.210-0.242) between the gonadal-sex t and the gene's chromatin sex score over 15,190 genes.
- R2 returned 'no GH specificity detected' and the association runs inverted. Within the 2,729 male-biased DHS, the pulse-dynamic (0.62, 0.51-0.76), STAT5-bound (0.57, 0.48-0.69) and hypophysectomy-responsive (0.69, 0.57-0.83) subsets are less likely to land at one of our male-biased genes than their counterparts. Zero of three contrasts qualified.
- The inverted R2 is not an artefact of the annotation rule. Labelled post-hoc diagnostics, recorded in section 12 of the plan and carrying no decision: window reachability is identical (77.7 per cent for dynamic and for static), conditioning on reaching a window leaves the result where it was (0.59, 0.57, 0.68), median distance to the transcription start site is comparable (26,122 vs 24,026 bp), and the same direction is present inside the published resource using the authors' own TAD-based target gene and their own sex-bias call, with none of our data (0.80, 0.63-1.00, p = 0.052).
- What must not be overstated in either direction: both classes of sex-biased chromatin are enriched at our male-biased genes (dynamic 2.28, static 2.89). The GH-pulse-driven fraction is associated with the programme; it is simply not preferentially so. The GH-pulse score correlates with our t at rho 0.010 (p = 0.23, null) and adds nothing in a joint model (0.004, -0.155 to 0.162, p = 0.96), while pituitary dependence (-0.073) and acute GH response (+0.052) are non-null in the GH-consistent direction but a twentieth the size of the sex axis.
- R3 supported, and it was the test expected to be under-powered. The 170 sex-polarised zonation genes carry a sex-biased DHS at odds ratio 4.56 (3.24-6.34), and 2.40 (1.65-3.48, p = 4.0e-06) after adjustment for the gene's own absolute gonadal-sex t and log10 locus width. Directional: testes-zonated genes with male-biased DHS 3.98 (2.49-6.16), ovaries-zonated with female-biased 21.0 (10.6-41.2).
- The zonation specificity control is not clean and is reported as such: the sex-free portal-versus-central t correlates with the chromatin sex score at rho 0.039 (0.022-0.056, p = 1.5e-06). Tiny, and six times smaller than the sex axis, but not zero, so part of the zonation association may be a general property of zonated loci.
- R4 supported. On the identical universe and rule, sex-biased DHS enrich at our 4,042 sex-biased genes 2.21-fold (2.04-2.41) against AR 1.37 and ERalpha 1.30, with non-overlapping intervals on the odds-ratio scale too (2.48 against 1.51 and 1.71).
- The sex-independent DHS control row must not be read as 'AR is no better than nothing': its 1.31-fold sits against an arithmetic ceiling of 1.385 at a 72.2 per cent baseline, so the odds-ratio column is the scale-free comparison.
- Claim gate. The data support that the gonadal-sex programme, and the sex-polarised zonation programme beyond its own sex bias, sits at sex-biased liver chromatin, far more strongly than at the AR or ERalpha cistromes. They do not support that the GH-pulse-responsive fraction carries it.
- Could not be checked, each stated rather than worked around: whether these DHS are sex-biased in CAST (GSE130912 carries presence/absence only; of male-biased DHS detected in B6, 74.5 per cent are detectable in CAST, female 57.8 per cent, and nothing in R1-R4 depends on it because Table S13 is the FCG cohort, not the F1 Western-diet cohort); chromatin in our own animals (no ATAC or DNase in either cohort); and which gene each DHS actually regulates (no contact data in the repository).
- Of 28 inventoried files, 17 were inventoried and not used, each with its reason recorded: eLife supplementary files 2-10 and the eight GSE131848 / GSE131852 per-sample workbooks are the raw or per-sample forms of annotations sheet 1A already carries, summary tables, a gene-list comparison rather than the chromatin question, or a different mechanism. Nothing needed was missing, and no proxy, simulation or reconstruction was used anywhere.

**Code checked:** [scripts/workflows/46_waxman_dhs_sex_chromatin.R](../scripts/workflows/46_waxman_dhs_sex_chromatin.R), [docs/workflow_plans/46_waxman_dhs_sex_chromatin.md](../docs/workflow_plans/46_waxman_dhs_sex_chromatin.md), [data/external/rampersaud_2023/elife91367_supp1A_dhs_reference_slice.csv.gz](../data/external/rampersaud_2023/elife91367_supp1A_dhs_reference_slice.csv.gz), [results/revision_controls/task11_waxman_dhs/SECTION.md](../results/revision_controls/task11_waxman_dhs/SECTION.md), [results/revision_controls/task11_waxman_dhs/all_statistics.csv](../results/revision_controls/task11_waxman_dhs/all_statistics.csv), [results/revision_controls/task11_waxman_dhs/decision_rule.csv](../results/revision_controls/task11_waxman_dhs/decision_rule.csv), [results/revision_controls/task11_waxman_dhs/enrichment_tests.csv](../results/revision_controls/task11_waxman_dhs/enrichment_tests.csv), [results/revision_controls/task11_waxman_dhs/gene_level_table.csv](../results/revision_controls/task11_waxman_dhs/gene_level_table.csv), [results/revision_controls/task11_waxman_dhs/genome_build_check.csv](../results/revision_controls/task11_waxman_dhs/genome_build_check.csv), [results/revision_controls/task11_waxman_dhs/input_inventory.csv](../results/revision_controls/task11_waxman_dhs/input_inventory.csv), [results/revision_controls/task11_waxman_dhs/multiplicity_primary.csv](../results/revision_controls/task11_waxman_dhs/multiplicity_primary.csv), [results/revision_controls/task11_waxman_dhs/sex_biased_dhs_annotated.csv](../results/revision_controls/task11_waxman_dhs/sex_biased_dhs_annotated.csv), [results/revision_controls/task11_waxman_dhs/strain_b6_cast.csv](../results/revision_controls/task11_waxman_dhs/strain_b6_cast.csv).


## Workflow 47

**Human MASLD single-nucleus RNA-seq against the Figure 6 diet-by-sex result (revision control, Task 14) — Executable; verified run 19 December 2026 and independently recomputed from its own tables. NEGATIVE: 0 of 3 primaries supported. 202 anchors, Spearman rho 0.127 on log2 fold change, sign concordance 113/202 (0.56) against 0.4905 in 12,423 background genes; 16 lipid classes, rho 0.221, 8/16 signs agreeing; the zonation set only modestly enriched (p = 0.0253). Not a power failure: the same data give 4,114 genes at BH q <= 0.05 for disease grade and none for steatosis (minimum q 0.0568 over 20,323 genes). No human claim is made in the manuscript; the result is reported in the reviewer letter.**

Asks whether the sex-specific Western diet remodelling of Figure 6 is visible in human liver, using published single-nucleus RNA-seq across the steatotic liver disease spectrum. Three primaries, each with its own decision rule: the mouse diet-by-sex anchor genes, the sex-polarised zonation gene set, and the lipid-class direction. The analysis exists to let the manuscript state plainly what human data do and do not support.

**Entry:** `scripts/workflows/47_human_fig6_support.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Supporting role** — Revision control, Task 14: whether the sex-specific Western diet remodelling of Figure 6 is visible in human liver, using published single-nucleus RNA-seq across the steatotic liver disease spectrum. NEGATIVE: 0 of 3 primaries. 202 anchors give Spearman rho 0.127 on log2 fold change and sign concordance 113/202 against 0.4905 in 12,423 background genes; 16 lipid classes give rho 0.221 with 8 signs agreeing; the zonation set is only modestly enriched (p = 0.0253). It is not a power failure, the same data giving 4,114 genes at BH q <= 0.05 for disease grade and none for steatosis. No human claim is made in the manuscript and the result is reported in the reviewer letter. The gene-level Western-diet main effect had to be refitted here, the Figure 6 outputs saving no such table, so that quantity is new rather than a manuscript result. No panel or supplementary table of its own. See [section 06](../results/current_panels.md#section-06).

**Validation:** Every one of the 58 statistics was recomputed independently from the workflow's own committed tables before the result was accepted. One defect was found and fixed: the gene-level table was written before the zonation flag was populated, so the exported column read FALSE for all 12,625 rows; after the fix all 58 statistics were byte-identical and the column reads 103 TRUE. The 59 compared metadata fields show 0 disagreements with the published annotation.

**Writes / overwrite behavior:** Writes only into --output and the two committed slice directories data/external/GSE202379/ and data/external/ST000915/; creates them if absent. Reads the download directory and every repository input read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Human liver single-nucleus RNA-seq across the steatotic liver disease spectrum (GSE202379)<br>Per-sample pseudobulk counts and metadata: sex, disease status, steatosis-activity-fibrosis score, age and patient identifier. | `data/external/GSE202379/` | external<br>all | Shipped in Git<br>Tracked as a CSV slice. The workflow reads the source matrices from an untrusted download directory when re-derived. |
| Human liver lipidomics across the steatotic liver disease spectrum (ST000915)<br>542 named lipid species in 88 samples with diagnosis, sex, BMI, ethnicity, age, AST and ALT, harmonised to the mouse lipid classes. Carries the lipid-class primary. | `data/external/ST000915/` | external<br>all | Shipped in Git<br>Tracked as a CSV slice. The workflow reads the mwTab files from an untrusted download directory when re-derived. |
| Mouse Figure 6 anchors and zonation gene set<br>The mouse side of every comparison. The gene-level Western-diet main effect is refitted here because the Figure 6 outputs save no such table; it is a new quantity, not a manuscript result. | `data/RNA/pseudobulk_csv/wdsd_hepatocytes/`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` | curated<br>all | Shipped in Git<br> |

| Output | Location | Mode |
| --- | --- | --- |
| Gene-level mouse-human comparison | `<output>/gene_level_mouse_human_comparison.csv` | --output |
| Primaries, tests and the decision rule as it fell | `<output>/anchor_concordance.csv`<br>`<output>/zonation_set_test.csv`<br>`<output>/lipid_class_comparison.csv`<br>`<output>/decision_rule.csv` | --output |
| Provenance and tidy statistics | `<output>/input_inventory.csv`<br>`<output>/metadata_agreement.csv`<br>`<output>/all_statistics.csv`<br>`<output>/sessionInfo.txt`<br>`<output>/SECTION.md` | --output |

**Command examples** (not executed by this documentation audit):

Inventories every input with bytes and sha256 and checks the published metadata against the per-sample annotation, without computing any estimand.

```sh
Rscript scripts/workflows/47_human_fig6_support.R --stage=inventory
```

Full run: the mouse Western-diet refit, the 202-anchor concordance against the human steatosis contrast and its 12,423-gene background, the zonation set test, the lipid-class comparison, and the decision rule as it falls.

```sh
Rscript scripts/workflows/47_human_fig6_support.R --stage=analysis
```

**Important distinctions:**

- A negative result; no manuscript text rests on it. Old Figure 6L is association-enrichment, not abundance; the lipid-class comparison is read accordingly.

**Code checked:** [results/revision_controls/task14_human_fig6/SECTION.md](../results/revision_controls/task14_human_fig6/SECTION.md), [results/revision_controls/REPORT.md](../results/revision_controls/REPORT.md).


## Workflow 48

**Origin of the si-Mtmr11 / si-Cyp2d9 shared lipid axis (revision control, Task 48) — Executable; first run 20 December 2026, 10,000 permutations, seed 20261220, and re-run on the deduplicated lipid panel, last on 24 December 2026. Every premise of the brief reproduced from tracked files first. NOT a seed artefact: the two seeds share 1 of 7 bases, no 6-of-7 contiguous overlap, and the cross-seed odds ratios are 0.85 (si-Cyp2d9 arm, Mtmr11 seed, CI 0.56-1.26) and 0.54 (si-Mtmr11 arm, Cyp2d9 seed, CI 0.22-1.13), both below 1. NOT a batch effect: r = 0.873 unblocked, 0.881 with the replicate block in the model, 0.880 with replicate means removed; the design is fully balanced over replicate. The axis is instead a generic transfection response - in the 25 March round, duplexes against Abcb1a, Kitl and Mindy3 carry the same saturation axis, si-Mindy3 correlates with si-Mtmr11 at r = 0.88, and the generic axis matches the round-2 shared axis at rho = 0.4376 (n = 297). On the specificity claim: the 173 networks share ONE 325-lipid membership set exactly (every pairwise Jaccard 1.000; 5.7 effective independent networks), the Mtmr11 network ranks 12 of 173 for its own knockdown (6.6th percentile) against -7.52 for si-Cyp2d9, and the count - 131 of 173 on this panel, against the 133 the manuscript prints - lies far beyond both permutation nulls (medians 4 and 25, P < 1e-4), real and coordinated, but not that many independent findings. si-Cyp2d9 moves more of the 173 networks (139) than si-Mtmr11 does.**

Tests whether the lipid response shared by the si-Mtmr11 and si-Cyp2d9 arms (Pearson r = 0.868 over 554 lipids) is a siRNA seed artefact, a lipidomics batch effect or a real phenotype, and puts a permutation null under the manuscript's "shifts 133 of the 173 sex-polarised zonation networks". Four questions, each with its own decision rule: shared seeds and cross-seed enrichment on Workflow 45's universe; the replicate/plate block; whether the two Mtmr11 rounds used the same duplex; and the rank, overlap and null behind that count, which is 131 of 173 on the deduplicated panel.

**Entry:** `scripts/workflows/48_shared_lipid_axis_origin.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Revision control, Task 48: where the shared si-Mtmr11 / si-Cyp2d9 lipid axis comes from, before the conceded non-specificity of the si-Mtmr11 response is framed as convergent biology. A seed artefact and a batch effect are both excluded on stated rules. The axis is real and reproducible but belongs to transfection rather than to either gene: in the 25 March round, duplexes against Abcb1a, Kitl and Mindy3 produce the same axis, si-Mindy3 correlating with si-Mtmr11 at r = 0.88. All 173 sex-polarised zonation networks share exactly the same 325 lipids, one distinct membership set, worth an effective 5.7 independent networks, so "131 of 173" is far beyond either permutation null yet is not 131 independent findings. The round-2 lipidomics carries no extraction batch, plate position or injection order anywhere in the repository, so the three tests that need those fields are written as NA / NOT RUN rather than approximated. No panel or supplementary table of its own. See [section 03](../results/current_panels.md#section-03), [section 05](../results/current_panels.md#section-05).

**Validation:** The closed-form ULM reproduces the tracked decoupleR zonal scores over 865 values to a maximum absolute difference of 8.9e-15, and the run aborts above 1e-6. The eleven seeds recomputed in base R agree with Workflow 45's Biostrings implementation on all eleven, and all eleven pass the sense-strand self-check. Every premise quoted in the brief was reproduced from tracked files before any new statistic was computed. One repository defect was found and fixed in the same branch: an unquoted comma had broken the column alignment of sirna_duplexes.csv on 19 December, leaving Workflow 45 un-runnable (it aborted at its own self-check) and its duplex_seeds.csv stale; after quoting the field, Workflow 45 reproduces seed_enrichment.csv, cross_seed_odds_ratios.csv and genes_quoted_in_the_letter.csv byte for byte.

**Writes / overwrite behavior:** Writes only into --output, creating it if absent. Every repository input is read read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Round-2 knockdown lipid readout<br>The 554-lipid limma t matrix the manuscript uses, and the 577-lipid per-replicate abundance matrix behind it, which supplies the only grouping variable the batch test can use. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv`<br>`data/metabolomics/transfections_hepatocytes_20250423_merged.csv`<br>`data/metabolomics/lipid_crosswalk.csv` | 49<br>all | Shipped in Git<br>The round carries no extraction batch, plate/well position or MS injection order in any tracked file; the three tests that need them are recorded as NOT RUN rather than approximated. |
| siRNA duplexes and their 3'UTR seed matches<br>The eleven duplexes, the per-gene seed-match matrix and the per-arm gene classification. The seeds are recomputed in base R and must agree with Workflow 45's tracked table. | `data/RNA/primary_hepatocytes/sirna_duplexes.csv`<br>`results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/knockdown_shared_response/FigureS10A_classifications.csv.gz` | 45<br>all | Shipped in Git<br> |
| The 173 sex-polarised zonation networks<br>Network weights for the ULM, and the tracked decoupleR scores the closed-form reimplementation is checked against before use. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv` | 05<br>all | Shipped in Git<br> |
| In vivo gonadal lipid axis<br>The Testes vs Ovaries lipid t, to test whether either arm tracks the in vivo sex axis. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv` | 03<br>all | Shipped in Git<br> |
| Round-1 fits and per-arm target expression<br>The 19 and 25 March lipid limma fits, which carry the unrelated duplexes that decide the question, and the control-well CPM and knockdown depth per arm. | `results/revision_controls/task04_target_expression_gate/round1_lipid_fits.csv`<br>`results/revision_controls/task04_target_expression_gate/arm_table.csv` | 38<br>all | Shipped in Git<br> |

| Output | Location | Mode |
| --- | --- | --- |
| The written answer and its tidy statistics | `<output>/SECTION.md`<br>`<output>/all_statistics.csv`<br>`<output>/input_inventory.csv`<br>`<output>/sessionInfo.txt` | --output |
| Seed test | `<output>/duplex_seeds_recomputed.csv`<br>`<output>/seed_identity_matrix.csv`<br>`<output>/cross_seed_enrichment_with_ci.csv` | --output |
| Batch test and the two rounds | `<output>/batch_within_replicate.csv`<br>`<output>/batch_models.csv`<br>`<output>/round1_arm_correlations.csv` | --output |
| The specificity claim | `<output>/network_ranks_mtmr11.csv`<br>`<output>/permutation_null_counts.csv` | --output |
| Figure and its source data | `<output>/Task48_shared_axis.pdf`<br>`<output>/figure_panel_a_source.csv`<br>`<output>/figure_panel_b_source.csv` | --output |

**Command examples** (not executed by this documentation audit):

Full run with the defaults (10,000 permutations, seed 20261220): reproduces the premises, the seed test, the batch test, the two-round comparison, the network ranks and both permutation nulls, and draws the two-panel figure. About three minutes.

```sh
Rscript scripts/workflows/48_shared_lipid_axis_origin.R
```

Quick check into a scratch directory; every statistic but the two permutation nulls is deterministic and unchanged.

```sh
Rscript scripts/workflows/48_shared_lipid_axis_origin.R --permutations=1000 --output=<scratch>
```

**Important distinctions:**

- Addresses the framing of a main conclusion. The decisive evidence is the 25 March round, not the round-2 data the brief started from: it is the only round in which duplexes against unrelated genes were measured on the same lipid panel. Question 3 is reported as non-discriminating by the stated rule, because both Mtmr11 rounds used duplex s101451.
- The manuscript's "133 of 173" is 131 of 173 on the deduplicated panel. The count is confirmed as a count, far beyond both permutation nulls, but it should not be read as that many independent findings: the 173 networks are 173 weightings of one 325-lipid set, worth an effective 5.7 independent networks.

**Code checked:** [results/revision_controls/task48_shared_lipid_axis/SECTION.md](../results/revision_controls/task48_shared_lipid_axis/SECTION.md), [results/revision_controls/task48_shared_lipid_axis/all_statistics.csv](../results/revision_controls/task48_shared_lipid_axis/all_statistics.csv).


## Workflow 49

**One row per lipid in every lipidomics experiment — Executable; verified run 22 December 2026**

Deduplicate the facility's curated MS-DIAL exports of 13 experiments: rows with the same name, or with the same formula and retention time across ion modes or adducts, are one lipid; the row with the highest pooled-QC intensity is kept with its own values and name.

**Entry:** `scripts/workflows/49_lipid_feature_dedup.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S10D](../results/current_panels.md#figs10d), [Figure S15G](../results/current_panels.md#figs15g), [Figure S19A](../results/current_panels.md#figs19a), [Figure S19B](../results/current_panels.md#figs19b).

**Supporting role** — Lipid tables behind every lipid analysis: one row per lipid in each experiment (49), and the match of each experiment to the FCG liver reference (50). See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 03](../results/current_panels.md#section-03), [section 04](../results/current_panels.md#section-04), [section 05](../results/current_panels.md#section-05), [section 06](../results/current_panels.md#section-06).

**Validation:** Stops on an unreviewed "Others" annotation, a repeated lipid name or a missing sample column.

**Writes / overwrite behavior:** Requires a fresh output directory. --promote replaces the tables in data/metabolomics.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Curated MS-DIAL exports per experiment and ion mode<br>Verbatim exports, injection roles and sample identifiers. | `data/metabolomics/manifest.csv`<br>`data/metabolomics/*_neg.csv`<br>`data/metabolomics/*_pos.csv`<br>`data/metabolomics/*/*_injections.csv`<br>`data/metabolomics/*/*_samples.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Deduplicated tables, feature ledgers and summary | `<output>/<experiment>/<experiment>_lipids.csv`<br>`<output>/<experiment>/<experiment>_feature_ledger.csv`<br>`<output>/lipid_feature_dedup_summary.csv` | --output |
| Tables read by the lipid workflows | `data/metabolomics/<experiment>_merged.csv`<br>`data/metabolomics/<experiment>/<experiment>_feature_ledger.csv`<br>`data/metabolomics/lipid_feature_dedup_summary.csv` | --promote |

**Command examples** (not executed by this documentation audit):

Writes the tables in seconds (standard library only).

```sh
python3 -I scripts/workflows/49_lipid_feature_dedup.py --output=results/runs/lipid_dedup
```

**Important distinctions:**

- Identification, normalisation and names are the lipidomics facility's; only the merging of duplicate rows is added.

**Code checked:** [scripts/workflows/49_lipid_feature_dedup.py](../scripts/workflows/49_lipid_feature_dedup.py), [scripts/core/lipid_feature_dedup.py](../scripts/core/lipid_feature_dedup.py).


## Workflow 50

**Matching lipids between experiments — Executable; verified run 22 December 2026**

Match the lipids of each experiment to the FCG liver reference by molecular formula and retention time (0.10 min after run and class shift correction), and give matched lipids their FCG name.

**Entry:** `scripts/workflows/50_lipid_crosswalk.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Gonadal sex organizes a hepatocyte gene-lipid network](../results/current_panels.md#section-03b) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04) · [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05) · [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S10D](../results/current_panels.md#figs10d), [Figure S15G](../results/current_panels.md#figs15g), [Figure S19A](../results/current_panels.md#figs19a), [Figure S19B](../results/current_panels.md#figs19b).

**Supporting role** — Lipid tables behind every lipid analysis: one row per lipid in each experiment (49), and the match of each experiment to the FCG liver reference (50). See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 03](../results/current_panels.md#section-03), [section 04](../results/current_panels.md#section-04), [section 05](../results/current_panels.md#section-05), [section 06](../results/current_panels.md#section-06).

**Validation:** Stops below 30 anchor ions per mode, on an FCG lipid matched twice or on a repeated canonical name.

**Writes / overwrite behavior:** Requires a fresh output directory. --promote replaces data/metabolomics/lipid_crosswalk.csv.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Workflow 49 tables and ledgers<br>Ions with their formula, adduct and retention time; the FCG matrix flags the analysed lipids. | `data/metabolomics/*_merged.csv`<br>`data/metabolomics/*/*_feature_ledger.csv`<br>`data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Crosswalk, ion pairs, retention-time maps, class offsets and summary | `<output>/lipid_crosswalk.csv`<br>`<output>/lipid_crosswalk_ion_pairs.csv`<br>`<output>/lipid_crosswalk_rt_map.csv`<br>`<output>/lipid_crosswalk_class_offsets.csv`<br>`<output>/lipid_crosswalk_summary.csv` | --output |
| Crosswalk read by the lipid workflows | `data/metabolomics/lipid_crosswalk.csv` | --promote |

**Command examples** (not executed by this documentation audit):

Writes five CSV files in under a minute (pandas and statsmodels).

```sh
python3 -I scripts/workflows/50_lipid_crosswalk.py --output=results/runs/lipid_crosswalk
```

**Important distinctions:**

- Lipids with an FCG name but a different retention time are not matched and carry an @experiment suffix.

**Code checked:** [scripts/workflows/50_lipid_crosswalk.py](../scripts/workflows/50_lipid_crosswalk.py), [scripts/core/lipid_crosswalk.R](../scripts/core/lipid_crosswalk.R), [scripts/core/lipid_intake_wf49.R](../scripts/core/lipid_intake_wf49.R).


## Workflow 51

**Standard-diet lipid sex bias in pure C57BL/6J against the F1 cohort — Executable; the comparison first run 22 December 2026 and reproduced byte-for-byte on 23, 24 and 27 December 2026; the panels drawn 27 December 2026. 222 of the 310 lipids sex-biased on CF453 standard diet (BH q <= 0.05) go the same way in B6 (71.61 %), permutation p = 0.131 over all 924 relabellings; 13 of the 18 lipid classes with at least five shared species agree in direction. The direction is reproduced in a second background; the permutation does not let that be called more than consistent.**

Figure 6 and Figure S19 rest on CF453, an F1 hybrid cohort, so a reviewer can answer that their standard-diet sex differences are an artefact of the F1 background or of the age rather than of sex. CSB343 is an independent pure C57BL/6J liver lipidome of similar age (Janvier Labs), six females and six males, standard diet only, measured in its own batch. This workflow asks whether the lipids that differ by sex on CF453 standard diet differ in the same direction there, writes the ten comparison tables, and draws Figures S19A and S19B from them. It recomputes nothing at drawing time.

**Entry:** `scripts/workflows/51_b6_vs_f1_standard_diet.R`

**Manuscript sections** — [Chronic Western diet remodels gene-lipid programs in a sex-specific manner](../results/current_panels.md#section-06)

**Manuscript references** — [Figure S19A](../results/current_panels.md#figs19a), [Figure S19B](../results/current_panels.md#figs19b).

**Validation:** Agreement is tested by enumerating all choose(12, 6) = 924 relabellings of the twelve B6 mice, never by a binomial test: the lipids are strongly correlated, so the independence a binomial test assumes fails and it returns a p value far too small. The drawing step recomputes no statistic; it reads the tables the analysis step has just written and stops if the result it draws is no longer the saved one (310 lipids, 222 agreeing, the 148/125 and 162/97 splits, 18 classes with 13 agreeing) or if any point has grown past its axis. The run stops unless both panels are drawn.

**Writes / overwrite behavior:** Writes only under --output, which must not exist; every repository input is read read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Pure C57BL/6J liver lipidome (CSB343)<br>Six female and six male 38-week-old C57BL/6J livers on standard diet, one batch; 1,492 lipids pass the QC-CV <= 30 % cut. | `data/metabolomics/b6_38wk_liver_csb343_merged.csv`<br>`data/metabolomics/b6_38wk_liver_csb343/b6_38wk_liver_csb343_samples.csv` | 49<br>all | Shipped in Git<br>The data/ files ship in Git; the ../misc/ files are held outside Git, in the misc folder beside the repository. |
| Chronic diet cohort lipidome (CF453)<br>Seven mice per sex on each of standard and Western diet; the cohort Figure 6 is built on. 1,015 lipids pass the same cut, 812 are measured in both cohorts. | `data/metabolomics/cf453_liver_diet_20260617_merged.csv`<br>`data/metabolomics/cf453_liver_diet_20260617/cf453_liver_diet_20260617_samples.csv` | 49<br>all | Shipped in Git<br>The data/ files ship in Git; the ../misc/ files are held outside Git, in the misc folder beside the repository. |
| Lipid name crosswalk<br>Harmonises the two cohorts' annotations and carries the retention-time status that defines the conservative subset. | `data/metabolomics/lipid_crosswalk.csv` | 50<br>all | Shipped in Git<br>Held outside Git, in the misc folder beside the repository. |
| FCG lipid fit<br>Defines the FCG male- and female-biased lipid sets behind the per-mouse gap, the quantity Figure S20B plots. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| The comparison | `<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/effects.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/agreement.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/agreement_rt.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/opposite.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/opposite_classes.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/classes.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/cohorts.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/gap.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/gap_sex.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/gap_per_mouse.csv` | --output |
| Figures S19A and S19B and their source data | `<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/panels/FigureS19A.pdf`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/panels/FigureS19B.pdf`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/source_data/FigureS19A_lipids.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/source_data/FigureS19B_classes.csv` | --output |
| Provenance | `<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/input_sha256.csv`<br>`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/sessionInfo.txt` | --output |

**Command examples** (not executed by this documentation audit):

Full run: the ten comparison tables and both panels, in under a minute.

```sh
Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --output=<dir>
```

Recomputes and prints every table without writing anything.

```sh
Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --validate-only
```

**Important distinctions:**

- Direction is comparable between the two cohorts and effect size is not: they are different batches on different genetic backgrounds. The half-gap of gap_sex.csv is deliberately not drawn, because B6 standard diet (0.770) happens to sit beside CF453 Western diet (0.751) and three bars side by side would read as evidence about diet, which this comparison cannot give.
- CSB343 has no Western-diet arm. Nothing here tests whether Western diet widens the sex difference; that claim rests on CF453 alone.
- The lipids tested are chosen by their CF453 significance, so their B6 effects are shrunk towards zero by regression to the mean. Direction agreement is unaffected; the ratio of the two effect sizes is not.
- The analysis and the drawing live in scripts/reports/b6_vs_f1_standard_diet_sex_bias.R and scripts/reports/b6_vs_f1_standard_diet_panels.R, which this workflow sources rather than copies. The output names are deliberately cohort-neutral: the same comparison serves the Blakytny manuscript's last figure.

**Code checked:** [results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/README.md](../results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/README.md), [results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/agreement.csv](../results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/tables/agreement.csv).


## Workflow 44

**Xenium hepatocytes counted as cells and as nuclei — Executable; verified run 25 December 2026 (21 s, 2.3 GB)**

Measure how much binucleation inflates a nucleus-based pericentral proportion, by counting the same Xenium hepatocytes as cells (binucleated cells merged) and as nuclei, with the liver core as the replicate. Answers the Goldfarb et al. 2022 binucleation objection. Second step: audit whether the genes the Xenium zonation call rests on are themselves sex-biased.

**Entry:** `scripts/workflows/44_xenium_cell_vs_nucleus.py`

**Manuscript sections** — [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Supporting role** — Revision control: whether Figure S14G's per-nucleus pericentral proportion is inflated by hepatocyte binucleation, the alternative Goldfarb et al. 2022 raise for the same direction of effect. Xenium outlines are merged into cells so the same tissue can be counted both ways. Counting nuclei rather than cells moves the female-male pericentral difference by -0.32 pp (95% CI -0.53 to -0.10) on the published merge and -0.12 pp (-0.48 to +0.25) on the all-candidate merge, i.e. the artefact is present but an order of magnitude too small, and it runs against the published direction. Binucleated hepatocytes are periportally enriched (Central - Portal -8.47 pp, CI -10.35 to -6.60), not pericentrally, and a female excess of binucleation is not established (+0.71 pp, CI -0.84 to +2.27). Reported honestly against itself: the Xenium panel does not reproduce Figure S14G's magnitude (Central/all-hep +0.17 pp, CI -4.59 to +4.93), the cohort is 5 female and 5 male, and the Xenium zonation call is not marker-independent - it rests on 17 genes of which the only Central-high ones, Cyp2e1 and Glul, are themselves sex-biased. No panel or supplementary table of its own. See [section 04](../results/current_panels.md#section-04).

**Validation:** --validate-only checks the bundle, the repository inputs and the Python packages; writes nothing.

**Writes / overwrite behavior:** Refuses an existing non-empty output directory; --promote is the only write under results/current.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Xenium output files (BioImage Archive S-BIAD3448)<br>Counts, cell centroids and nucleus outlines of the ten-core microarray, five female and five male wild-type livers. | `<bundle>/cell_feature_matrix.h5`<br>`<bundle>/cells.csv.gz`<br>`<bundle>/nucleus_boundaries.csv.gz` | external<br>all (--bundle) | External / runtime-supplied<br>Public; fetch with scripts/workflows/10_xenium_analysis.py --fetch=DIR, which checks the files against docs/provenance/xenium_s_biad3448_snapshot.json. |
| Workflow 10 geometry, panel and frozen annotation<br>The touching-nucleus rule, the merge plan, the marker filter and the microarray grid are imported from Workflow 10 so the two cannot drift apart; the annotation gives each cell its type. | `scripts/workflows/10_xenium_analysis.py`<br>`support/FCGL_Xenium_Panel.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/cell_type_annotations.csv` | 10<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 02 hepatocyte sex effects<br>Testes vs Ovaries hepatocyte FDR decides which Xenium zonation markers are sex-biased, the Workflow 29 criterion. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | 02<br>marker audit | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Workflow 29 zonation marker list<br>Which markers are in the published30 snRNA-seq zonation score, so the overlap with the Xenium markers can be named. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/tables/marker_sets.csv` | 29<br>marker audit | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Statistics, per-core measures and tests | `<output>/xenium_cell_vs_nucleus_statistics.csv`<br>`<output>/tables/per_core_measures.csv`<br>`<output>/tables/sex_tests.csv`<br>`<output>/tables/inflation.csv`<br>`<output>/tables/binucleation_by_zone.csv`<br>`<output>/tables/zonation_marker_sex_bias.csv`<br>`<output>/checks/pair_accounting.csv`<br>`<output>/run_info.json` | --output |
| Published 25 December 2026 run | `results/current/04_pericentral_and_periportal_hepatocyte_bias/xenium_cell_vs_nucleus/` | promoted copy (--promote) |

**Command examples** (not executed by this documentation audit):

Checks inputs and environment; writes nothing.

```sh
python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=XENIUM_DIR --validate-only
```

Runs both definitions and publishes the tables (21 s, one core, 2.3 GB).

```sh
python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=XENIUM_DIR --output=results/runs/workflow44_cellvsnucleus_DATE --promote
```

**Important distinctions:**

- The replicate unit is the mouse (one liver core per mouse), never the cell: 5 female against 5 male. Treating nuclei as replicates is the flaw the workflow exists to test.
- Cohort: 10 wild-type C57BL/6J mice, NOT the 43 Four Core Genotypes mice of Figure S14G. Never present it as a re-analysis of Figure S14G.
- Headline: counting nuclei instead of cells moves the female-minus-male pericentral share by -0.32 pp (95% CI -0.53 to -0.10) under the published merge and -0.12 pp (-0.48 to +0.25) over all candidate pairs. The sign is negative under every definition, so nucleus counting makes females look less pericentral, not more, and the magnitude is under one point against the 8.2-point Figure S14G gap.
- Goldfarb's second premise fails here: binucleation is periportally enriched, per-core paired Central minus Portal -8.47 pp (CI -10.35 to -6.60) published, -6.15 pp (-7.89 to -4.42) candidate. Binucleation is not established as female-biased (+0.71 pp, CI -0.84 to +2.27).
- 5 against 5 gives 80% power at 6.60 pp on the pericentral share, so the cohort cannot test a sex difference of Figure S14G's size. The inflation estimate is unaffected, being a within-core paired comparison of two ways of counting the same objects.
- Marker audit: of the seven hepatocyte zonation genes the Xenium clustering rests on, four (Cyp2e1, Glul, Cyp2f2, Sds) are sex-biased and are by name four of the eleven published30 markers that compromised the Figure S14G score. The only two Central-high genes on the panel are both sex-biased, so a sex-neutral Xenium zonation call is not constructible. The Xenium pericentral share by sex is therefore NOT independent corroboration of zonal composition and must not be cited as such.
- No figure panel.

**Code checked:** [scripts/workflows/44_xenium_cell_vs_nucleus.py](../scripts/workflows/44_xenium_cell_vs_nucleus.py).


## Workflow 52

**Protein versus RNA sex bias on the lipid-metabolic enzyme panel, on one detection universe — Executable; run 29 December 2026 from committed inputs only, no refitting. Verdict REAL, not detection: on the 6,306-gene shared universe the RNA odds ratio is 1.221 (Fisher p = 0.49) and 1.064 once protein abundance is held fixed, while protein is 3.248 (p = 7.5e-06) and 2.518 after the same adjustment; the ratio of the two odds ratios is 2.661 (95 % CI 1.288-5.497, p = 0.0082). The control reproduces the committed RNA odds ratio of 1.012 (p = 1.00) from its own background, so the manuscript's 1.05 and 1.67 are both superseded. Two asymmetries are reported rather than removed and belong in any legend: the protein arm is intact male versus intact female, so gonadal and chromosomal sex are confounded there, and it is whole liver against a hepatocyte transcriptome. Sample size and global call rate both favour the RNA arm, so neither explains the contrast.**

The Results and the Discussion state that the gonadal sex bias on the lipid-metabolic enzyme panel is carried more clearly by protein than by RNA, and the contrast is proposed as a main Figure 2 panel. The two odds ratios were first computed on different gene universes - 6,724 detected proteins against 13,827 genes passing filterByExpr - and lipid-metabolic enzymes are abundant, so they are over-represented among detected proteins before sex bias is considered. This workflow recomputes the RNA enrichment restricted to the proteome-detected genes, so both arms share one universe, one panel definition and one calling rule, adds a protein-abundance-stratified estimate for each arm and a stacked logistic interaction that tests the two odds ratios against each other, and writes the committed source a main panel would read.

**Entry:** `scripts/workflows/52_enzyme_protein_vs_rna_universe.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Manuscript references** — [Figure S7E](../results/current_panels.md#figs7e), [Figure S7F](../results/current_panels.md#figs7f).

**Supporting role** — Sex bias of the lipid enzymes in a second liver proteome, the wild-type arm of the Cyp2c38 heterozygous-knockout cohort: the sources of Figures S7E and S7F. See [section 03](../results/current_panels.md#section-03), [section 02](../results/current_panels.md#section-02).

**Validation:** The run stops unless the published RNA odds ratio reproduces from its own committed background to within 5e-3 of the conditional MLE 1.0122, because nothing downstream would mean anything otherwise. The shared universe is asserted to carry the identical panel on both arms. Every enrichment is reported as the conditional MLE, the sample odds ratio, the exact confidence interval and the four cell counts, so a reader can refit any of them; the protein-versus-RNA difference is tested by the in_panel x arm interaction rather than inferred from two separate tests, and each arm also carries a Mantel-Haenszel estimate across ten shared protein-abundance deciles.

**Writes / overwrite behavior:** Writes into --output, creating it if absent, and one source table into --source-data, which defaults to the promoted enzyme-panel source_data folder and is otherwise placed beside --output. Every repository input is read read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Hepatocyte gonadal-sex background behind the enzyme panel<br>The 2x2 behind the published RNA odds ratio: 13,827 genes passing filterByExpr in hepatocytes, in_panel marking the 89 expressed panel enzymes and bh_hit marking BH FDR < 0.05 on the FCG gonadal-sex contrast over 43 hepatocyte pseudobulk profiles, with the substrate-preference group of each enzyme. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/enzyme_sex_bias_by_group_background.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/enzyme_sex_bias_by_group.csv` | 26<br>all | Shipped in Git<br>Tracked. |
| Bulk liver TMT sex-bias fit<br>limma fit of the vsn-transformed fractionated TMT run P3225, 6 intact WT male against 6 intact WT female whole livers, 6,724 proteins with logFC, AveExpr, t, P.Value and BH adj.P.Val. The protein arm of the comparison and the source of the abundance strata. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv` | 02<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| The comparison | `<output>/all_statistics.csv`<br>`<output>/panel_enzymes_protein_vs_rna.csv`<br>`<output>/confounds.csv`<br>`<output>/decision_rule.csv` | --output |
| Panel source for the proposed Figure 2 enrichment comparison | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/Figure2_protein_vs_rna_enrichment_source.csv` | --source-data |
| Provenance | `<output>/sessionInfo.txt` | --output |

## Workflow 53

**The lipid-enzyme sex bias in a second, independent liver proteome (P4562 wild-type arm) — Executable; run 29 December 2026 from committed inputs only. REPLICATED and AGREED. On the 6,008-gene three-layer universe the Astral wild-type arm gives a conditional odds ratio of 2.147 (Fisher p = 0.0036) and 1.831 once protein abundance is held fixed (p = 0.029), beside the TMT arm's 3.330 and 2.582 and the RNA arm's 1.263 (p = 0.41) and 1.096. The two proteomes' moderated t statistics correlate at Pearson r = +0.823 (p = 7.4e-16) over the 60 panel enzymes both quantify, 49 of 60 agreeing in sign and 37 of the 39 either calls at BH < 0.05. The formal in_panel x arm interaction against RNA is 2.638 (p = 0.0093) for the TMT arm and 1.700 (p = 0.154) for the smaller Astral arm, which is reported as it stands. The P4562 wild-type fit itself carries 8,263 proteins, 2,480 called at BH < 0.05. NEITHER protein arm separates gonadal from chromosomal sex and both are whole liver, so they report SEX bias; the gonadal attribution rests on the RNA arm.**

Workflow 52 established the protein-versus-RNA contrast on the lipid-metabolic enzyme panel from ONE proteome, the twelve-channel fractionated TMT run P3225. This workflow adds the second liver proteome the repository holds - P4562, the Astral DIA-NN run of the CSB327 Cyp2c38 hetKO cohort - using its WILD-TYPE CONTROL ARM ALONE, 8 female WT and 7 male WT, which is an intact male-versus-female liver contrast of exactly the kind P3225 is, on different animals, a different instrument and a different quantification method. It asks two things and draws each as a panel (Figure S7E and Figure S7F): whether the panel's sex bias enriches among sex-biased proteins in the second proteome as it does in the first, on a universe shared by all three layers, and whether the two proteomes agree gene by gene on which panel enzymes are sex-biased and in which direction.

**Entry:** `scripts/workflows/53_enzyme_protein_second_proteome.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Manuscript references** — [Figure S7E](../results/current_panels.md#figs7e), [Figure S7F](../results/current_panels.md#figs7f).

**Supporting role** — Sex bias of the lipid enzymes in a second liver proteome, the wild-type arm of the Cyp2c38 heterozygous-knockout cohort: the sources of Figures S7E and S7F. See [section 03](../results/current_panels.md#section-03), [section 02](../results/current_panels.md#section-02).

**Validation:** The Workflow 52 control is re-run first and stops the script unless the published RNA odds ratio reproduces from its own committed background to within 5e-3 of the conditional MLE 1.0122. The P4562 arm is joined through cyp2c38ko_liver_samples.csv and never by replicate number, the key's own checks run, and the wild-type arm is asserted to be 8 female and 7 male. The facility filter and quantile normalisation are reused unchanged from scripts/core/cyp2c38_protein_pairing.R, which reproduces the delivered values. The sign of the contrast is asserted male minus female on four canonical sex-biased liver enzymes, and the three-layer universe is asserted to carry the identical panel on all three arms. Every enrichment is reported as the conditional MLE, the sample odds ratio, the exact interval and the four cell counts.

**Writes / overwrite behavior:** Writes into --output, creating it if absent, and two panel source tables into --source-data, which defaults to the promoted enzyme-panel source_data folder and is otherwise placed beside --output. Every repository input is read read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Hepatocyte gonadal-sex background behind the enzyme panel<br>The 2x2 behind the published RNA odds ratio: 13,827 genes passing filterByExpr in hepatocytes, in_panel marking the 89 expressed panel enzymes and bh_hit marking BH FDR < 0.05 on the FCG gonadal-sex contrast over 43 hepatocyte pseudobulk profiles, with the substrate-preference group of each enzyme. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel_expanded/source_data/enzyme_sex_bias_by_group_background.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel_expanded/source_data/enzyme_sex_bias_by_group.csv` | 26<br>all | Shipped in Git<br>Tracked. |
| Bulk liver TMT sex-bias fit<br>limma fit of the vsn-transformed fractionated TMT run P3225, 6 intact WT male against 6 intact WT female whole livers, 6,724 proteins with logFC, AveExpr, t, P.Value and BH adj.P.Val. The protein arm of the comparison and the source of the abundance strata. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| Astral DIA liver proteome of the CSB327 Cyp2c38 hetKO cohort (P4562)<br>Facility gene-level maxLFQ matrix, 8,999 proteins x 32 mice, named by mouse, with a sample sheet. Only the 15 WILD-TYPE columns are used - 8 female and 7 male. | `data/proteomics/cyp2c38ko_liver_proteomics.csv`<br>`data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv` | external<br>subset | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| The second-proteome comparison | `<output>/all_statistics.csv`<br>`<output>/p4562_wt_differential.csv`<br>`<output>/panel_enzymes_two_proteomes.csv`<br>`<output>/confounds.csv`<br>`<output>/decision_rule.csv` | --output |
| Panel sources for Figure S7E and Figure S7F | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/FigureS7E_enzyme_enrichment_three_layers_source.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/FigureS7F_panel_enzyme_two_proteomes_source.csv` | --source-data |
| Provenance | `<output>/sessionInfo.txt` | --output |

## Workflow 54

**The lipid-enzyme sex bias in the human liver proteome (GTEx, Fang et al. 2026) — Executable; run 29 December 2026 from committed inputs only. At p < 0.05, 50 of 219 panel enzymes (22.8%) differ between men and women against 863 of 8,084 other proteins (10.7%), odds ratio 2.48 (95% CI 1.75-3.44), label-shuffle p = 0.034.**

Asks whether the 324-enzyme panel is sex-biased in human liver protein, and whether it differs between women aged 50 and over and women under 50 (GTEx records no menopausal status). Writes the sources of Figure S7G, which scripts/reports/human_proteome_panel.R draws.

**Entry:** `scripts/workflows/54_human_liver_proteome.R`

**Manuscript sections** — [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03)

**Manuscript references** — [Figure S7G](../results/current_panels.md#figs7g).

**Supporting role** — Human liver proteome: the sources of Figure S7G. See [section 03](../results/current_panels.md#section-03).

**Validation:** Stops unless the donor table matches the matrix columns, the cohort is 89 men and 41 women and the panel is 324 genes. Enrichment and group p values come from 5,000 shuffles of the donor labels within covariate strata. Liver ischaemic time and a 60-and-over cut are run as sensitivity analyses.

**Writes / overwrite behavior:** Writes into --output and --source-data, which default to the committed locations. Inputs are read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| GTEx liver proteome (Fang et al. 2026)<br>Protein values rank-normalised per protein for 130 donors, with sex, age decade, Hardy scale and liver ischaemic time from the open GTEx v10 annotations. | `data/external/fang_2026/pQTL_Input.Liver_20250215.protein_normalized.tsv.gz`<br>`data/external/fang_2026/liver_proteome_donors.csv` | external<br>all | Shipped in Git<br>Tracked. |
| The lipid-enzyme panel<br>The 324 expressed enzymes and their groups. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel_expanded/source_data/enzyme_sex_bias_by_group.csv` | 26<br>all | Shipped in Git<br>Tracked. |
| Bulk liver TMT sex-bias fit<br>The mouse column of Figure S7G. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv` | 02<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Enrichment and per-protein tests | `<output>/enrichment.csv`<br>`<output>/all_proteins.csv` | --output |
| Sources of Figure S7G | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/FigureS7G_human_proteome_points.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/FigureS7G_human_proteome_group_tests.csv` | --source-data |

## Workflow 55

**Cross-cohort conservation of the Four Core Genotypes results — Executable; run 30 December 2026 from committed inputs and the Workflow 50 crosswalk. Direction agreement with FCG: lipids 74-90% in seven cohorts, genes 73-93% and transcription factors 89-100% in seven, zonation 71-92% and its sex dependence 70-77%. Enzyme enrichment is significant in both proteomes and in one of six transcriptomes on the shared universe.**

Tests whether the FCG lipid, gene, transcription factor, enzyme and zonation results recur in every other adult cohort that has the measurement. Feature sets come from FCG, and direction agreement is tested by relabelling samples. scripts/reports/cross_cohort_conservation_panels.R draws Figures S1I, S5F, S7C and S17A.

**Entry:** `scripts/workflows/55_cross_cohort_conservation.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatic lipid composition](../results/current_panels.md#section-01) · [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Gonadal sex bias falls on individual lipid enzymes that set acyl chain length](../results/current_panels.md#section-03) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S1I](../results/current_panels.md#figs1i), [Figure S5F](../results/current_panels.md#figs5f), [Figure S7C](../results/current_panels.md#figs7c), [Figure S17A](../results/current_panels.md#figs17a).

**Supporting role** — Recurrence of the FCG lipid, gene, enzyme and zonation results in the other cohorts. Its panels are Figures S1I, S5F, S7C and S17A. See [section 01](../results/current_panels.md#section-01), [section 02](../results/current_panels.md#section-02), [section 03](../results/current_panels.md#section-03), [section 04](../results/current_panels.md#section-04).

**Validation:** Stops unless FCG has 648 sex-biased lipids and 4,103 genes and the panel is 324 of 13,827 genes. The permutation statistic must equal limma's moderated t, the regulon score must equal decoupleR's, and both proteome fits must match the saved ones (r > 0.999).

**Writes / overwrite behavior:** Writes into --output, which defaults to results/current. Inputs are read-only.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Liver lipidomes of six cohorts<br>Male and female control mice of each cohort. | `data/metabolomics/b6_38wk_liver_csb343_merged.csv`<br>`data/metabolomics/cyp2c38ko_liver_20260609_merged.csv`<br>`data/metabolomics/pnpla3ko_liver_20250424_merged.csv`<br>`data/metabolomics/gdx_hormone_csb177_merged.csv`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106_merged.csv`<br>`data/metabolomics/cf453_liver_diet_20260617_merged.csv` | 49<br>all | Shipped in Git<br>Tracked. |
| Sorted-fraction lipidome by ion mode<br>Per-mouse zonation of the ions matched to imaging. | `data/metabolomics/sorted_hepatocytes_exp1_20261106_neg.csv`<br>`data/metabolomics/sorted_hepatocytes_exp1_20261106_pos.csv` | external<br>all | Shipped in Git<br>Tracked. |
| Lipid name crosswalk<br>Names each cohort's lipids as in FCG. | `data/metabolomics/lipid_crosswalk.csv` | 50<br>all | Shipped in Git<br>Outside the repository. |
| FCG lipid sex effects<br>The 648 sex-biased lipids and all effects. | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` | 03<br>all | Shipped in Git<br>Tracked. |
| FCG hepatocyte sex effects and TMT proteome fit<br>The 4,103 sex-biased genes; the saved proteome fit to match. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/tval_full_df.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv` | 02<br>all | Shipped in Git<br>Tracked. |
| Hepatocyte pseudobulk and sorted-hepatocyte counts<br>Per-mouse counts, whole hepatocytes and by zone. | `data/RNA/cell_type_counts/gdx_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/gdx_zonation/counts.csv`<br>`data/RNA/pseudobulk_csv/wdsd_hepatocytes/counts_part001.csv`<br>`data/RNA/pseudobulk_csv/current_wdsd_zonation/counts_part001.csv`<br>`data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv` | external<br>all | Shipped in Git<br>Tracked. |
| Pnpla3 control contrasts<br>Saved sex contrasts; no per-mouse data. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/pnpla3_zonation/sex_contrast_controls_hepatocytes.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/pnpla3_zonation/sex_contrast_controls_by_zone.csv` | external<br>all | Shipped in Git<br>Tracked. |
| Liver proteomes<br>Wild-type mice of both proteomes. | `data/proteomics/wt_liver_proteomics.csv`<br>`data/proteomics/cyp2c38ko_liver_proteomics.csv`<br>`data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv` | external<br>all | Shipped in Git<br>Tracked. |
| Saved Astral proteome fit<br>The fit the refit must match. | `results/revision_controls/enzyme_protein_second_proteome/p4562_wt_differential.csv` | 53<br>all | Shipped in Git<br>Tracked. |
| Lipid-enzyme panel<br>The 324 enzymes and the FCG background. | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel_expanded/source_data/enzyme_sex_bias_by_group_background.csv` | 26<br>all | Shipped in Git<br>Tracked. |
| Regulons<br>CollecTRI with the curated ESR1 and AR sets. | `support/TF_regulons.RData`<br>`support/Gonadal_Hormone_Genes.csv` | external<br>all | Shipped in Git<br>Tracked. |
| FCG zonation contrasts and zone markers<br>Zonation in each sex, its interaction with sex, and the marker genes left out. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_differential_results.csv`<br>`data/RNA/zonation/current/Zonation_Genes.csv` | 05<br>all | Shipped in Git<br>Tracked. |
| Ions matched between imaging and sorted fractions<br>The 126 ions of Figures 4G and S15F. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data/FigureS15F_sorted_maldi_ions.csv` | 19<br>all | Shipped in Git<br>Tracked. |
| MALDI-MSI ion statistics<br>The imaging reference for lipid zonation. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt4_ion_statistics.csv` | 24<br>all | Shipped in Git<br>Tracked. |

| Output | Location | Mode |
| --- | --- | --- |
| Summary and per-feature tables | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/cross_cohort_conservation/lipid_summary.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/cross_cohort_conservation/lipid_points.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/cross_cohort_conservation/cohorts.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/cross_cohort_conservation/gene_and_tf_summary.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/cross_cohort_conservation/gene_t.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/cross_cohort_conservation/tf_activity.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/cross_cohort_conservation/enzyme_enrichment.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/cross_cohort_conservation/gene_zonation_summary.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/cross_cohort_conservation/gene_zonation_t.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/cross_cohort_conservation/lipid_zonation_summary.csv` | --output |
**Code checked:** [scripts/reports/cross_cohort_conservation_panels.R](../scripts/reports/cross_cohort_conservation_panels.R), [scripts/core/lipid_crosswalk.R](../scripts/core/lipid_crosswalk.R), [scripts/core/lipid_classes.R](../scripts/core/lipid_classes.R), [scripts/core/cyp2c38_models.R](../scripts/core/cyp2c38_models.R), [scripts/core/cyp2c38_protein_pairing.R](../scripts/core/cyp2c38_protein_pairing.R).


## Workflow 56

**Permutation null for the gene-lipid correlation threshold — Executable; run 30 December 2026. Observed at |r| >= 0.65: 1,176 gene-lipid pairs and 520 of 1,069 lipid species, reproducing the manuscript exactly. 10,000 permutations in 131 s: null mean 227.8 pairs (95% interval 102-511, p = 1.0e-3) and 166.8 lipids (88-278, p < 1e-4); empirical FDR 19.4% on pairs and 32.1% on lipid membership.**

Calibrates the |r| >= 0.65 cut on the Figure 5B-C gene-lipid correlations (reviewer 1, point 3). Workflow 05 chose the threshold by an internal entropy/stability/specificity score; this workflow adds the null, permuting the mouse labels of the lipid matrix within each gonad-by-zone context so that gene-gene and lipid-lipid structure, sample size and marginals are preserved and only the gene-lipid pairing is broken.

**Entry:** `scripts/workflows/56_gene_lipid_threshold_permutation_null.R`

**Manuscript sections** — [Gonadal sex polarizes gene-lipid associations along the portocentral axis](../results/current_panels.md#section-05)

**Supporting role** — Permutation null for the |r| >= 0.65 gene-lipid correlation cut behind Figure 5B and 5C. It calibrates the threshold and draws no panel. See [section 05](../results/current_panels.md#section-05).

**Validation:** Stops unless the 173 sex-polarised genes split 93 TPC, 39 TPP, 17 OPC, 24 OPP, every gene is in the RNA matrix and every context mouse is in the lipid matrix. A Figure 5C membership other than 520 lipids is reported as a warning, never forced.

**Writes / overwrite behavior:** Writes only its two CSVs; --output= redirects them.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Current FCG zonation pseudobulk RNA<br>43 mice x 2 zones; the Workflow 05 input. | `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`<br>`registry:current_fcg_zonation_csv → data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Cleaned FCG liver lipid matrix<br>The 1,069 deduplicated lipid species, read exactly as load_lipidomic_data() reads them for Workflow 05. | `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 49<br>all | Shipped in Git<br>The FCG lipid intensity matrix is a local DKFZ path; the repository's own FCG lipidomics inputs are data/metabolomics/fcg_liver_csb126_merged.csv, _neg.csv and _pos.csv. |
| Workflow 05 sex-polarised zonation genes<br>The 173 genes and the gonad-by-zone context that selected each. | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/sex_specific_zonation_genes_summary.csv` | 05<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Threshold sweep summary and permutation draws | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/gene_lipid_threshold_permutation_null.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/gene_lipid_threshold_permutation_draws.csv` | --output |

**Command examples** (not executed by this documentation audit):

Observed statistics and a 1,000-permutation null (about 15 s).

```sh
Rscript scripts/workflows/56_gene_lipid_threshold_permutation_null.R --permutations=1000
```

The published 10,000-permutation run (about 2 min).

```sh
Rscript scripts/workflows/56_gene_lipid_threshold_permutation_null.R --permutations=10000
```

**Important distinctions:**

- The empirical FDR falls monotonically with the threshold (38.5% at 0.5, 26.3% at 0.6, 19.4% at 0.65, 12.6% at 0.7, 5.1% at 0.8 on pairs), so 0.65 is not the lowest-FDR cut. It balances specificity against coverage: at 0.5 permuted data already recruit 938 of 1,069 lipids against 1,027 observed, whereas at 0.65 the observed 520 is 3.1x the null mean and above all 10,000 permutations (as is the 748 at 0.6, at an FDR of 51.8%), and at 0.8 only 42 species remain.
- The null counts are strongly over-dispersed because lipid-lipid correlation is preserved; the 0.65 pair count's null ranges from 102 to 2,204 across permutations.
- The threshold is not re-optimised within each permutation.

**Code checked:** [scripts/workflows/56_gene_lipid_threshold_permutation_null.R](../scripts/workflows/56_gene_lipid_threshold_permutation_null.R).


## Workflow 57

**Donor-level test of the human-mouse agreement in hepatocyte sex bias — Executable; run 1 January 2027. Donors aged 50 or younger, all 715 relabellings: 59.1% agreement against 35.7-62.3% in relabelled donors (two-sided p = 0.28); pericentral 65.2%, p = 0.15. Not significant at the level of the donor.**

Tests the direction agreement and correlation of Figures S6E, S6F and S6H by permuting the sex labels between whole donors and repeating the complete Workflow 19 fit. Genes are co-regulated, so the gene-level binomial test of Table S14 overstates the evidence.

**Entry:** `scripts/workflows/57_human_donor_permutation.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02) · [Pericentral and periportal hepatocytes carry distinct gonadal sex biases](../results/current_panels.md#section-04)

**Manuscript references** — [Figure S6E](../results/current_panels.md#figs6e), [Figure S6F](../results/current_panels.md#figs6f), [Figure S6G](../results/current_panels.md#figs6g), [Figure S6H](../results/current_panels.md#figs6h), [Table S14](../results/current_panels.md#tables14).

**Validation:** Stops unless the donor groups are 13 (4 male) and 22 (11 male), the observed fit reproduces Table S14, every relabelling was fitted and none failed.

**Writes / overwrite behavior:** Writes only its two CSVs; --output= redirects them.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Human donor-by-zone counts, orthologues and donors<br>The counts, matching and donor ages of Workflow 19 --cohort=human. | `data/external/GSE210077/zone_pseudobulk/counts.csv`<br>`data/external/GSE210077/zone_pseudobulk/profiles.csv`<br>`data/external/GSE210077/human_rahman_orthologs_resolved.csv`<br>`support/human_gse210077_donors.csv` | 00e<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Mouse whole-hepatocyte effects<br>Gonadal and chromosomal t-statistics. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv` | 02<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Mouse zonation effects<br>Overall and zone-specific sex t-statistics. | `results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv` | 05<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Table S14 agreement<br>The observed values that the refit has to reproduce. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS14_concordance_summary.csv` | 19<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Donor permutation summary and draws | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/human_donor_permutation_summary.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/human_donor_permutation_draws.csv` | --output |

**Command examples** (not executed by this documentation audit):

One of twelve parts of the 2,715 refits; run all twelve, for example as an LSF array.

```sh
Rscript scripts/workflows/57_human_donor_permutation.R --part=1/12 --draws=DRAWS --cores=15
```

Checks that the parts are complete and writes the two CSVs.

```sh
Rscript scripts/workflows/57_human_donor_permutation.R --summarise --draws=DRAWS
```

**Important distinctions:**

- The gene-level binomial p values stay in TableS14_concordance_summary.csv as descriptive output. Figures S6F and S6H print the two-sided donor-level p.

**Code checked:** [scripts/workflows/57_human_donor_permutation.R](../scripts/workflows/57_human_donor_permutation.R), [scripts/reports/cohort_panels_human.R](../scripts/reports/cohort_panels_human.R).


## Workflow 58

**Plasma steroid LC-MS/MS workbooks, turned into tracked tables — Executable; run 2 January 2027. 1,525 long rows over 155 animals; 264 GDXHR rows; 40 inventory rows. The 2023-05-21 duplicate pair is identical in 6,881 compared cells. Hydroxyprogesterone is detected in 0 of 155 animals in every workbook.**

The only script that reads a steroid .xlsx. Parses the six EMBL Metabolomics Core workbooks (FCG runs 1 and 2, CF453, CF459, GDXHR/CSB177) into a long per-animal table, a GDXHR table carrying peak areas, internal-standard areas and inferred detection limits, and a workbook inventory recording each analyte's value basis and QC CVs.

**Entry:** `scripts/workflows/58_plasma_steroid_extraction.py`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Manuscript references** — [Figure S21A](../results/current_panels.md#figs21a), [Figure S21B](../results/current_panels.md#figs21b), [Figure S21C](../results/current_panels.md#figs21c).

**Supporting role** — Parses the six plasma steroid LC-MS/MS workbooks into the repository's tracked steroid tables. It draws no panel; it is the raw-data half of the requirement that every analysis in the paper be reproducible from the repository, and everything Workflow 59 reports comes from it. See [section 02](../results/current_panels.md#section-02).

**Validation:** Stops on any unexpected text in a value cell, on a sheet without a Sample header, and if a concentration column ever appears in the uncalibrated GDXHR run. --check rebuilds in memory and exits non-zero if a tracked table would change. tests/test_plasma_steroids.R asserts the counts.

**Writes / overwrite behavior:** Rewrites its three tracked tables in data/metabolomics/plasma_steroids_lcms/ in place; --check writes nothing.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Plasma steroid workbooks<br>The delivered LC-MS/MS workbooks, as received. The GDXHR run carries no external calibration, so its values are area ratios and never concentrations. | `data/metabolomics/plasma_steroids_lcms/raw/20230521_James_Steroids_Plasma_1.xlsx`<br>`data/metabolomics/plasma_steroids_lcms/raw/20230521_James_Steroids_Plasma_1_JC.xlsx`<br>`data/metabolomics/plasma_steroids_lcms/raw/20230525_James_Steroids_Plasma_2_JC.xlsx`<br>`data/metabolomics/plasma_steroids_lcms/raw/20231124_James_Steroids_Plasma_JC.xlsx`<br>`data/metabolomics/plasma_steroids_lcms/raw/20240716_EMBL_James_Steroids_Plasma.xlsx`<br>`data/metabolomics/plasma_steroids_lcms/raw/20250727_EMBL_James_Steroids_Plasma_JPC.xlsx` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| GDXHR roster and recorded pump status<br>Arm, sex and pump status for each CSB177 animal, joined to every GDXHR steroid row. | `data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv` | curated<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| Tracked plasma steroid tables | `data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv`<br>`data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv`<br>`data/metabolomics/plasma_steroids_lcms/plasma_steroid_workbooks.csv` | all |

**Command examples** (not executed by this documentation audit):

Rewrites the three tracked tables and prints the duplicate-pair comparison.

```sh
python3 scripts/workflows/58_plasma_steroid_extraction.py
```

Rebuilds in memory and fails if a tracked table is out of date.

```sh
python3 scripts/workflows/58_plasma_steroid_extraction.py --check
```

**Important distinctions:**

- No workbook reports a numeric limit of detection; only 'n.d. = not detected'. The GDXHR table's limit is the lowest detected peak area of the analyte, an upper bound on the true one.
- CF459 left the paper on 22 December 2026. Its rows are extracted for the record and read by nothing.

**Code checked:** [scripts/workflows/58_plasma_steroid_extraction.py](../scripts/workflows/58_plasma_steroid_extraction.py).


## Workflow 59

**GDXHR plasma steroids: the size of the hormonal perturbation against the size of the hepatic response — Executable; run 2 January 2027. Castration removes 30.1-fold of plasma testosterone (95% CI 8.1-112) and moves hepatocyte expression 0.706 of the sham span (0.587-0.821); ovariectomy removes 1.71-fold of estradiol (0.62-4.72) and moves it 0.093 (-0.006-0.177). At male sensitivity the female arm should have moved 0.111 (-0.103-0.370), so observed minus predicted is -0.018 (-0.296-0.213), p = 0.88. Every pump raised its own hormone and left the other unchanged.**

Asks whether the small female response to gonadectomy reflects a weak liver or a weak perturbation, by measuring the perturbation. Also validates the hormone pumps, which every activational claim in the reviewer responses (points 1.7, 7, 8, 1.5, 1.14) has so far assumed from the surgery design alone.

**Entry:** `scripts/workflows/59_gdxhr_steroid_response.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Manuscript references** — [Figure S21A](../results/current_panels.md#figs21a), [Figure S21B](../results/current_panels.md#figs21b), [Figure S21C](../results/current_panels.md#figs21c).

**Supporting role** — Measures the hormonal perturbation that gonadectomy and each hormone pump actually delivered, and asks whether the small female hepatic response is small given that perturbation. It supports the Results statement that the female gonadectomy effect is weak, the Methods paragraph on the steroid assay and its censoring, and the reviewer responses on activational versus organisational hormone action (points 1.7, 7, 8, 1.5 and 1.14), which until now argued activational from the surgery design without showing that the intended exposure was achieved. Its three panels are Figure S21A to S21C. See [section 02](../results/current_panels.md#section-02).

**Validation:** gs_assert_exclusion() stops unless the pumpless set is exactly csb177_19, _26, _29, _31, _35 and _37 and both rules' arm sizes match gdx_hormone_group_sizes and gdx_vehicle_group_sizes. GS_EXPECTED stops if any cited value moves by more than 2%. tests/test_plasma_steroids.R additionally permutes every hormone value and checks that neither rule's membership moves.

**Writes / overwrite behavior:** Writes only into --output= (a fresh directory, staged and renamed); --panels additionally redraws Figure S21, panels A to C, on the panel shelf.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| GDXHR plasma steroids<br>Area ratios, censoring flags and per-animal detection limits for the 44 CSB177 animals. | `data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv` | 58<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| GDXHR lipid matrix<br>The lipid axis of the response. | `data/metabolomics/gdx_hormone_csb177_merged.csv` | 49<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| GDXHR hepatocyte counts, both alignments<br>The 38-mouse eight-group transport for rule A and the 22-mouse vehicle transport for rule B, as in gdx_vehicle_gene_fit(). | `data/RNA/cell_type_counts/gdx_hormone_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/gdx_hormone_cell_types/profiles.csv`<br>`data/RNA/cell_type_counts/gdx_cell_types/counts.csv`<br>`data/RNA/cell_type_counts/gdx_cell_types/profiles.csv` | 00c<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| FCG sex-bias weights<br>Testes-vs-Ovaries t-statistics, which weight the gene and lipid axes from OUTSIDE the GDXHR cohort so that the scaling test is not circular. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv` | 02<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| GDXHR steroid response tables | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gdxhr_steroid_response/tables/hormone_censored_estimates.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gdxhr_steroid_response/tables/response_vs_perturbation.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gdxhr_steroid_response/tables/per_sex_response_power.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gdxhr_steroid_response/tables/arm_level_hormone_regression.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gdxhr_steroid_response/tables/gdxhr_steroid_statistics.csv` | --output |
| Figure S21, panels A to C | `results/figure_panels/FigureS21/FigureS21A.pdf`<br>`results/figure_panels/FigureS21/FigureS21B.pdf`<br>`results/figure_panels/FigureS21/FigureS21C.pdf` | --panels |

**Command examples** (not executed by this documentation audit):

Recomputes everything and fails if a cited value has moved; writes nothing.

```sh
Rscript scripts/workflows/59_gdxhr_steroid_response.R --validate-only
```

Writes the eleven tables and the three candidate panels.

```sh
Rscript scripts/workflows/59_gdxhr_steroid_response.R --output=FRESH_DIR --panels
```

Sensitivity: ignores the pump exclusion, reproducing the superseded 44-animal numbers.

```sh
Rscript scripts/workflows/59_gdxhr_steroid_response.R --output=FRESH_DIR --all-animals
```

Sensitivity: halves every inferred detection limit.

```sh
Rscript scripts/workflows/59_gdxhr_steroid_response.R --output=FRESH_DIR --half-limit
```

**Important distinctions:**

- Rule A is the 38 pump-retaining mice, for the four replacement contrasts; rule B is all 22 vehicle mice, for sham-versus-gonadectomy and sham male versus sham female. The two are never compared, and every output row carries rule and n_mice.
- The test is one-directional: it shows the female null is CONSISTENT with a weak perturbation and cannot exclude that murine ovarian estradiol contributes little. Intact males and females do not differ measurably in plasma estradiol in this assay (1.20x, 95% CI 0.47-3.07), so the ovariectomy contrast may be bounded by the instrument rather than by biology.
- Gonadectomy at 6 weeks cannot speak to organisational effects laid down earlier. The GDX estradiol dose null must never be written as evidence that estradiol does not matter: its bound admits 50.9% of the ovaries-to-testes span.
- See docs/corrections/2027-01-02_gdxhr_steroids_38_not_44.md: every steroid number previously computed on all 44 animals is superseded.

**Code checked:** [scripts/workflows/59_gdxhr_steroid_response.R](../scripts/workflows/59_gdxhr_steroid_response.R), [scripts/reports/cohort_panels_gdx.R](../scripts/reports/cohort_panels_gdx.R).


## Workflow 60

**Four Core Genotypes plasma steroids: an upper bound on a graded testosterone effect within a gonadal state — Executable; run 2 January 2027 on the 43 Four Core Genotypes animals (10/11/11/11). The raw bound is 2.50% of the ovaries-to-testes span per doubling of plasma testosterone, 16.6% over the 6.66 doublings observed. That bound divides by a span estimated from the same 43 animals that chose the genes, so split-half cross-fitting at equal sample size measures the inflation as 1.22. The number a document quotes is the corrected one: about 3.1% per doubling and about 20% over the observed range, that is about a fifth of the ovaries-to-testes difference.**

Answers the quantitative half of reviewer point 1.7. Workflow 59 removes a hormone and so answers the activational question by direction; it cannot say how much, because its gradient is pump-delivered over 8-10 fold. The Four Core Genotypes cohort administered nothing, so its roughly hundredfold spread of plasma testosterone within a gonadal state is natural variation. The hepatic sex programme does not track it, and the deliverable is the size of the effect that null excludes, not the p value.

**Entry:** `scripts/workflows/60_fcg_steroid_gradient_bound.R`

**Manuscript sections** — [Gonadal hormones shape sex differences in hepatocyte gene expression](../results/current_panels.md#section-02)

**Supporting role** — Bounds the graded, within-gonadal-state half of reviewer point 1.7, which Workflow 59 cannot reach because its hormone gradient is pump-delivered. In the Four Core Genotypes cohort nothing was administered, so plasma testosterone varies naturally about a hundredfold within gonadal males; the hepatocyte sex score does not track it once the gonad term is fitted (slope 0.0061 of the span per doubling, 95% CI -0.0128 to 0.0250, p = 0.52, n = 43). The deliverable is the size of the effect that null excludes. Because the span the bound is divided by is estimated from the same 43 animals whose contrast chose the genes, 200 split-half cross-fits measure that circularity as an inflation of 1.22, and the corrected bound is the one a document quotes: about 3.1% of the ovaries-to-testes span per doubling, about 20% over the 6.66 doublings observed, a fifth of the ovaries-to-testes difference. It draws no panel and has no supplementary table. See [section 02](../results/current_panels.md#section-02).

**Validation:** gb_assert_cohort() stops unless the join is 43 animals in the group sizes XXO 10, XXT 11, XYO 11, XYT 11, which is the repository's 43-mouse rule and drops the six XYM (WT) wild-type males of the steroid workbooks. GB_EXPECTED stops if the mouse count, the conditional slope, either raw bound or the observed log2 range moves by more than 15%. --validate-only recomputes everything and writes nothing.

**Writes / overwrite behavior:** Rewrites results/current/60_fcg_steroid_gradient/ in place; --validate-only writes nothing.

| Required input / role | File or registry key | Producer / mode | Availability and action |
| --- | --- | --- | --- |
| Plasma steroid panel, long form<br>Calibrated testosterone, estradiol and progesterone (ng/mL) for the FCG animals, with the censoring flags; the FCG rows, not the uncalibrated GDXHR ones. | `data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv` | 58<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Four Core Genotypes cohort roster<br>Mouse label to sequencing name, gonadal type and allosome. The join is also the 43-mouse rule: the six XYM (WT) wild-type males of the workbooks have no row here and are dropped. | `data/cohorts/fcg/sci_metadata.csv` | 00<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Four Core Genotypes hepatocyte cell-type counts<br>The hepatocyte pseudobulk the score is built from. | `data/RNA/cell_type_counts/fcg_cell_types` | 00c<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |
| Testes-versus-ovaries hepatocyte contrast, as run<br>The t statistics that weight the score axis. They are computed on these same 43 animals, which is the circularity gb_crossfit() measures and fcg_headline_bound.csv corrects. | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv` | 02<br>all | Shipped in Git<br>Public tracked/nonignored files with the required software environment. |

| Output | Location | Mode |
| --- | --- | --- |
| FCG steroid gradient tables | `results/current/60_fcg_steroid_gradient/fcg_steroid_scores.csv`<br>`results/current/60_fcg_steroid_gradient/fcg_gradient_models.csv`<br>`results/current/60_fcg_steroid_gradient/fcg_gradient_bounds.csv`<br>`results/current/60_fcg_steroid_gradient/fcg_crossfit_bound.csv`<br>`results/current/60_fcg_steroid_gradient/fcg_headline_bound.csv` | default |

**Command examples** (not executed by this documentation audit):

Recomputes the scores, the models and both bounds and fails if a cited value has moved; writes nothing.

```sh
Rscript scripts/workflows/60_fcg_steroid_gradient_bound.R --validate-only
```

Rewrites the five tables in results/current/60_fcg_steroid_gradient/.

```sh
Rscript scripts/workflows/60_fcg_steroid_gradient_bound.R
```

**Important distinctions:**

- QUOTE THE corrected COLUMN of fcg_headline_bound.csv, never raw. The raw bound divides by a span estimated from the same animals whose contrast chose the genes, which inflates the span and so makes the bound look tighter than it is; the correction is the split-half inflation ratio, 1.22.
- The FCG workbooks carry a calculated concentration for testosterone and estradiol, so these values are ng/mL, unlike the uncalibrated GDXHR area ratios of Workflow 59. The two runs must never be compared in absolute terms.
- Testosterone is detected in all 43 animals, so the primary result needs no censored model; the estradiol strata lose two animals to non-detection and every row says so.
- A single terminal bleed is a poor estimate of androgen exposure because testosterone is pulsatile. That weakens the bound in the conservative direction: measurement error in the predictor attenuates the slope, so the true ceiling on a graded effect may be higher than the one reported.

**Code checked:** [scripts/workflows/60_fcg_steroid_gradient_bound.R](../scripts/workflows/60_fcg_steroid_gradient_bound.R).
