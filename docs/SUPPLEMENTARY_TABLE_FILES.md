# Supplementary table files

Which tracked files hold each supplementary table of the December 2026 manuscript.
Built from the `assets` of `docs/manuscript_index.json` on 12 December 2026; that index
stays the source of truth, and [results/current_panels.md](../results/current_panels.md) is generated from it.

Several files are still named after the **earlier table numbering** (for example
`TableS4_GDX_sciRNAseq.csv` holds the current **Table S11**). They are not renamed because
other files record their paths and hashes. When a filename number and this list disagree,
this list is right. A dash in the last column means no copy is tracked: the
producing workflow writes the table when run (see its plan).

| Table | Content | State | Producer | Tracked files |
| --- | --- | --- | --- | --- |
| S1 | FCG lipidomics by gonadal sex | output | Workflow 03 | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS1_FCG_lipids_as_run.csv` |
| S2 | Gonadectomy lipidomics | output | Workflow 03 | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS2_GDX_lipids.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gdxhr_t_table.csv` |
| S3 | FCG lipid effects compared with mouse, human and sorted-cell lipidomes | output | Workflow 19 | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3a_published_lipidome_comparison.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3b_human_plasma_lipidome_comparison.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS3c_sorted_hepatocyte_lipid_sex_bias.csv` ⚠ S3c is written by `scripts/figures/figure_s3.R`, not by Workflow 19, and the tracked copy predates the lipid deduplication |
| S4 | Factorial gonad × chromosome results for lipids and genes | output | Workflow 18 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/supplementary_tables/TableS4.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/supplementary_tables/TableS4_summary.csv` |
| S5 | XO versus XX female liver lipidomics | output | Workflow 19 | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS5.csv` |
| S6 | FCG sci-RNA-seq | output | Workflow 02 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv` ⚠ old number |
| S7 | AR and ERα binding-site overlap | output | Workflow 19 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS7_AR_ERa_binding_overlap.csv` |
| S8 | Hormone receptor expression by sex and cell type | output | Workflow 19 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS8_hormone_receptor_expression_by_celltype.csv` |
| S9 | P14 hepatocyte sex bias for adult gonad-dependent genes | output | Workflow 19 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS9_p14_gonad_dependent_sex_bias.csv` |
| S10 | Hormone replacement effects on liver RNA, lipids and zonation | output | Workflows 19 (a, b) and 33 (c) | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS10a_hormone_replacement_hepatocyte_genes.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS10b_hormone_replacement_lipids.csv`<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/hormone_zonation/tables/TableS10c_hormone_replacement_zonation.csv` |
| S11 | Gonadectomy sci-RNA-seq | output | Workflow 02 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS4_GDX_sciRNAseq.csv` ⚠ old number |
| S12 | Independent liver proteomics | output | Workflow 02 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_differential_results.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/proteomics_rna_concordance.csv` |
| S13 | Xenium cell-type differential expression | output | Workflow 10 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/TableS13_xenium_sex_by_cell_type.xlsx`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/xenium_manuscript_statistics.csv` |
| S14 | Human snRNA-seq cross-species comparison | output | Workflow 19 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS14_concordance_summary.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS14_matched_gene_statistics.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/human_rahman_limma_all_contrasts_age_le50_min20.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/human_rahman_limma_all_contrasts_age_gt50_min20.csv`<br>`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/human_rahman_mouse_human_sexbias_age_le50_min20.csv` |
| S15 | Lipid-structure enzyme panel and perturbation effects | output | Workflow 26 | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/tables/TableS15_enzyme_panel.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv` |
| S16 | Hepatocyte gene–lipid–TF network | output | Workflow 04 | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv` ⚠ old number<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv` |
| S17 | COSMOS+ threshold and depth stability | output | Workflow MOON_MANUSCRIPT | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS17.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS17_node_membership.csv` |
| S18 | Global hepatocyte network validation scores | output | Workflow 07 | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv` ⚠ old number<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv` |
| S19 | Knockdown efficiency and lipid outcomes across siRNA rounds | output | Workflow 19 | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv` ⚠ old number |
| S20 | Shared and specific siRNA transcriptional responses | output | Workflow 19 | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20a_csb334_Cers6_Elovl3_Elovl6_Scd1_Sgms1_knockdowns_limma_vs_Neg2.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20b_csb336_Pld_Rxra_Cebpb_Pla2g4a_knockdowns_limma_vs_Neg2.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20c_april_round_knockdowns_limma_vs_Neg2.csv` |
| S21 | Transcriptional response to treatment with lipids | output | Workflow 19 | `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS21_csb335_ceramide_SM_LPS_treatments_limma_vs_VO.csv` |
| S22 | Robustness of nucleus zonation assignments | output | Workflow 19 | `results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS22_zonation_assignment_robustness_per_mouse.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS22_zonation_assignment_robustness_summary.csv` |
| S23 | Score-based versus two-marker zonal results by gene | output | Workflow 19 | `results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS23_per_gene_t.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS23_summary.csv` |
| S24 | FCG sci-RNA-seq zonation differential results | output | Workflow 05 | `results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_differential_results.csv` ⚠ old number<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv` ⚠ old number |
| S25 | Zonation measured by Xenium | saved | — | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_hepatocytes_results.xlsx` |
| S26 | Zonation measured by MALDI-MSI, with the on-tissue MS/MS identifications | output | Workflow 24 | `results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt2_ion_statistics.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt4_ion_statistics.csv`<br>`results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/msms_identifications_linked.csv`<br>`data/maldi_msi/README.md` |
| S27 | FCG sci-RNA-seq sex-polarised zonation genes | output | Workflow 05 | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv` ⚠ old number<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_all_gene_t_statistics.csv` ⚠ old number |
| S28 | Zonal gene–lipid–TF network | output | Workflow 05 | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS14_current_thresholded_zonal_network.csv` ⚠ old number<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/networks` |
| S29 | Zonal network validation scores | output | Workflow 07 | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS15_zonation_network_validation_scores.csv` ⚠ old number<br>`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS15_Mtmr11_male_PP_matched_lipid_source.csv` ⚠ old number |
| S30 | Panel source datasets, strains, assay platforms and sample counts | output | Workflow 30 | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_cohorts.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_discrepancies.csv`<br>`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30_inputs.csv` |
| S31 | Lipidomic response of primary hepatocytes to lipid treatment | output | Workflow 07 | `data/metabolomics/lipid_treatment/README.md`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables/TableS31_lipid_treatment_lipid_effects.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables/applied_species_uptake.csv`<br>`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables/lipids_changed_per_treatment.csv` |
| S32 | Growth hormone and STAT5 reanalysis of published liver datasets | output | Workflow 25 | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/TableS32_gh_stat5_public_reanalysis.csv` |

Tables S3, S8–S10 and S20–S22 were added on 12 December 2026 from the local
`figure_source_data/` folder, which the figure scripts (`scripts/figures/`) read from and
write to; the producing or reading script of each file, its origin path
and SHA-256 are in [offrepo_data_import_20261212.csv](provenance/offrepo_data_import_20261212.csv).
They are not Workflow 19 run-folder outputs. Workflow 19 reruns no longer depend on the
installed limma version: since `adaptive.span = FALSE` was pinned at every `voom()` call
(23 December 2026, d5b2dae9) limma 3.62.2 and 3.68.5 give the same fits (see
[the Workflow 19 plan](workflow_plans/19_manuscript_cohort_panels.md#tracked-supplementary-tables-and-limma-versions-12-december-2026)
and [`envs/R_limma_edger.txt`](../envs/R_limma_edger.txt)).

Table S14 is tracked as `02_…/supplementary_tables/TableS14_*.csv` from a Workflow 19
`--cohort=human` run with limma 3.68.5, re-exported on 24 December 2026 so that the table
agrees with the panels: 505/855 = 59.1% (p = 1.3 × 10⁻⁷, ≤50 y) and 485/845 (>50 y), plus
`TableS14_age_comparison.csv`, the exact McNemar test between the age groups drawn in
Fig. 2I (p = 0.39 over 845 shared genes). The 12 December export of the same table read
508/855 (p = 4.1 × 10⁻⁸) and 484/845; it was made with the same package set
(`TableS14_session_info.txt`) but before the `voom()` pin, so it is the code and not the
limma version that moved. Panels 2I, 2J, 2K and S9A–D are pixel-identical to the canonical
ones under either version. The other S14-row files
are the per-gene human limma and mouse–human tables that the figure scripts read (derived
from public GEO GSE210077); they are not that export and give 465/806 (≤50 y) with the
Figure 2I rule; see
[their README](../results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human_gse210077/README.md).
