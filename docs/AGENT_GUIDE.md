# Result lookup guide

Use [the release registry](../scripts/config/analysis_release.json) as the source of current defaults. This guide replaces the previous static map, preserved under `miscellaneous/documentation/pre_cleanup_20261116/docs/AGENT_GUIDE.md`.

Start with the [manuscript index](../results/current_panels.md) for any section, figure panel or table. For input dependencies, producers, execution modes and fresh-checkout requirements, use the [complete workflow reference](WORKFLOW_REFERENCE.md). Its [CSV dependency inventory](workflow_dependencies.csv) can be filtered by consumer or producer, and its editable source is the [JSON contract](workflow_dependencies.json).

## Current main result map

| Question | File or folder | Producer / interpretation |
| --- | --- | --- |
| Which release is current? | `scripts/config/analysis_release.json` | `current_root`; distinct historical keys |
| Which updated inputs were used? | `docs/provenance/current_input_manifest.csv` | Public CSV/JSON payload hashes; original source-object hashes remain in export manifests |
| Which workflow and files support a manuscript panel? | [Section and panel navigation](../results/current_panels.md) | Revised main figures, supplementary figures and tables with workflow and artifact links |
| Which manuscript numbers need changing? | `results/manuscript/manuscript_updates.md` | Local revision audit, excluded from Git |
| Main cell-type RNA DE | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_list.RData` | Workflow02; separate from zonation-model sex effects |
| Main lipid DE | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` ("Testes vs Ovaries": 648 lipids at FDR < 0.05, 407 male / 241 female) | Workflow03; use actual tables rather than old prose counts. `gonade_type_ttop.csv` in the same folder is an older fit (773 significant) that no workflow now writes; it stays only because the frozen COSMOS PKN build hashed it as its lipid universe. Do not quote counts from it |
| Gonad × chromosome tests and Table S4 | [Workflow 18](workflow_plans/18_fcg_gonad_chromosome.md) · [S1G](../results/current_panels.md#figs1g) · [S4A](../results/current_panels.md#figs4a) | Sum-coded limma on the 43 shared FCG mice. The plan records the hepatocyte feature-universe discrepancy with the draft. |
| MOFA weights / global networks | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/main_model_RNA_lipid_weight.RData`, `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/networks/` | Workflow04, selected trained model set |
| Factor 1 MOON routes and cutoff sensitivity | [Replay](workflow_plans/moon_factor1_manuscript_panels.md) · [S12A](../results/current_panels.md#figs12a) · [S12C](../results/current_panels.md#figs12c) · [S17 table](../results/current_panels.md#tables17) | Expanded four- and six-layer TF-to-lipid fits with a signed-path audit and node Jaccard. |
| Current FCG zonation DE | `analysis_current()` · `fcg05/ttop_full_long.csv`, `t_table_zonation.csv` | Workflow 05, FCG mode; all seven contrasts |
| FCG nucleus assignment and composition | [Workflow 19](workflow_plans/19_manuscript_cohort_panels.md#fcg-nuclei-and-executed-marker-sets) | S14G, S13B, S13A, S14A and Table S22 start from the scored nuclei and executed marker ledger. |
| Hormone replacement, P14, human and CF453 QC | [Cohort handoffs](workflow_plans/19_manuscript_cohort_panels.md) | Workflow 19 links the five verified local inputs, reference checks and revised panels. |
| Local assay and count-based panels | [Workflow 19 assay replay](workflow_plans/19_manuscript_cohort_panels.md#local-assay-replay) | 3E, 3I, 5E, S1H, S4C, S4D, S9B, S9D, S11B, S10A, S10C and S17D, with Tables S8, S20 and S21 |
| Mouse liver and human plasma lipid comparison | [Workflow 19 plasma replay](workflow_plans/19_manuscript_cohort_panels.md#published-human-plasma-lipid-comparison) | Figure 1J, S2D and Table S3b from the published Beyene workbooks and the Workflow 03 mouse roster |
| Published mouse liver lipid comparison | [Workflow 19 mouse replay](workflow_plans/19_manuscript_cohort_panels.md#published-mouse-liver-lipid-comparison) | S2A and Table S3a from Soares Figure 5, Surma Supplementary Data 1 and the Workflow 03 mouse roster |
| Consolidated December replay files | [Replay index](../PIPELINE.md#consolidated-manuscript-replay-index) | Lists panel files and plotted data by section and traces each run back to its workflows and input ledger. |
| Selected spatial programmes | `analysis_current()` · `fcg05/sex_specific_zonation_genes_summary.csv` | Reoptimized cutoff4.4; fixed5.4 sensitivity is separately audited |
| Gene–lipid networks | `analysis_current()` · `fcg05/networks/` | Four gonad × zone contexts; SIF/ATT sources |
| Lipid-class associations | `analysis_current()` · `fcg05/panel_source_data/` | Faithful historical butterfly and explicit gene-context view have different sex encodings |
| Mtmr11 zonal validation | `analysis_current()` · `fcg07/Fig5F_Mtmr11_male_PP_prespecified.pdf`, `Mtmr11_male_PP_prespecified_source.csv` | MalePP,22reference animals; native ULM, 554 KD targets;345matched scatter points |
| Updated zonation source tables | [Section 04](../results/current_panels.md#section-04) and [section 05](../results/current_panels.md#section-05) | Revised Tables S24 and S27–S29 use files exported under the November labels S10 and S13–S15 |
| Standalone diet models | `analysis_current()` · `cf453_models/`, `cf453_direct_diet/` | Workflow14/15 model caches; seven mice per sex/diet |
| Figures 6D to 6I, S19H to S19P and S20C | [Manuscript index](../results/current_panels.md#section-06), [6D, 6E and S20C](../scripts/reports/cf453_revised_figure6.R), [6F to 6I](../scripts/reports/cf453_gene_lipid_by_diet_panels.R) from [their tables](../scripts/reports/cf453_gene_lipid_by_diet.R), [S19H to S19P](../scripts/reports/cf453_fcg_networks_panels.R) from [their tables](../scripts/reports/cf453_fcg_networks.R), and [old 6L, old 6M, S19F and S19G](../scripts/reports/cf453_gene_lipid_stability.R) | Workflow 15 supplies the gene and lipid interactions. Workflow 16 supplies anchor, class and selected pair estimates, plus the complete ledger required through `--full-edges`. Workflow 03 supplies the old 6L class order. |
| Whole-section RNA FISH zonation (Figure S13H) | `results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/tables/segment_per_slide.csv`, `segment_tests.csv` | [Workflow 23](workflow_plans/23_gdx_rna_fish_zonation.md); 17 csb177 sections, gain- and offset-invariant PC/PP segmentation |
| MALDI-MSI lipid zonation (Figures 4F and 4H–I, S15B–D, S16, Table S26) | `results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/tables/TableS26_expt4_ion_statistics.csv`, `category_counts.csv`, `S16D_interaction_statistics.csv` | [Workflow 24](workflow_plans/24_maldi_msi.md); Experiment 4 = 3 mice per sex (primary), Experiment 2 = one section per sex |
| Enzyme-knockdown lipidomics, CSB334 (Figures 2G, 2H, S8C and S8D, Table S15 knockdown component) | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv`, `prespecified_chain_tests.csv`, `fcg_gonadal_effect_spearman.csv` | [Workflow 07](workflow_plans/07_validation_experiments.md#enzyme-knockdown-lipidomics-figure-s8c) `--enzyme-kd-only`; 24 wells from one pooled female preparation, replicates are wells |
| Lipid-treatment lipidomics, CSB335 (Table S31) | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/lipid_treatment/tables/TableS31_lipid_treatment_lipid_effects.csv`, `applied_species_uptake.csv`, `lipids_changed_per_treatment.csv` | [Workflow 07](workflow_plans/07_validation_experiments.md#lipid-treatment-lipidomics-table-s31) `--lipid-treatment-only`; paired RNA is Table S21 (Workflow 19) |
| GH/STAT5 relay, public reanalysis (reviewer letter R1.12, R2.2, R2.6) | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables/gh_stat5_statistics.csv`, `gh_stat5_cited_values.csv`, `gonadal_vs_chromosomal_attenuation.csv` | [Workflow 25](workflow_plans/25_gh_stat5_public_reanalysis.md); GEO workbooks via `--fetch`, checked against `docs/provenance/gh_stat5_public_tables.csv` |
| Chain-length enzyme panel (Figures old 2E and S7A, Table S15 panel part) | `results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/tables/TableS15_enzyme_panel.csv`, `enzyme_panel_statistics.csv` | [Workflow 26](workflow_plans/26_enzyme_panel.md); voom on `data/RNA/cell_type_counts/` |
| Gonadectomy reversal: 85.0% of sex-biased genes, GO modules, TF activity | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/tables/gonadectomy_reversal_statistics.csv` | [Workflow 27](workflow_plans/27_gonadectomy_reversal.md) |
| Sex-polarised zonation permutation FDR (173 genes, Figure S17B) | `results/current/05_sex_polarised_zonation_gene_lipid_interactions/zonation_sex_permutation/tables/permutation_summary.csv` | [Workflow 28](workflow_plans/28_zonation_sex_permutation.md); 200 permutations |
| Figure S14G rescored without sex-biased zonation markers (reviewer response; p = 0.32 / 0.91) | `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/tables/rescore_summary.csv` | [Workflow 29](workflow_plans/29_zonation_sex_neutral_markers.md); needs the local scored object |
| Supplementary table → tracked file | [SUPPLEMENTARY_TABLE_FILES.md](SUPPLEMENTARY_TABLE_FILES.md) | Generated from `manuscript_index.json` assets |
| GDX supporting result | `analysis_current()` · `gdx_zonation/` | Workflow 05 `--cohort=gdx`; paired sham/GDX model |
| KD experimental measurements | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv`, `knockdown_ttop_list.RData` | Preserved experimental data |
| In-vivo Cyp2c38 validation | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/` | Workflow11; independent whole-hepatocyte reference |
| Lipid-only structural / variance models | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/`, `variance_analysis/` | Workflows06/08 |
| Independent spatial and historical human results | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/`, `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/human/` | Retained Xenium assay results and the earlier human bulk liver comparison. Workflow 19 produces the revised human snRNA-seq analysis. |
| Active causal results | [Causal analysis map](CAUSAL_ANALYSIS_MAP.md) | Selected MOON models, optional sensitivities and frozen priors |

Here **current root** is `results/current/`. Use `analysis_current()` with a component string to resolve its section path. Large fitted caches and raw archival payloads may be local-only; see [the commit guide](GITHUB_COMMIT_GUIDE.md).

## Historical lookup

Do not search the generic old `results/zonation` path for current findings. Original two-marker FCG networks now live at `miscellaneous/older_results/zonation_two_marker/`. Earlier CF453 Figure6 analyses are sibling archived folders. WF12/13 comparison outputs are under `miscellaneous/comparisons/`, retaining their original input definition.

[Organization/provenance](REPOSITORY_ORGANIZATION.md) maps every move. Use the release resolver when reading frozen absolute or old relative paths; do not replace their scientific meaning with the current release.

## Minimal current lookup

```r
source("scripts/config/analysis_release.R")
zone <- read.csv(analysis_current("fcg05/ttop_full_long.csv"))
subset(zone, gene == "Cyp2e1")

selected <- read.csv(analysis_current("fcg05/sex_specific_zonation_genes_summary.csv"))
head(selected)
```

Commands, prerequisites and fit definitions are in [PIPELINE.md](../PIPELINE.md) and the corresponding [workflow plans](workflow_plans/). A saved-result lookup does not require model refitting.

The revised manuscript renderer writes plots, source CSVs and a panel-specific
input ledger by Results section. See the [saved-panel replay](../PIPELINE.md#revised-manuscript-panel-replay).

## Validation and provenance scope

A saved table or PDF can be inspected without its ignored model cache. Re-rendering or chaining analyses can require that cache and its adjacent provenance files; the complete workflow reference identifies these dependencies. A shipped upstream result can be consumed without rerunning its producer.

Validation flags differ by workflow:17 checks transport/engine/KD prerequisites without fitting, while11’s `--validate-only` fits the observed weighted model in memory. Several older entries have no validation CLI and run on source. Consult the documented mode before executing any entry.

Some historical export QA checks compare every recorded code/plan hash with the current working tree. After a documented source or plan edit, that strict source-snapshot comparison can fail even while the frozen numerical results and ordinary cache-parent checks remain valid. Preserve the original manifests and inspect the stated mismatch; do not rewrite their hashes to conceal it. The repository organization check separately verifies preserved approved results and inputs.
