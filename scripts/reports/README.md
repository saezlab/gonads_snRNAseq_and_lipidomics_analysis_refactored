# Panel and report tools

Run from the repository root. The numbered entries produce the scientific
results described in [the pipeline](../../PIPELINE.md). The current panel
folder holds the individual artwork for manual figure assembly.

| Group | Tools | Current behavior |
| --- | --- | --- |
| Revised saved-result panels | `render_saved_manuscript_panels.R` | Renders 47 FCG, Xenium, MOFA, validation, zonation and diet panels with one manifest and traced source CSVs |
| Revised Figure 6E and S20C | `cf453_revised_figure6.R` | Renders four panels from saved Workflow 15 and 16 tables with an explicit complete Workflow 16 edge ledger |
| Local assay replay | `cohort_panels_assays.R` and its assay helpers | Workflow 19 `--cohort=assays` renders thirteen panels from original assay files and saves the plotted values, fit tables and panel input map |
| Published plasma lipid comparison | `cohort_panels_plasma.R` | Workflow 19 `--cohort=plasma` matches the published Beyene plasma contrasts to FCG liver lipidomics and renders 1J and S2D from Table S3b |
| Published mouse liver lipid comparison | `cohort_panels_mouse.R`, `digitize_soares_figure5.py` | Workflow 19 `--cohort=mouse` rebuilds Table S3a and S2A from the Soares vector bars, the Surma workbook and the FCG fit |
| Completed manuscript replays | `index_manuscript_replays.py` | Validates and indexes completed panel files and source tables by manuscript section, with workflow links and output hashes |
| Current individual figure panels | `refresh_manuscript_catalog.py` | Promotes verified PDF, SVG and PNG files to `results/figure_panels/` and refreshes the local JSON catalog and gap list |
| Optional figure assembly proofs | `assemble_manuscript_figures.py` | Reads a verified replay index, labels its panels in manuscript order and exports one vector PDF per complete figure with a source and placement manifest |
| Full supplementary figure proofs | `assemble_supplementary_figures.py` | Places the current checksummed panels from `results/figure_panels/` in manuscript order, at 100%, on one lettered page per figure as wide as the main figures' artboard and as tall as the panels need, with grey placeholders for external or pending panels, and writes `results/figure_panels/full_supp_figures/` |
| Full main figures | `assemble_main_figures.py` | Rebuilds Figures 1-6 on the 612 x 792 pt artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai` from the checksummed panels, the connector pages and the artwork's own panel letters, every panel at 100%, using the geometry in `results/figure_panels/main_figure_layout.csv`; writes `results/figure_panels/full_main_figures/` |
| Optional batch and retrospective stages | `stage_zonation_marker_update.R`, `run_zonation_update_fcg.R`, `run_zonation_update_gdx.R` | Workflow 17 stages current inputs and uses the FCG and GDX report drivers for old/new comparisons |
| Standalone Figure S20C layout alternatives | `cf453_figure6a_layouts.R` | Reads a saved Workflow 16 result and writes the heatmap and paired-dot layouts under their original Figure 6A names |
| Zonation assignment comparison | `zonation_assignment_contrasts.R` | Gene-level contrasts under the two-marker and score-based assignments in FCG, GDX and CF453, from the committed pseudobulk counts; writes the `B1` tables behind S14B and Table S23 |
| Sorted hepatocytes: equal separation of the sexes | `sorted_hepatocyte_sex_checks.R` | E-cadherin by sex in each fraction, the zonal position of the fractions in males and females, and the lipid sex differences of 4J and S15E adjusted for the zonal separation of each mouse |
| Current tables | `prepare_zonation_update_report_sources.py --tables-only` | Public source-table copies; no manuscript required |
| Current Figure6 delivery / visual review | `package_cf453_diet_rewiring.py`, `render_cf453_diet_rewiring.py`, `review_cf453_figure6a_layouts.py` | Defaults follow current release components; recorded manifest paths are resolved externally |
| Optional November manuscript audit | `zonation_update_manuscript_audit.py`, `build_zonation_update_report.py`, `package_zonation_marker_update.py`, `compare_cf453_zonation_update.R` | Explicit Workflow 17 audit mode, using the November draft and historical comparison inputs |
| November A4 diet layouts | `cf453_manuscript_panels.R` | Within-sex t-statistic scatter and correlation trajectories from the saved Workflow 15 and 16 tables |
| Figures S20B, S20D to S20G, S19D and S19E | `cf453_sex_bias_by_diet.R` | Sex differences in genes, lipids and lipid classes on each diet, and the interaction with body weight in the model |
| Figure 6 robustness: a second background | `b6_vs_f1_standard_diet_sex_bias.R` | Whether the CF453 standard-diet lipid sex differences hold in an independent 38-week pure C57BL/6J cohort, by exact permutation of the twelve B6 sex labels; writes `results/current/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/` |
| Figures old 6L, old 6M, S19F and S19G | `cf453_gene_lipid_stability.R` | Which sex- and zone-resolved gene-lipid associations are the same on both diets, which differ, and how they compare with the FCG cohort |
| Figures 6F to 6I | `cf453_gene_lipid_by_diet.R`, then `cf453_gene_lipid_by_diet_panels.R` | Genes zonated in one sex on both diets together, the lipid classes associated with them on each diet, and one gene-lipid network per diet; the first writes the tables (cluster), the second draws them |
| Figures S19H to S19P | `cf453_fcg_networks.R`, then `cf453_fcg_networks_panels.R` | Zonation of the Figure 6F genes on each diet, and the FCG networks of Figures 3C and 5D in the diet cohort; the first writes the tables, the second draws them for the scale of the page |
| Figure 6A study design | `cf453_study_design_panel.R` | Livers drawn to mean weight and steatosis score, with the two assays |
| Earlier Figure6 presentations | `package_cf453_figure6.py`, `package_cf453_diet_impact.py` | Require an explicit full Workflow14/15 output directory; these are not the current main Figure6 |
| Optional historical comparison PDFs | `build_wdsd_wp2_pdf.py`, `build_wp2_report_pdf.py`, `build_wdsd_pooled_followup_pdf.py` | Resolve saved WF12 inputs through historical release keys |
| Other optional reports | `build_cyp2c38_ulm_pdf.py`, `render_cosmos_ko_validation_pdf.py` | Separate in-vivo validation and causal follow-up reports |

Find the December panel sources and their replay commands in the
[manuscript index](../../results/current_panels.md) and
[saved-panel workflow plan](../../docs/workflow_plans/saved_manuscript_panels.md).
The [consolidation command](../../PIPELINE.md#consolidated-manuscript-replay-index)
indexes the revised Figure 6 panels, saved panels, factorial fits, MOON and
cohort panels together. All five panel entries use the shared graphics devices
in `manuscript_panel_io.R`. Saved-result readers stay in `saved_panels_common.R`.

Review CLI help before regeneration. Some older PDF builders require an explicit `--font-dir` on a different host; default scientific R execution does not use those tools. Python report rendering requires its documented libraries, whereas repository maintenance uses the standard library.

Do not run a packaging/report command on an immutable release just to validate paths: it may replace a derived ZIP/report. Use a fresh output copy or the read-only organization/path checks. Original embedded paths/hashes are retained as provenance; the registry resolver finds moved files without rewriting those records.
