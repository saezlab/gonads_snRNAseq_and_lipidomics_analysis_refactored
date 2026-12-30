# Candidate panels

Panels that no manuscript figure carries, some offered for one and some kept as evidence behind
a table or a sentence. They have no manuscript
reference, so `docs/manuscript_index.json` does not index them and
`panel_manifest.csv` does not record them; `check_canonical_panels` skips this folder for
exactly that reason.

A candidate is either taken up — given a reference in the index, moved into `FigureN/` and
recorded in the manifest — or dropped, with the reason written up under
`fcgl_paper/misc/records/`. The panels under [Kept outside the figures](#kept-outside-the-figures)
are current: their producers still draw them, from the same data as the figures.

| File | Offered for | Produced by |
|---|---|---|
| `ncb_young_multiome_validation.pdf` | A supplementary panel showing that sex-biased zonation reproduces in the Sarker 2026 young multiome cohort (task 2026-12-21 #19, commit `dd9ec56`). Undecided. | `scripts/reports/ncb_young_multiome_panel.R` |
| `ncb_tf_activity_validation.pdf` | A supplementary panel for the inferred transcription-factor layers: the same inference run on the Sarker 2026 cohort's own sex contrast agrees with ours in hepatocytes and in each zone (A-C), and their untouched ATAC half reproduces the published sex-specific liver DHS (D). Offered for the supplement, after the network panels. Undecided. | `scripts/reports/ncb_tf_activity_validation_panel.R` |
| `fig3dg_sets.pdf` | One of four alternative arrangements offered for Figure 3's knockdown block, panels D to G, on 27 December 2026; the `armrows` arrangement was taken up and is now Figure 3E. Each arm against each stated lipid set and a pooled column of everything else: five rows by five columns of species, with the set's median solid and the reference median its rank-sum test used dashed. 576 x 206 pt. Not taken up. | `scripts/reports/figure3_knockdown_block_sets.R` |
| `fig3dg_matrix.pdf` | The same five arms as one table: markers over the eighteen lipid classes and the four sets, area the size of the median knockdown t, filled where it fell. 576 x 196 pt. Not taken up. | `scripts/reports/figure3_knockdown_block_matrix.R` |
| `fig3dg_forest.pdf` | The location shift of each set against its own reference with a 95% interval, five arms per set. 236 x 212 pt, the smallest of the four. Not taken up. | `scripts/reports/figure3_knockdown_block_forest.R` |
| `fig3dg_*_block.pdf` | For each of the three candidates not taken up, the whole D-to-G block drawn at 576 pt wide with its panel letters, so that the arrangement can be judged against the 576 x 381 pt the block occupied before 27 December 2026. Previews, not panels: the schematic is Figure 3D's own producer and the efficiency and chain-length panels are rebuilt from the same tables Figure 3E now reads. | `fkb_block()` of `scripts/reports/figure3_knockdown_block_common.R`, called by each candidate script |
| `cross_cohort_lipids.pdf`, `cross_cohort_genes.pdf`, `cross_cohort_enzymes.pdf`, `cross_cohort_zonation.pdf` | The four conservation panels the Results cite as Figure S20A to S20D, waiting to be placed in the supplementary figure of each section. Lipids and enzymes are 280 x 190 pt, genes 280 x 170, zonation 270 x 170. The values are in the `cross_cohort_conservation/` folder of each section. | `scripts/reports/cross_cohort_conservation_panels.R`, from Workflow 55 |

## Kept outside the figures

| File | What it shows | Produced by |
|---|---|---|
| `lipid_classes_below_enrichment_threshold.pdf` | Gonadal sex effect of each lipid in the classes too small for Figure 1D. The *t* values are in Table S1. | `scripts/reports/render_saved_manuscript_panels.R` |
| `cell_type_pseudobulk_pca.pdf` | PCA of the pseudobulks of the five liver cell types. Cell identity is shown in Figure S3F and S3G. | `scripts/reports/render_saved_manuscript_panels.R` |
| `xx_testes_vs_ovaries_hepatocyte_genes.pdf` | Hepatocyte genes in XX mice with testes against XX mice with ovaries. The values are in Table S6. | `scripts/reports/render_saved_manuscript_panels.R` |
| `xenium_panel_gene_selection.pdf` | The genes of the Xenium panel among the hepatocyte sex effects. The values are in Table S6. | `scripts/reports/render_saved_manuscript_panels.R` |
| `human_direction_agreement.pdf` | Share of mouse sex-biased genes with the same direction in human hepatocytes. Figure 2I gives the same shares and p value. | Workflow 19, `--cohort=human` |
| `pnpla3_hetko_design.pdf` | Design of the *Pnpla3* hetKO lipidomics shown in Figure S5G. | `scripts/reports/pnpla3_and_lipid_treatment_design_schematics.R` |
| `hepatocyte_perturbation_design.pdf` | Design of the siRNA transfection and the lipid treatment of primary hepatocytes. Figure 3D shows the first and Figure 4H the second. | `scripts/reports/hepatocyte_perturbation_design_schematic.R` |
| `cyp2c38_hetko_design.pdf` | Design of the *Cyp2c38* hetKO cohort shown in Figures 4E and 4G. | `scripts/reports/cyp2c38_hetko_design_schematic.R` |
| `lipid_treatment_design.pdf` | Design of the lipid treatment of primary hepatocytes shown in Figures 4I to 4K and S11A, S11B and S11D. | `scripts/reports/pnpla3_and_lipid_treatment_design_schematics.R` |
| `cers6_elovl1_sex_bias.pdf` | Sex bias of *Cers6* and *Elovl1* in hepatocytes. Both genes are named in Figure S7A. | `scripts/reports/pnpla3_candidate_panels.R` |
| `c22_lipidome_response_by_class.pdf` | Response of each lipid class to C22:0 ceramide. The values per lipid are in Table S31. | `scripts/reports/c22_ceramide_chain_specificity.R` |
| `enzyme_knockdown_class_survey.pdf` | Response of eighteen lipid classes to each enzyme knockdown. The values are in Table S15. | `scripts/reports/enzyme_knockdown_class_survey.R` |
| `cyp2d9_knockdown_efficiency.pdf` | *Cyp2d9* transcript after its knockdown. The values are in Figure S10B and Table S19. | Workflow 19, `--cohort=assays` |
| `prespecified_knockdown_efficiency.pdf` | Target transcripts of the April 2025 and CSB336 knockdowns. The values are in Figure S10B and Table S19. | Workflow 19, `--cohort=assays` |
| `chromosomal_sex_zone_share.pdf` | Zonal shares of hepatocyte nuclei by chromosomal sex under each assignment rule. The effect sizes are in Table S22. | Workflow 29, `--chromosomal-sex` |
| `maldi_zoning_agreement.pdf` | Agreement of the RNA FISH and lipid-only zones of each core. The values are in `maldi_msi/tables/maldi_zoning_agreement_by_zone.csv`. | Workflow 24 |
| `maldi_whole_section_zones.pdf` | Zones of the two whole sections. The rule is in the Methods and the images are Figure S16A–B. | Workflow 24 |
| `maldi_whole_section_ions.pdf` | Sex difference against zonation of every ion in the two whole sections. The values are in Table S26. | Workflow 24 |
| `western_diet_cell_composition.pdf` | Cell-type composition of each mouse of the Western diet cohort, by sex and diet. | `scripts/figures/figure_s26.R` (its S26C) |
| `western_diet_cluster_filter.pdf` | The clusters removed from the Western diet cohort and the rule that removed each. The values are in `data/cohorts/cf453/reprocessed/cluster_filter.csv`. | `scripts/figures/figure_s26.R` (its S26D) |
