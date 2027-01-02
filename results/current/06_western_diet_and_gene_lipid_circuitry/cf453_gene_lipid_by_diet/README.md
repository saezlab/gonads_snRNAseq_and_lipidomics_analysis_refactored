# Gene-lipid associations on each diet, from genes selected in the diet cohort (Figures 6F to 6I)

Written by `scripts/reports/cf453_gene_lipid_by_diet.R` (cluster, 32 cores) and drawn by
`scripts/reports/cf453_gene_lipid_by_diet_panels.R`. Method and limits:
[workflow 16 plan](../../../../docs/workflow_plans/16_cf453_diet_rewiring_figure6.md#figures-6f-to-6i-1-january-2027).
CF453 cohort, seven mice per sex and diet.

| File | Content |
| --- | --- |
| `tables/zonation_t_all_genes.csv` | Figure 6F: zonation t in each sex and t of the interaction for 20,123 genes; `context` names the selected ones |
| `tables/selected_genes.csv` | The 111 selected genes |
| `tables/selection_with_shuffled_sexes.csv` | Number of genes selected in 200 data sets with the sexes shuffled within each diet |
| `tables/lipid_associations.csv` | The call of each of 948 lipids on each diet |
| `tables/lipid_class_associations.csv` | Figure 6G: associated lipids per class, sex half and diet, the shuffled level, and the test between diets |
| `tables/lipid_class_order.csv` | Order of the classes and which are shown |
| `tables/association_sorted_by_other_diet.csv` | The overall shares when the lipids are divided into halves by the mice of the other diet |
| `tables/network_links.csv` | Figures 6H and 6I: the 24 links drawn on each diet |
| `tables/network_summary.csv` | Stable links per sex and zone, the number expected by chance, and the gene drawn |
| `tables/network_link_change_between_diets.csv` | Fisher's z test of r on SD against r on WD for the links drawn on both diets |
| `input_sha256.csv` | Inputs of the run |
