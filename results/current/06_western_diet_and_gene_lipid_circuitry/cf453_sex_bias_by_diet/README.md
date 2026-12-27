# Sex differences on each diet (Figures 7G, S25C, S25D, S25F and S25G)

Written by `scripts/reports/cf453_sex_bias_by_diet.R`. Method, results and limits:
[workflow 15 plan](../../../../docs/workflow_plans/15_cf453_diet_impact_figure6.md#figures-6g-s25c-and-s25d-16-december-2026) and, for S25F and S25G,
[the section after it](../../../../docs/workflow_plans/15_cf453_diet_impact_figure6.md#figures-s25f-and-s25g).

| File | Content |
| --- | --- |
| `tables/main.csv` | The p values of Figure 7G: sex difference of the male-biased and female-biased features on each diet, and half the gap between them, with intervals and diet x sex p values. The genes are measured in the pericentral and in the periportal zone, each from its own feature set, bootstrap and test; the whole-hepatocyte gene row is kept for the text but is no longer drawn, and the lipids are whole liver |
| `tables/levels_by_sex.csv` | The points of Figure 7G: the mean level of each sex on each diet, in the three sets the panel draws, with every feature measured from its own mean over all the standard-diet animals of both sexes. Same mice, same feature sets and same bootstrap as `main.csv`; the male level minus the female level is the difference `main.csv` reports, which the script checks on every run |
| `tables/sensitivity.csv` | The same test with other gene and lipid sets |
| `tables/sex_biased_lipids.csv` | Number of lipids that differ between the sexes on each diet, quoted in the text |
| `tables/classes.csv` | Figure S25D: sex difference of each lipid class on each diet |
| `tables/interaction_patterns.csv` | How the sex difference changes in the 249 lipids with a diet-by-sex interaction |
| `tables/body_weight.csv`, `tables/body_weight_summary.csv` | Figure S25C: interaction effects with and without body weight in the model |
| `tables/chain_axis.csv` | Figure S25F: median t of the chain-resolved sphingolipids of each N-acyl chain length, for the sex difference on each diet (`sex_SD`, `sex_WD`) and for its change (`sex_diet`) |
| `tables/chain_axis_vs_fcg.csv` | Spearman correlation of the curve on each diet with the FCG curve of Figures 4H and S12C |
| `tables/chain_lengths.csv` | Mean male-minus-female log2 difference of the species of each chain length on each diet, with intervals and the diet x sex test of Figure S25D; BH over the eight chain lengths. The C16 ceramides and the C16 sphingomyelins are tested on their own, outside that family |
| `tables/enzymes.csv` | Figure S25G: sex difference on each diet, diet effect in each sex and diet x sex contrast of *Cers6*, *Sgms1*, *Scd1*, *Elovl6* and *Elovl1* in the Workflow 14 gene model, averaged over the two zones and inside each zone. Unit: natural log of normalised expression. The `family` column names the BH family of each `q` |
| `tables/enzyme_expression.csv` | The points of Figure S25G: pericentral, periportal and zone-mean expression of those genes in each of the 28 mice |
