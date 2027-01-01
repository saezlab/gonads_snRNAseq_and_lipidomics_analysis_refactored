# Sex differences on each diet (Figures S20B, S20D to S20G, S19D and S19E)

Written by `scripts/reports/cf453_sex_bias_by_diet.R`. Method, results and limits:
[workflow 15 plan](../../../../docs/workflow_plans/15_cf453_diet_impact_figure6.md), and for Figures S20D to S20G
[its own section](../../../../docs/workflow_plans/15_cf453_diet_impact_figure6.md#figures-6h-to-6k).

| File | Content |
| --- | --- |
| `tables/main.csv` | The p values of Figure S20B: sex difference of the male-biased and female-biased features on each diet, and half the gap between them, with intervals and diet x sex p values. The genes are measured in the pericentral and in the periportal zone, each from its own feature set, bootstrap and test; the whole-hepatocyte gene row is kept for the text and is not drawn, and the lipids are whole liver |
| `tables/levels_by_sex.csv` | The points of Figure S20B: the mean level of each sex on each diet, in the three sets the panel draws, with every feature measured from its own mean over all the standard-diet animals of both sexes. Same mice, same feature sets and same bootstrap as `main.csv`; the male level minus the female level is the difference `main.csv` reports, which the script checks on every run |
| `tables/sensitivity.csv` | The same test with other gene and lipid sets |
| `tables/sex_biased_lipids.csv` | Number of lipids that differ between the sexes on each diet, quoted in the text |
| `tables/classes.csv` | Figure S19E: sex difference of each lipid class on each diet |
| `tables/interaction_patterns.csv` | How the sex difference changes in the 249 lipids with a diet-by-sex interaction |
| `tables/body_weight.csv`, `tables/body_weight_summary.csv` | Figure S19D: interaction effects with and without body weight in the model |
| `tables/chain_axis.csv` | Figure S20D: median t of the chain-resolved sphingolipids of each N-acyl chain length, for the sex difference on each diet (`sex_SD`, `sex_WD`) and for its change (`sex_diet`) |
| `tables/chain_axis_vs_fcg.csv` | Spearman correlation of the curve on each diet with the FCG curve of Figures 3H and S7D |
| `tables/chain_lengths.csv` | Mean male-minus-female log2 difference of the species of each chain length on each diet, with intervals and the diet x sex test of Figure S19E; BH over the eight chain lengths. The C16 ceramides and the C16 sphingomyelins are tested on their own, outside that family |
| `tables/enzymes.csv` | Figures S20E (*Cers6*) and S20F (*Scd1*): sex difference on each diet, diet effect in each sex and diet x sex contrast of *Cers6*, *Sgms1*, *Scd1*, *Elovl6* and *Elovl1* in the Workflow 14 gene model, averaged over the two zones and inside each zone. Unit: natural log of normalised expression. The `family` column names the BH family of each `q` |
| `tables/enzyme_expression.csv` | The points of Figures S20E and S20F: pericentral, periportal and zone-mean expression of those genes in each of the 28 mice |
| `tables/enzyme_cpm.csv` | Mean counts per million (TMM) of the same genes in the whole-hepatocyte pseudobulk, by sex and diet |
| `tables/scd1_lipid_sets.csv` | The points of Figure S20G, one row for each mouse and set: the mean over the set of log2 abundance, each lipid measured from its mean over all the standard-diet animals. The sets are the *Scd1* set of Figure 2I, chain-resolved TG and DG carrying a 16:1 or 18:1 chain (183), and the other chain-resolved TG and DG (96) |
| `tables/scd1_lipid_set_tests.csv` | Male minus female in each set on each diet, with intervals and the diet x sex test, and the Western-diet shift of the set in each sex (`diet_female`, `diet_male`, log2; `change` is their difference). The last row is the same test on the difference between the two sets in each mouse, the three-way set x diet x sex contrast. This table is the published source of the numbers Figure S20G prints and the Results quote: the report reads it back and checks each column against the run |
| `tables/scd1_lipid_set_members.csv` | The lipids of the two sets |
