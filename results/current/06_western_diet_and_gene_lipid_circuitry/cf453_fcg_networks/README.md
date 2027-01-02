# Zonation on each diet and the FCG networks in the diet cohort (Figures S19H to S19P)

Written by `scripts/reports/cf453_fcg_networks.R` and drawn by `scripts/reports/cf453_fcg_networks_panels.R`. Method and limits:
[workflow 16 plan](../../../../docs/workflow_plans/16_cf453_diet_rewiring_figure6.md#figures-s19h-to-s19p-1-january-2027).
CF453 cohort, seven mice per sex and diet.

| File | Content |
| --- | --- |
| `tables/zonation_t_by_diet.csv` | Figures S19H and S19I: zonation t in each sex on each diet for 20,123 genes; `context` names the 111 genes of Figure 6F. Figure S19J counts them |
| `tables/network_pairs.csv` | Figures S19K to S19P: every gene-lipid pair of the two networks, whether it is a link in the FCG mice (`link`), r there and on each diet, and its state |
| `tables/network_summary.csv` | Links kept, sign reversed, lost and gained on each diet, and the numbers expected when whole lipid profiles are shuffled among the mice |
| `tables/network_change_between_diets.csv` | Fisher's z test of r on SD against r on WD for the links measured in CF453 and the gained pairs; BH within each network |
| `input_sha256.csv` | Inputs of the run |

States: `kept`, `sign reversed` and `lost` for a link of the FCG network; `gained` for another pair above the cutoff; `also in FCG` for a pair
above the cutoff in both cohorts that the published network leaves out (not drawn); `none`; `not measured`.
