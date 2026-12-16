# Figure 6 from independently reprocessed CF453 hepatocytes

Robustness check, 16 December 2026. **Not the source of the manuscript figure**, which uses the published labels
(`data/cohorts/cf453/cell_metadata.csv`). Here the hepatocytes were selected again from the counts without those labels.
Method, thresholds and limits: [workflow 00d plan](../../../../docs/workflow_plans/00d_wdsd_zonation_preprocessing.md),
"Independent reprocessing".

| File | Content |
| --- | --- |
| `tables/figure6_summary.csv` | Figure 6G-I numbers for the published, `rebuilt` and `rerun` nuclei |
| `tables/anchors_all_eligible_*.csv` | Every eligible gene selection with its effects and retention on the opposite diet. The `published` file is the source of "294 of 362" in the Figure 6G text |
| `tables/class_shift_*.csv` | Figure 6H values (percentage points), new and published |
| `tables/network_pairs_*.csv` | The 24 published Figure 6I pairs with their new correlations |
| `tables/hepatocytes_*.csv` | Hepatocytes, zones and pseudobulks compared with the published ones |
| `tables/cluster_filter_*.csv` | Clusters removed and the rule that removed them |
| `panels/*_reprocessed.pdf` | Figure 6G, 6H and 6I from the `rebuilt` nuclei. 6I shows the 24 published pairs |

`rebuilt` repeats the nucleus QC from the counts. `rerun` uses the nuclei that passed the collaborator's later rerun.
