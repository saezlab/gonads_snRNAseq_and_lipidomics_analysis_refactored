# CF453 hepatocytes: original labels against reprocessing

Since 16 December 2026 the manuscript Figure 6G-J and S24A use hepatocytes selected from the counts by
`scripts/reports/cf453_reprocessing.R` (the `rebuilt` set). This folder compares them with the collaborator's original labels
("published"). Method, thresholds and limits: [workflow 00d plan](../../../../docs/workflow_plans/00d_wdsd_zonation_preprocessing.md),
"Independent reprocessing".

| File | Content |
| --- | --- |
| `tables/figure6_summary.csv` | Figure 6G-I numbers for the published, `rebuilt` and `rerun` nuclei |
| `tables/anchors_all_eligible_*.csv` | Every eligible gene selection with its effects and retention on the opposite diet. The `rebuilt` file is the source of "299 of 357" in the Figure 6G text |
| `tables/class_shift_*.csv` | Figure 6H values (percentage points), new and published |
| `tables/network_pairs_*.csv` | The 24 Figure 6I pairs of the original labels with their new correlations |
| `tables/hepatocytes_*.csv` | Hepatocytes, zones and pseudobulks compared with the original ones |
| `tables/cluster_filter_*.csv` | Clusters removed and the rule that removed them |
| `published_labels/` | Figure 6G-I source tables and gene retention with the original labels |

`rebuilt` repeats the nucleus QC from the counts. `rerun` uses the nuclei that passed the collaborator's later rerun.
