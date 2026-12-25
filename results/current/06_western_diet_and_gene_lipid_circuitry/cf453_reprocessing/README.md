# CF453 hepatocytes: original labels against reprocessing

> **The lipid tables below predate the lipid deduplication of 22 December 2026; the gene tables still hold.** The
> `published` and `rebuilt` tables can be made again from tracked files in a few minutes, the `rerun` tables cannot.
> What changed, by how much, and the commands:
> [`2026-12-23_STALE_pending_dedup_rerun.md`](2026-12-23_STALE_pending_dedup_rerun.md).

Since 16 December 2026 the manuscript Figures 6G–K, S25A and S25E use hepatocytes selected from the counts by
`scripts/reports/cf453_reprocessing.R` (the `rebuilt` set). This folder compares them with the collaborator's original labels
("published"). Method, thresholds and limits: [workflow 00d plan](../../../../docs/workflow_plans/00d_wdsd_zonation_preprocessing.md),
"Independent reprocessing".

| File | Content |
| --- | --- |
| `tables/figure6_summary.csv` | Figure 6H, 6J and 6K numbers for the published, `rebuilt` and `rerun` nuclei |
| `tables/anchors_all_eligible_*.csv` | Every eligible gene selection with its effects and retention on the opposite diet. The `rebuilt` file is the source of "299 of 357" in the Figure 6H text |
| `tables/class_shift_*.csv` | Figure 6J values (percentage points), new and published |
| `tables/network_pairs_*.csv` | The 24 diet-sensitive Figure 6K pairs of the original labels with their new correlations |
| `tables/hepatocytes_*.csv` | Hepatocytes, zones and pseudobulks compared with the original ones |
| `tables/cluster_filter_*.csv` | Clusters removed and the rule that removed them |
| `published_labels/` | Figure 6H, 6J and 6K source tables and gene retention with the original labels |

`rebuilt` repeats the nucleus QC from the counts. `rerun` uses the nuclei that passed the collaborator's later rerun.

**The lipid tables predate the 22 December 2026 lipid deduplication.** `class_shift_*`, `network_pairs_*`,
`published_labels/Fig6B_*` and `Fig6C_*`, and the class and pair rows of `figure6_summary.csv` were computed on 1,129
lipids, not the current 966. Their `WDSD_####` lipid IDs are row numbers of that older table and must not be joined to
current IDs. The gene tables do not depend on the lipids: on 24 December 2026 `anchors_all_eligible_published.csv` and
`anchors_all_eligible_rebuilt.csv` were reproduced to 1e-15 from the tracked pseudobulks.
