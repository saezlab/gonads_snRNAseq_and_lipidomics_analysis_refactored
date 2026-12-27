# CF453 hepatocytes: tables from the reprocessing

Since 16 December 2026 the manuscript Figures 7G–K, S25A and S25E use hepatocytes selected from the counts by
`scripts/reports/cf453_reprocessing.R` (the `rebuilt` set). Method, thresholds and limits: [workflow 00d
plan](../../../../docs/workflow_plans/00d_wdsd_zonation_preprocessing.md), "Independent reprocessing".

| File | Content |
| --- | --- |
| `tables/figure6_summary.csv` | Figure 7H, 7J and 7K counts for the `rebuilt` and `rerun` nuclei |
| `tables/anchors_all_eligible_rebuilt.csv` | Every eligible gene selection with its effects and retention on the opposite diet; the source of "299 of 357" in the Figure 7H text |
| `tables/class_shift_*.csv` | Figure 7J values, in percentage points |
| `tables/network_pairs_*.csv` | The 24 diet-sensitive Figure 7K pairs with their correlations |
| `tables/hepatocytes_*.csv` | Hepatocyte, zone and pseudobulk counts of each nucleus set |
| `tables/cluster_filter_*.csv` | Clusters removed and the rule that removed them |
| `tables/umap_embedding_structure.csv` | The numbers behind the Figure S26A subtitle |

`rebuilt` repeats the nucleus QC from the counts. `rerun` uses a later rerun of the upstream preprocessing; that
nucleus list is not in the repository, so the `rerun` columns stay as they were computed on 16 December 2026.

**The lipid tables predate the 22 December 2026 lipid deduplication.** `class_shift_*`, `network_pairs_*` and the
class and pair rows of `figure6_summary.csv` were computed on 1,129 lipids, not the current 966. Their `WDSD_####`
lipid IDs are row numbers of that older table and must not be joined to current IDs. The current class shifts are
in `../cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv`, the source of Figure 7J.

The gene tables do not depend on the lipids: on 24 December 2026 `anchors_all_eligible_rebuilt.csv` was reproduced
to 1e-15 from the tracked pseudobulks, including the "299 of 357" in the text of Figure 7H.

`scripts/workflows/47_human_fig6_support.R` reads four tables from here.

The columns and tables that compared these nuclei with the earlier scANVI labels were removed on 27 December 2026
together with those labels; the files themselves are left as they were computed, so their remaining columns still
carry those comparisons.
