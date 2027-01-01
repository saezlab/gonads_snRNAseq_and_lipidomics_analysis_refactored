# CF453 hepatocytes: tables from the reprocessing

Since 16 December 2026 the manuscript Figures S20B, S20C and S20E to S20G and old 6L and old 6M, S18A and S19F use hepatocytes selected from the counts by
`scripts/reports/cf453_reprocessing.R` (the `rebuilt` set). Method, thresholds and limits: [workflow 00d
plan](../../../../docs/workflow_plans/00d_wdsd_zonation_preprocessing.md), "Independent reprocessing".

| File | Content | Producer |
| --- | --- | --- |
| `tables/anchors_all_eligible_rebuilt.csv` | Every eligible gene selection with its effects and retention on the opposite diet; the source of "299 of 357" in the Figure S20C text | `scripts/reports/cf453_anchor_eligibility.R` |
| `tables/umap_embedding_structure.csv` | The numbers behind the Figure S18D subtitle | `scripts/figures/figure_s26.R` |
| `tables/cluster_filter_rebuilt.csv` | Clusters removed and the rule that removed them; byte-identical to `data/cohorts/cf453/reprocessed/cluster_filter.csv` | `scripts/reports/cf453_reprocessing.R` |
| `tables/figure6_summary.csv` | Figure S20C, old 6L and old 6M counts per nucleus set | none |
| `tables/class_shift_*.csv` | old Figure 6L values, in percentage points | none |
| `tables/network_pairs_*.csv` | The 24 diet-sensitive old Figure 6M pairs with their correlations | none |
| `tables/hepatocytes_*.csv` | Hepatocyte, zone and pseudobulk counts of each nucleus set | none |
| `tables/cluster_filter_rerun.csv` | The same filter for the `rerun` nuclei | none |
| `tables/anchors_all_eligible_rerun.csv` | The same selections for the `rerun` nuclei | none |

`rebuilt` repeats the nucleus QC from the counts. `rerun` uses a later rerun of the upstream preprocessing; that
nucleus list is not in the repository, so no `rerun` file can be made again and those columns stay as they were
computed on 16 December 2026.

**What can and cannot be recomputed.** `anchors_all_eligible_rebuilt.csv` is reproduced byte for byte from the
tracked pseudobulk exports: fit the Workflow 14 and 15 models, then run `cf453_anchor_eligibility.R`, which asserts
the five counts the Figure S20C text quotes. The files marked "none" above were written by a comparison with the
earlier scANVI labels that is no longer in the repository, so no script writes them now. They keep the columns that
comparison produced — `figure6_summary.csv` has a `published` column, `class_shift_*.csv` a `published` column,
`network_pairs_*.csv` `published_SD`, `published_WD` and `selected_again`, and `hepatocytes_*.csv` is entirely
counts of one nucleus set against the other. Their bytes are left as they were computed. No number in the
manuscript, the reviewer responses or the cover letter rests on them.

**The lipid tables predate the 22 December 2026 lipid deduplication.** `class_shift_*`, `network_pairs_*` and the
class and pair rows of `figure6_summary.csv` were computed on 1,129 lipids, not the current 966. Their `WDSD_####`
lipid IDs are row numbers of that older table and must not be joined to current IDs. The current class shifts are
in `../cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv`, the source of old Figure 6L.

The gene tables do not depend on the lipids: on 24 December 2026 `anchors_all_eligible_rebuilt.csv` was reproduced
to 1e-15 from the tracked pseudobulks, including the "299 of 357" in the text of Figure S20C.

`scripts/workflows/47_human_fig6_support.R` reads four tables from here.

The columns and tables that compared these nuclei with the earlier scANVI labels were removed on 27 December 2026
together with those labels; the files themselves are left as they were computed, so their remaining columns still
carry those comparisons.
