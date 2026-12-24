# 23 December 2026 — this folder is stale and cannot be regenerated from the repository

Every file in `cf453_reprocessing/` was last written on **20 December 2026** (commit `e64194c`).
It therefore predates the 22 December lipid deduplication (Workflow 49, which took CF453 from
1,129 to 966 features) and the Workflow 50 crosswalk. Its sibling folders **were** re-run on the
deduplicated panel on 22 December (commit `5ba65db`), so this folder now disagrees with them.

Do not quote numbers from this folder, and do not treat the disagreement below as a result.

## What is demonstrably stale

Measured on commit `069a4ec`:

| Quantity | This folder (20 Dec) | Refreshed sibling (22 Dec) |
| --- | --- | --- |
| `tables/class_shift_rebuilt.csv`, `tables/class_shift_rerun.csv` | **120** rows (30 classes x 4 contexts) | `../cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv`: **108** rows (27 classes x 4 contexts) |
| `female_PP PE-Cer` shift | `class_shift_rebuilt` `new` = **+2.7285** pp<br>`class_shift_rerun` `new` = **+13.8987** pp | `delta_percentage_points` = **+13.4715** pp |

The 120-vs-108 gap is fully accounted for and is **not** itself caused by the deduplication:

- `CoQ8`, `CoQ9`, `CoQ10` are three separate classes here but one harmonised `CoQ` class in the
  refreshed table (4 contexts x 3 classes = 12 rows collapse to 4);
- `FAHFA` is present here and absent there (4 rows);
- 120 − 12 − 4 + 4 = 108.

That collapse comes from the 18 December class harmonisation (`e43ccfc`). The **values**, by
contrast, did move with the deduplication — `female_PP PE-Cer` is the clearest case above, and the
refreshed row rests on a single lipid (`n_lipids` = 1, `n_genes` = 9), so it is unstable by nature.

Other tables in this folder rest on the same 20 December vintage, including
`tables/anchors_all_eligible_rebuilt.csv` (357 selections, 312 genes, 299 retained — the source of
the "299 of 357" sentence in `README.md`), `tables/figure6_summary.csv` and
`tables/network_pairs_rebuilt.csv`. They have **not** been re-measured against the deduplicated
panel, so their agreement with the current Figure 6 is unverified either way.

## Why it cannot be regenerated here

`scripts/reports/cf453_reprocessing_comparison.R` takes one run directory per nucleus label set
and reads, for each of them:

- `<run>/models/models.rds`
- `<run>/direct/diet_analysis.rds`
- `<run>/rewiring/`

These are the outputs of Workflows 14, 15 and 16 for the `rebuilt` and `rerun` nucleus label sets.
None of them is in the repository and none is on this machine:

- `git ls-files | grep -E 'models\.rds|diet_analysis\.rds'` returns **0** rows;
- a `find` over the working tree returns no `models.rds` and no `diet_analysis.rds`;
- a `find` over `$FCGL_ROOT` (`fcgl_paper/misc/data`) returns neither. The nearest artefacts,
  `misc/data/cf453_standard_pipeline/verify_rebuilt_stopped_0205/` and `verify_rerun_stopped_0205/`,
  are by their own names stopped runs, not finished ones.

Regenerating this folder therefore requires re-running Workflows 14/15/16 for **both** label sets
from the CF453 counts first. That is a cluster job, not a repair, and it was not attempted during
this audit. Nothing here has been edited or re-derived: a fabricated refresh would be worse than a
stale one that says so.

## If it is refreshed

The refresh must be done for both label sets at once and the whole folder promoted together,
because `tables/figure6_summary.csv` reports `published`, `rebuilt` and `rerun` side by side.
Note also that `scripts/workflows/47_human_fig6_support.R` (revision-control Task 14) reads
`tables/anchors_all_eligible_rebuilt.csv`, `tables/figure6_summary.csv`,
`tables/class_shift_rebuilt.csv` and `tables/network_pairs_rebuilt.csv` from here while reading
other inputs from the already-refreshed `cf453_direct_diet/` and `cf453_rewiring/`. Task 14 is
consequently running on mixed vintages today; see
`../../../revision_controls/task14_human_fig6/` and the audit report for 23 December.
