# The lipid tables of this folder are stale (23 December 2026, corrected 24 December)

**Correction.** The first version of this note said that the folder cannot be regenerated from the repository. That was
wrong for two of its three sets: the `published` and `rebuilt` tables were made again from tracked files on 24 December.
Only the `rerun` tables cannot be.

The tables were computed on 16 December 2026 (commit `3264ba7`; the commits of 20 December only moved the folder). They
predate the class harmonisation of 18 December (`e43ccfc`) and the lipid deduplication of 22 December (`5ba65db`, 1,129 to
966 lipids). The sibling folders `cf453_rewiring/` and `cf453_direct_diet/` are current.

## What changed

Re-measured on the current lipids. The tables in this folder still hold the old values.

| `rebuilt` against `published` | This folder | Current lipids |
| --- | ---: | ---: |
| Class-shift estimates | 120 | 108 |
| Correlation of the class shifts | 0.958 | 0.953 |
| Class shifts in the same direction | 89.2% | 90.7% |
| `female_PP PE-Cer` in `class_shift_rebuilt.csv` (one lipid, nine genes) | +2.73 points | +13.47 points |

- 120 became 108 through the harmonisation, not the deduplication: `CoQ8`, `CoQ9` and `CoQ10` are one class now (12 rows
  become 4), and `FAHFA` counts as `FA` (4 rows).
- The class shifts themselves moved with the deduplication. The new values equal
  `../cf453_rewiring/source_data/Fig6B_lipid_class_shift.csv`, the source of Figure 6J.
- **Do not join the `WDSD_####` lipid IDs of these tables to current ones.** The ID is the row number of the lipid table, so
  every lipid was renumbered. `scripts/reports/cf453_reprocessing_comparison.R` now stops when the numbering differs.

## What still holds

Every other row of `tables/figure6_summary.csv` is unchanged for `published` and `rebuilt`: 35 of 40 selections and 23 of 24
network pairs shared, 33 of 40 selections retained, 24 of 24 pairs in the same direction. The gene tables do not use the
lipids: `anchors_all_eligible_published.csv` and `anchors_all_eligible_rebuilt.csv` were reproduced to 1e-15, including the
"299 of 357" in the text of Figure 6H.

## How to refresh it

For each set, into a fresh directory `RUN` (about two minutes; leave out `--input-zonation` for `rebuilt`):

```bash
Rscript scripts/workflows/14_cf453_standalone_figure6.R --models-only --output=RUN/models \
  --input-zonation=data/RNA/pseudobulk_csv/published_labels_wdsd_zonation/manifest.json
Rscript scripts/workflows/15_cf453_diet_impact_figure6.R --models-only --parent=RUN/models/models.rds --output=RUN/direct
Rscript scripts/workflows/16_cf453_diet_rewiring_figure6.R --parent=RUN/models/models.rds \
  --direct=RUN/direct/diet_analysis.rds --output=RUN/rewiring
```

Copy the three files `Fig6A_*` to `Fig6C_*` from `RUN/rewiring/source_data/` of the `published` run to `published_labels/`, then:

```bash
Rscript scripts/reports/cf453_reprocessing_comparison.R --output=FRESH published=RUN_PUBLISHED rebuilt=RUN_REBUILT
```

The `rerun` set needs the 330,391 nuclei that passed the collaborator's later rerun. That list is not in the repository, so
its tables, and the `rerun` column of `tables/figure6_summary.csv`, stay as they were computed on 16 December.

`scripts/workflows/47_human_fig6_support.R` reads four tables from here. Only `class_shift_rebuilt.csv` changes for it, and
the correlation it feeds (`S3_rho`, 0.3088) does not.
