# The WDSD lipid overlap audit was left on the pre-deduplication annotations

**Found** 22 December 2026, running `tests/test_wdsd_lipid_overlap_audit.R` after the lipid re-run.
**Status** open; needs a decision on what the audit is meant to compare.

## The failure

```
Error in wp2_load_lipid_overlap_audit() :
  Saved WDSD annotation ledger does not replay current source annotations.
```

The test passed before the lipid overhaul and fails after it. Nothing is wrong with the data;
two readers of the same lipids were migrated to Workflow 49 and one was not.

## Why

`scripts/core/wdsd_intake.R` was migrated: line 99 calls
`lipid_intake_wf49("cf453_liver_diet_20260617", root)`, so `data$lipid_ledger` now carries the
deduplicated CF453 table, **1,058 rows**
(`data/lipidomics/cf453_liver_diet_20260617/cf453_liver_diet_20260617_lipids.csv`).

`scripts/core/wdsd_lipid_overlap_audit.R` was not. `wp2_load_lipid_overlap_audit()` still reads
`new_annotation = data/metabolomics/wdsd/lipidomics_cf453.csv`, the facility merge from before
deduplication, **1,239 rows**, and then requires the ledger to replay it row for row
(line 274). 1,058 never equals 1,239, so the check can only fail.

The same function *was* half-updated: its `original_network_features` guard already expects the
deduplicated FCG matrix, "1,069 unique FCG lipid annotations (1,254 before 22 Dec 2026)". So one
of its three inputs moved to the new world and one stayed in the old.

## The decision this needs

What the audit is for governs the fix, and it is Aurelien's audit:

1. If it asks *which FCG network lipids are measured in CF453 at all*, then `new_annotation`
   should become the Workflow 49 table and the replay check is then trivially satisfied.
2. If it deliberately compares the **pre-deduplication** annotation universe against the FCG
   reference — a record of what the facility merge originally reported — then the legacy CSV is
   the right input and the replay check must stop comparing it to a ledger that no longer
   describes it.

Reading (2) is the reason the function exists under the name "overlap audit", but the ledger
comparison was clearly written when both came from the same file. Do not guess: ask, then fix.

No manuscript number is known to depend on this audit; the CF453 counts the paper reports
(1,009 primary features, 966 at QC-CV <= 30%) come from the intake, which is migrated and
passes its own tests.
