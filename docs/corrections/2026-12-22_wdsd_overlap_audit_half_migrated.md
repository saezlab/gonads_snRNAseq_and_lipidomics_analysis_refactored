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

---

## Addendum, 22 December 2026: reading (1), and it was not a path swap

James asked for this to be resolved without waiting for Aurelien. Reading the code settles the
question the note above left open, and the answer is reading (1) — but on different grounds than
the note gives, and the migration needed four changes, not one.

**`new_annotation` never entered the comparison.** It is read once, at the guard, and is not passed
to `wp2_lipid_overlap_audit()`. The CF453 side of the audit is `data$lipid_ledger`, always. So the
note's framing — that the audit might "deliberately compare the pre-deduplication annotation
universe against the FCG reference" — does not describe what the function does: the legacy CSV was
never an annotation universe being compared, only the file the ledger was checked against. Once the
ledger moved to Workflow 49, the guard was comparing a ledger to a file it was no longer built from.
There was no second reading to choose.

The guard's purpose is the `data=` argument: a *saved* intake that has gone stale against the
current source. That is worth keeping, so the guard was repointed rather than removed.

**What the migration actually needed:**

1. `new_annotation` is now `data/lipidomics/cf453_liver_diet_20260617/cf453_liver_diet_20260617_lipids.csv`.
   The facility merge is untouched and remains the recorded export for Workflows 41 and S24.
2. **The guard had to stop intersecting column names.** Workflow 49 renames the exported annotation
   fields, so `intersect(names(current_new), names(ledger))` would have matched only `ion_mode`,
   `qc_cv_percent`, `n_features_merged` and the 28 sample columns: every annotation field would have
   dropped out of the check silently, leaving a guard that still claimed to verify annotations. It
   now compares through the explicit mapping `lipid_intake_wf49()` applies, all 12 fields.
   `qc_cv_percent` is compared at three significant figures, because `49_lipid_feature_dedup.py`
   writes it with `%.3g` while `wdsd_intake.R` recomputes it at full precision from the seven QC
   injections; the two agree exactly at that precision on all 1,058 rows, and no feature crosses the
   QC-CV <= 30% line differently (966 either way).
3. **Workflow 49 does not carry `INCHIKEY` or `SMILES`,** and the audit requires both: they decide
   the `library_identifier_only_structure_mismatch` category and the `same_INCHIKEY` diagnostic. They
   are read back from the per-mode exports on `(ion_mode, Alignment ID)`, the key
   `lipid_intake_wf49()` already uses for `Fill %` and the QC columns, so a merged feature takes its
   primary feature's identifiers. All 1,058 rows match exactly one export row and both fields are
   non-empty on every one. The two exports are recorded in `input_paths`.
4. **`canonical_lipid` meant something different.** The audit requires
   `canonical_lipid == wp1_canonical_lipid("Metabolite name")`; in the Workflow 49 ledger it is
   Workflow 50's crosswalk name, which tags 24 CF453 features as experiment-specific
   (`CAR(4:0@cf453_liver_diet_20260617)`) and differs on 130 of 1,058 rows. The FCG reference
   columns are untagged canonical names, so a tagged name can never match one and the audit would
   have reported those features as absent when they are measured. The audit therefore computes its
   own canonical form, which is unique across all 1,058 rows, and the crosswalk's name is kept
   beside it as `workflow50_canonical_lipid` so the two verdicts can be compared instead of one
   being discarded. This keeps the audit an independent check on the crosswalk, which is what it is
   for, rather than a restatement of it.

**The audit's numbers moved as the panel did.** `tests/test_wdsd_lipid_overlap_audit.R` froze the
pre-deduplication result throughout, and its `original_network_features` path was stale as well, so
it could not reach its own assertions. Every count was re-derived from the deduplicated inputs and
the superseded value is kept in a comment beside each:

| quantity | before | after |
| --- | --- | --- |
| FCG reference annotations (`original_ledger`) | 1,254 | 1,069 |
| CF453 ledger rows (`new_ledger`) | 1,240 | 1,058 |
| CF453 primary features | 1,177 | 1,009 |
| exact final-annotation matches (`safe_map`) | 752 | 618 |
| conditional compatibility map | 854 | 726 |
| independently enumerated alias coverage | 959 | 798 |
| ... of which not exact primary | 207 | 180 |
| exact pairs sharing INCHIKEY | 740 | 616 |
| exact pairs with differing adduct | 63 | 43 |

Category counts: `exact_final_annotation` 618, `shared_coarse_annotation_alias_only` 176,
`no_exported_annotation_or_same_class_formula_candidate` 262, `position_resolution_candidate_only`
5, `unordered_chain_CL_candidate_unresolved` 4, `library_identifier_only_structure_mismatch` 2,
`same_class_formula_only_possible_isomers` 2 — summing to 1,069. The structural assertions were not
touched and still hold: no duplicate feature or reference in the conditional map, every exact pair
shares a formula, the conditional-additional pairs are all alias matches within 5 ppm at degree 1
and disjoint from the safe map, maximum mass difference under 8 ppm, median above 1 ppm, and no
non-CL row in the CL category.

`1,009` is the primary-feature count the manuscript already reports for CF453, and it is reproduced
here independently. No manuscript number changes: the audit is not cited, and the counts the paper
takes from the intake (1,009 primary, 966 at QC-CV <= 30%) are unchanged.

**Still open.** The 130 names where the audit and the crosswalk disagree are now recorded but not
reconciled. Two verdicts on cross-experiment identity coexist by design, and nothing yet reports
where they disagree. Whether that disagreement is worth a supplementary note is Aurelien's call, not
a defect.
