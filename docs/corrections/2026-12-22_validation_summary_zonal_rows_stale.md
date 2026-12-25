# The two zonal rows of `validation_summary.csv` come from the retired zonation release

- **Found:** 2026-12-22, while reproducing Aurelien's results from his own commit (95c2d62).
- **Fixed in:** not fixed; this note records the defect and how to see it.
- **Present on `main`:** yes.

## What is wrong

`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/validation_summary.csv`
has six rows. Four describe the global knockdown validation and are current. The
other two do not:

| Metric | Saved value | Current release |
| --- | --- | --- |
| Genes validated (zonation network) | 2 | 2 |
| Gene-lipid edges (zonation-specific) | 97,578 | 216,423 |

97,578 is the number of lipid-target edges in the **two-marker** zonation
networks kept at `misc/data/primary_heps_lipidomics/cormat_*_full_SIF.csv`
(31,275 + 37,530 + 15,012 + 13,761). The expanded-marker release in
`results/current/05_.../fcg05/networks/` gives 216,423 under the same filter
(48,789 + 116,343 + 30,024 + 21,267). The saved row therefore describes a
zonation release that the paper no longer uses.

## Why no current entry regenerates it

Only the legacy engine `scripts/core/engines/07_validation_experiments_legacy.R`
writes this file, from a single session in which both its global and its zonal
sections had run. The maintained entry point does not reproduce that:
`validation_global_run()` extracts sections 1-7 and 10-11 of the engine,
deliberately leaving out sections 8-9 (the zonal validation), and injects

```r
available_zonation <- character(0) # Prevent inherited interactive zonation state.
```

so that an interactive leftover cannot leak into a global run. Section 10 then
writes 0 for both zonal rows. Running `--global-only` today gives:

```
Genes validated (zonation network),0
Gene-lipid edges (zonation-specific),0
```

The four global rows match the saved file exactly (661, 5, 3 and 635,963), so
the global half reproduces and only these two rows are stale.

## What to do

The file is not cited in the manuscript; the zonal validation is reported from
`fcg07/` (Figure 5F and Table S29), which is current. Either drop the two rows
from the promoted file, or have the maintained zonal entry write its own
summary and promote that. Until then, do not quote 97,578.

---

## Addendum, 22 December 2026: 97,578 was already gone, and a false zero had replaced it

James asked for this to be fixed without waiting for Aurelien. Re-reading the promoted file first
changed what the fix had to be.

**The stale number is no longer in the tracked file.** `5ba65db` ("Re-run every lipid-dependent
result on the deduplicated panel at the 4.4 threshold") regenerated it, and the promoted copy now
reads 554 lipids and 540,796 global edges — not the 661 and 635,963 recorded above. 97,578 is gone
with them. The values in the body of this note describe Aurelien's commit, which survives in this
checkout only under `results/runs/aurelien_replay_20261222/`; the note was written against that
replay and remains accurate about it.

**What the re-run left behind is worse in a quieter way.** Both zonal rows now read `0`:

```
"Genes validated (zonation network)",0
"Gene-lipid edges (zonation-specific)",0
```

A global-only run does not execute sections 8-9 at all, so it has computed nothing about the zonal
network. The frozen engine's section 10 falls back to `if (exists(...)) ... else 0`, and with
`available_zonation` injected as `character(0)` it takes the `length()` branch, so the absence is
written out as a measurement. A reader is told the zonal validation found no genes and no edges.
It found 2 genes and 216,423 gene-lipid edges, reported from `fcg07/` (Figure 5F, Table S29). A
stale number had become a false one, which is harder to notice: 97,578 was at least visibly odd,
whereas 0 reads as a result.

**Fix.** Of the two options this note offered, the first, with the producer changed rather than the
file. `validation_global_runtime()` in `scripts/core/validation_global.R` now drops both zonation
rows from `summary_stats` before section 10 prints and writes it, so a global-only run reports only
what it computed. The frozen engine is not touched — it is pinned by hash in
`tests/test_analysis_release.R` and its adapter already rewrites extracted text this way.
`summary_stats` is read nowhere after section 10 (engine lines 637, 656, 659 are its only uses), so
nothing else in the run sees the change.

The regenerated file was promoted. Its four global rows are byte-identical to the promoted values,
so the committed change is exactly the removal of the two rows and nothing else.

**Checked.** `--global-only --validate-only` passes; a full `--global-only` run exits 0 and writes
the four-row summary. Re-running with the change reverted gives a byte-identical run apart from
those two rows, confirming nothing else moved.

**Found while checking this, and not fixed.** The promoted
`structural_consistency/consistency_structural_regression_summary.csv` in the same directory holds
10 rows the maintained entry point does not reproduce: 5 lipid classes each for `SULT3A1` and
`MTMR11`, neither of which appears in a `--global-only` run. The runs with and without this fix are
byte-identical on that file, so it is pre-existing and unrelated. It is the same family of defect as
the one above — a promoted file carrying rows no current entry point regenerates — and wants the
same treatment, but which genes the structural analysis is meant to cover is a question about the
analysis, not about this fix. Do not quote the SULT3A1 or MTMR11 structural rows until someone
confirms where they came from.
