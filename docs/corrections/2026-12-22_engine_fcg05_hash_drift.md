# The recorded hash of `engine_fcg05` was three reviewed commits out of date, and one of them disabled the historical threshold replay

- **Found:** 2026-12-22, running `tests/test_analysis_release.R` during the end-to-end run.
- **Fixed in:** this branch.
- **Present on `main`:** the hash drift, no — the three commits are on this branch only.

## What failed

```
Error: digest::digest(analysis_path("engine_fcg05"), file = TRUE, algo = "sha256") == "c5605723..." is not TRUE
```

`tests/test_analysis_release.R` pins the SHA256 of the two frozen implementation engines. The
recorded value for `scripts/core/engines/05_zonation_analysis_legacy.R` was
`c560572332047ce3ce0cb065662d32a112241bcc2d46600824b424232ae25410`, set when the test was written
(`f45e2a97`). The file now hashes to
`5b18f628d08b6777db1528c27057ed8e7bb187f6c08927e35f535ab0833a3254`.

The failure predates this session's work: it reproduces unchanged at `9671cbc`, the commit the
session started from.

## Where the drift came from

All of it, and only it, is three reviewed commits on this branch, each of which edited section 11
of the engine (`# 11. OPTIMAL THRESHOLD DETECTION`, lines 817-991) and none of which updated the
recorded hash:

| commit | engine hash after it | what it changed |
| --- | --- | --- |
| `f45e2a97` | `c5605723...` | the hash recorded in the test |
| `fbf553a0` | `62cbacee...` | `FCG05_ZONATION_THRESHOLD` holds the threshold at a pre-specified value |
| `d97afe70` | `1bd72771...` | symmetric stability in the threshold score (James approved, 21 Dec) |
| `f70abaf8` | `5b18f628...` | the threshold fixed at 4.4 (173 genes) |

`git diff f45e2a97 HEAD -- scripts/core/engines/05_zonation_analysis_legacy.R` is 21 added and 2
removed lines, all inside section 11: `stability` became the symmetric mean of the step into and
out of each grid value (`stability_one_sided` keeps the old term), and an
`FCG05_ZONATION_THRESHOLD` override, defaulting to `"4.4"`, now sets `optimal_threshold` after the
argmax is computed. Nothing else in the engine changed, and `engine_validation07` did not change at
all. So this is drift with a known, deliberate, dated cause, not an unexplained edit — but it was
only recoverable from the history, which is what the hash exists to force.

## What the drift was hiding

Section 11 is not only executed by Workflow 05. `zmu_replay_old_threshold()` in
`scripts/core/zonation_update_fcg.R` extracts the same section as text, from `# 11. OPTIMAL` to
`# 12. IDENTIFY`, evaluates it against the archived historical inputs, and then asserts

```r
stopifnot(abs(e$optimal_threshold - zmu_old()$threshold) < 1e-12)
```

that is, that replaying the section reproduces the argmax stored in the archived
`optimal_threshold_metrics.csv`. Lines 964-981 of the engine — the `FCG05_ZONATION_THRESHOLD`
override — are inside the extracted range, so since `f70abaf8` the replay sets
`optimal_threshold` to the environment default 4.4 whatever the replayed score maximises. The
archived argmax is the published 4.4. The assertion therefore holds **by construction** and can no
longer fail for the reason it was written to catch: that a change to the objective stops
reproducing the published threshold. It is the same objective change (`d97afe70`) whose own comment
claims the symmetric form "reproduces the published 4.4 on the pre-deduplication data" — the check
that would have evidenced that claim was disabled one commit later.

This was found by reading, not by running: the archived bundle
(`miscellaneous/older_results/zonation_two_marker/`) is not present in this checkout, so
`zmu_replay_old_threshold()` cannot execute here and the dead assertion cannot be demonstrated
failing. It runs wherever the historical archive is restored.

## The fix

1. `tests/test_analysis_release.R` records `5b18f628...`, with the three commits, the reason and a
   line saying not to refresh the hash to clear a failure. The superseded value is kept in the
   comment, so the drift stays legible rather than being erased.
2. `zmu_replay_old_threshold()` sets `FCG05_ZONATION_THRESHOLD="argmax"` around its `eval`, and
   restores the previous value on exit. The replay takes the maximum, as it did before `f70abaf8`,
   so its assertion compares two independently computed thresholds again. Workflow 05's own run is
   untouched and still uses the fixed 4.4.

Deliberately not changed: the engine itself, the fixed 4.4 threshold, the symmetric stability
term, and `docs/provenance/workflow_documentation_audit_20261118.json`, which records
`c5605723...` as the hash seen on 18 November. That is a true historical observation and is not
rewritten.

## Checked

- Both frozen-engine hash assertions pass.
- `tests/test_analysis_release.R` now reaches its CF453 cache stage and stops only on the ignored
  `results/current/06_.../cf453_models/models.rds`, absent from this checkout — the same reason
  `tests/qa_pseudobulk_csv_consumers.R` cannot run here. The hash stage is no longer the blocker.
- `scripts/core/zonation_update_fcg.R` parses.

## Still open

`zmu_replay_old_threshold()` has not been executed with the restored guard, because the archived
bundle is not in this checkout. Whoever next runs Workflow 17 with the historical archive restored
should confirm that the replay's argmax still equals the archived argmax. If it does not, the
symmetric stability term does not reproduce the published threshold on the historical inputs, and
`d97afe70`'s comment needs revisiting — that is the question this guard was meant to answer.

## Addendum, 25 December 2026: the same drift in `engine_validation07`

This note says `engine_validation07` had not changed. That was true on 22 December. On
24 December commit `88b38063` ("A figure that fails to draw now stops the run instead of being
saved empty") edited `scripts/core/engines/07_validation_experiments_legacy.R` and did not update
the recorded hash, so `tests/test_analysis_release.R` failed again, on the second engine:

| commit | engine hash after it | what it changed |
| --- | --- | --- |
| `f45e2a97` | `730420ac...` | the hash recorded in the test |
| `88b38063` | `a0ea86bc...` | `pheatmap(` became `pheatmap::pheatmap(` in the `knockdown_heatmap.pdf` call, with a four-line comment |

`git diff f45e2a97 HEAD` on the engine is that one call and its comment, 5 lines added and 1
removed. It decides which package draws one heatmap and touches no computation. The test now
records `a0ea86bc...`, with the old value kept in its comment.
