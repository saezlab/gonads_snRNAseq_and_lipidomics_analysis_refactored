# Provenance manifests record this machine's absolute paths

**Found** 22 December 2026, while checking the repository after the lipid re-run.
**Status** open; the post-hoc rewrite is reapplied after each run, the durable fix is not yet made.

## What is wrong

`input_sha256.csv` and `run_manifest.json` record inputs by their absolute path on the DKFZ
cluster, for example
`/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/data/RNA/meta_data_df.csv`.
Two problems: the repository is public, so the manifests publish one machine's directory
layout, and a reader cannot resolve the paths at all.

On 22 December 26 such manifests were rewritten by hand to repo-relative paths. Re-running the
workflows put the absolute paths straight back, in 20 files under `results/current`, because the
rewrite was post-hoc and the producing code was never changed. A per-run hand fix is not a fix.

## Where it comes from

`analysis_provenance()` in `scripts/config/analysis_release.R` (lines 170-179) fills
`resolved_path` with `normalizePath()`, and the writers copy that column to disk:
`scripts/reports/cohort_panel_io.R` (`write_table("input_sha256.csv", ...)`) and
`scripts/workflows/18_fcg_gonad_chromosome.R` (`input_sha256 = provenance`), among others.

## Why it was not fixed on the spot

`resolved_path` must stay an openable absolute path in memory: `cohort_panel_io.R` line 55
re-hashes it with `digest::digest(..., file = TRUE)` to prove the input did not change during
rendering. Rewriting the column at its source would break that check. The conversion therefore
belongs at the moment of writing, after verification, not where the column is built.

Nothing was changed on 22 December because the final-pass jobs were writing these very files at
the time, and an LSF job reads its R script lazily: editing a script mid-run changes what the
running job executes.

## The fix to make

Add one helper beside `analysis_provenance()` that maps an absolute path to a portable one:
repo-relative inside the repository, `$FCGL_ROOT/...` under `misc/data`, `$FCGL_PAPER/...`
elsewhere under `fcgl_paper/`. Apply it in the writers, immediately before the manifest is
written, leaving the in-memory `resolved_path` untouched so the during-render check still works.
Then re-run the affected workflows and confirm
`grep -rl "/omics/odcf" results/current` comes back empty.

Paths outside the repository (`misc/data`, `gdx_fish/`, `imaging/dkfz/`) are legitimate records
of where an input came from; they need the markers, not deletion.
