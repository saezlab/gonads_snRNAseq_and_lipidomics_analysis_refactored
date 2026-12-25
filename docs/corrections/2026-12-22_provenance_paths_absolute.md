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

## Addendum, 22 December 2026: the durable fix is in

The producing code now writes portable records, so a re-run no longer reintroduces the absolute
paths. Two helpers sit beside `analysis_provenance()` in `scripts/config/analysis_release.R`:

- `analysis_portable_path()` maps one path: repo-relative inside the repository, otherwise
  `$FCGL_ROOT/...` for anything under `fcgl_paper/`. It is **idempotent** — an already-relative
  record maps to itself — and leaves a path outside both roots alone.
- `analysis_portable_manifest()` applies it to the path-bearing columns of a manifest
  (`path`, `resolved_path`, `opened_path`, `file`, `generated_file`, `source_table`, ...).

The note above proposed `$FCGL_PAPER` for the second case. That marker does not exist in this
repository; `$FCGL_ROOT` is the one already in use — `29_zonation_sex_neutral_markers.R` writes
it into a manifest and `00b/00d/00e` read it from the environment — so the fix follows the
existing convention instead of adding a second one.

The conversion happens **at the moment of writing**, after the during-render re-hash, exactly as
this note required: `resolved_path` stays an openable absolute path in memory, so
`cohort_panel_io.R`'s "Input changed during rendering" check still works.

Writers changed: `cohort_panel_io.R`, `18_fcg_gonad_chromosome.R`, `05_zonation_analysis.R`,
`zonation_update_fcg.R` (reference provenance, both panel manifests, the source-fit hashes and
`zmu_append_panel`), `cf453_standalone.R` (`cf6_write`, which covers the whole diet chain),
`cf453_figure6a_layouts.R` (core and report), the three CF453 panel-manifest writers, and the
MOON panel renderer.

**Two readers had to change with them.** `cf453_diet_impact.R` and `cf453_diet_rewiring.R`
recover an input's expected hash with `match(paths, prior$path)` against the parent's
`provenance_sha256.csv`. Making the manifest portable broke that match and Workflow 15 failed
with "Missing recorded input hash"; four downstream stages failed with it. Both now match on
`analysis_portable_path()` of each side, which works against a portable manifest and against the
absolute ones still promoted under `results/current`.

## How it was checked

Three full `scripts + data -> outputs` runs, 11 stages each (Workflows 05 FCG, 07 zonal, 05 GDX,
18, 14, 15, 16, the three Figure 6 reports and the 47-panel saved-panel replay):

| run | stages passing | files with an absolute path |
| --- | --- | --- |
| `results/runs/e2e_20261222` (before) | 11 of 11 | 17 |
| `results/runs/e2e_20261222b` (writers only) | 6 of 11 | 1 |
| `results/runs/e2e_20261222c` (writers + readers) | **11 of 11** | **0** |

Against the pre-fix run, run `c` has **221 CSVs byte-identical, 0 content differences**; the only
files that changed are the 19 manifests, which is the fix. `grep -rl "/omics/odcf"` over the run
is empty.

**Not done here: the promoted tree.** The 18 affected files under `results/current` are still
absolute, because promoting re-run outputs is James's decision, not a side effect of a code fix.
Until they are re-run and promoted, `grep -rl "/omics/odcf" results/current` still returns 18.
