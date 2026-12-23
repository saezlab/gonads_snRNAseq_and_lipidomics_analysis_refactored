# Derived manuscript statistics (Workflow 32)

Tests, intervals and counts quoted in the manuscript or response letter that
are computed from other workflows' tracked outputs. They span all sections.
See `docs/workflow_plans/32_derived_statistics.md` for each claim and value.

Run on 13 December 2026:
`Rscript scripts/workflows/32_derived_statistics.R --output=results/runs/workflow32_derived_statistics`.

Re-run on 23 December 2026 against the deduplicated CF453 panel (Workflow 49):
`Rscript scripts/workflows/32_derived_statistics.R --output=results/runs/wf32_refresh_20261223`.
Twelve of the seventy rows moved, all of them in `fig6_diet_by_sex` and
`fig6d_bootstrap`; the other fifty-eight, including `fig5a_zonation_r` and
`human_fisher_z`, are unchanged.

- `derived_statistics.csv`: one row per statistic (claim, value, source).
- `input_sha256.csv`: inputs and the script, with their SHA-256.
