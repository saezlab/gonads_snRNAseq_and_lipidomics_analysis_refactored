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

Re-run again on 24 December 2026 after `TableS14_concordance_summary.csv` was
re-exported (commit `ea4dd71f`). Four rows moved, all of them in
`human_fisher_z`: `rho_le50` 0.1568 to 0.1561, `rho_gt50` 0.04212 to 0.04288,
`z` 0.2968 to 0.2931 and `p_two_sided` 0.767 to 0.769. The other sixty-six are
unchanged, and the Methods sentence still rounds to 0.77.

- `derived_statistics.csv`: one row per statistic (claim, value, source).
- `input_sha256.csv`: inputs and the script, with their SHA-256.
