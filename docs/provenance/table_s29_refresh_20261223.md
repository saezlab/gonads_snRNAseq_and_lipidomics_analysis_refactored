# Table S29 refreshed to its own source, 23 December 2026

`results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS15_zonation_network_validation_scores.csv`
is the shipped copy of Table S29 (file name S15, manuscript number S29). It is a
byte copy of the workflow result
`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/zonation_network_validation_scores.csv`,
staged by `scripts/reports/prepare_zonation_update_report_sources.py`.

The source was re-run at `5ba65db`. The shipped copy was not: it was last
touched at `e64194c` and still held the 16 November 2026 vintage. The two
therefore disagreed, and the table a reviewer downloads contradicted the result
the verification workflows (35, 36, 48) actually read.

## What was done

The source was copied over the shipped copy, headers unchanged
(`statistic,source,condition,score,p_value,gonade_zonation`), 865 rows in both.

| | before | after |
| --- | --- | --- |
| sha256 | `1fa2f02f17a941d12b5a08261f72bafb407f16779166aa2f75d41891cd5d49f1` | `eda3b7b90cda30197e5feb02edc9cd356ffee6057cd31e9da70cc3bc26fc8481` |
| bytes | 66,334 | 66,516 |

## What moved

Measured directly on the two files, 865 shared rows, none added or dropped:

- all 865 scores differ;
- 122 change sign;
- 152 cross p = 0.05; nominally significant rows go **456 to 494**;
- largest move `ulm / phlda2 / sult3a1 / testes_portal`, +4.326 to +7.263 (Δ 2.937).

No stated conclusion in the manuscript or the response letter rests on an
individual row of this table, so no claim changes. Workflows 35, 36 and 48 abort
unless the closed-form ULM reproduces the `fcg07` copy, and they read that copy,
not this one, so the refresh does not affect them.

## Ledger entries

Both ledgers carried the live file's bytes, so both had to follow the refresh or
`verify_repository_organization.py` would keep failing on it:

- `docs/provenance/result_layout_20261120.csv` line 400: `role` `preserved` to
  `refreshed from its fcg07 source (2026-12-23)`, `bytes` 66,334 to 66,516,
  `sha256` to `eda3b7b9...`. Its `prior_sha256` column is **left at
  `1fa2f02f...`** — that is the frozen record of the bytes at the prior path,
  and it is not rewritten.
- `docs/provenance/current_release_artifacts.csv` line 459: `sha256` and `bytes`
  updated the same way, `role` `scientific_or_run_record` to the dated reason.

Both follow the convention already used by the 278 rows marked `rerun on the
deduplicated lipid panel (2026-12-22)`: the ledger describes the live bytes, the
role column says what changed them and when, and the earlier bytes stay on
record. The `legacy_path` column still points at
`results/legacy/pre_reorganization_baseline/zonation_marker_update_20261116/tables/TableS15_zonation_network_validation_scores.csv`.
That archive is ignored by Git and is **not present in this checkout**
(`results/legacy/` is empty here), so the 16 November bytes are recoverable
only from the archive itself or from Git history at `e64194c` — which is why
the hash `1fa2f02f...` is written out in full above.
