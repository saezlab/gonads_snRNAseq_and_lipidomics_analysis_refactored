# Repository maintenance

Run from the repository root. None of these tools stages, commits or pushes.

| Tool | Purpose |
| --- | --- |
| `audit_github_readiness.py --strict` | Prospective Git tree, file-size/local-state gates and nonshipping dependency/link ledgers |
| `verify_repository_organization.py --require-full-archive` | Verify every retained local archive/result/input record and approved scientific bytes |
| `verify_repository_organization.py` | Verify available records and mandatory current inputs; report absent external payloads separately |
| `build_analysis_index.py` | Render the manuscript index and reverse references from the curated mapping, or invoke the full documentation build |
| `build_workflow_documentation.py` / `--check` | Render or validate the workflow contracts and manuscript index, including source coverage, registry keys, panel labels and artifact paths |
| `export_pseudobulk_csv.R` | Export or verify seven declared local pseudobulks as CSV parts under 50 MB; source RDS stays local |
| `build_pseudobulk_input_index.py` | Rebuild the public CSV/JSON input hash index; never includes RDS objects |
| `repository_paths.py` | Shared Python resolver for original paths in immutable provenance |
| `replay_manuscript_results.py --scratch results/runs/NAME` | Recompute manuscript workflows into a parallel subsection layout using saved MOFA models and record execution paths and checksums |

The release selection and prefix relocations are in `scripts/config/analysis_release.json`. The R counterpart is `scripts/config/analysis_release.R`. Exact moves, approved input copies and result inventories are under `docs/provenance/`.

The cleanup changes paths, defaults and documentation, not scientific results. To adopt a future analysis release, first validate it and record its provenance, then intentionally update the release registry and indices. Do not overwrite the approved production files or rewrite frozen manifests to conceal changes.

## Workflow documentation maintenance

`docs/workflow_dependencies.json` is the maintained, code-audited contract. Update it together with the matching workflow plan whenever inputs, producers, execution modes or outputs change. Then run:

```sh
python3 scripts/maintenance/build_workflow_documentation.py
python3 scripts/maintenance/build_workflow_documentation.py --check
```

This generates `docs/WORKFLOW_REFERENCE.md`, `docs/analysis_catalog.csv`,
`docs/workflow_dependencies.csv` and `results/current_panels.md`. Update
`docs/manuscript_index.json` when panel labels, results or handoffs change.
The builder checks complete panel and table coverage against the declared
inventory and verifies artifact and workflow links. Availability reflects the
tracked files and local checkout, including CSV transport payloads.
