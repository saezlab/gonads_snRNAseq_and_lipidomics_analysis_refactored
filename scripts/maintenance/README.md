# Repository maintenance

Run from the repository root. None of these tools stages, commits or pushes.

| Tool | Purpose |
| --- | --- |
| `audit_github_readiness.py --strict` | Prospective Git tree, file-size/local-state gates and nonshipping dependency/link ledgers |
| `verify_repository_organization.py --require-full-archive` | Verify every retained local archive/result/input record and approved scientific bytes |
| `verify_repository_organization.py` | Verify available records and mandatory current inputs; report absent external payloads separately |
| `build_analysis_index.py` | Render the manuscript index and reverse references from the curated mapping, or invoke the full documentation build |
| `check_connector_lines.py FIGURE.pdf` | Measure the stroke width, page grid and rendered thickness of a figure's connector lines |
| `build_workflow_documentation.py` / `--check` / `--check-shared` | Render the workflow and manuscript indices, validate the code snapshot and canon, or check the shared contract from a sparse checkout |
| `export_pseudobulk_csv.R` | Export or verify the five declared local pseudobulks as CSV parts under 50 MB; source RDS stays local |
| `build_pseudobulk_input_index.py` | Rebuild the public CSV/JSON input hash index; never includes RDS objects |
| `build_proteomics_inputs.py` | Build the two protein tables under `data/proteomics/` from the facility reports of P3225 and P4562, which are not in the repository |
| `refresh_doc_figures.py check / plan / verify` | Push the seven main-figure and nineteen supplementary PNGs from Dropbox into the manuscript Google Doc (`--figure 2`, `S14`, `all`, `allsupp`, `everything`); refuses an aspect-ratio mismatch. See `REFRESH_DOC_FIGURES.md` |
| `check_doc_figures.py check --doc DOC.json` | Compare the pictures the manuscript Google Doc shows with the figures the repository assembles, reading the Doc's own images and the committed PDFs and nothing else; no Dropbox, no push record. Writes nothing; non-zero exit if anything is stale, missing or unidentified. `calibrate` re-measures its thresholds. See `CHECK_DOC_FIGURES.md` |
| `publish_supp_figure_pngs.py render / check / publish --yes` | Render `full_supp_figures/FigureS<N>.pdf` to the PNGs the Doc uses and report which are stale in Dropbox; uploads only with `--yes` |
| `repository_paths.py` | Shared Python resolver for original paths in immutable provenance |
| `replay_manuscript_results.py --scratch results/runs/NAME` | Recompute manuscript workflows into a parallel subsection layout using saved MOFA models and record execution paths and checksums |

The release selection and prefix relocations are in `scripts/config/analysis_release.json`. The R counterpart is `scripts/config/analysis_release.R`. Exact moves, approved input copies and result inventories are under `docs/provenance/`.

The cleanup changes paths, defaults and documentation, not scientific results. To adopt a future analysis release, first validate it and record its provenance, then intentionally update the release registry and indices. Do not overwrite the approved production files or rewrite frozen manifests to conceal changes.

## Workflow documentation maintenance

`docs/workflow_dependencies.json` is the maintained, code-audited contract. Update it together with the matching workflow plan whenever inputs, producers, execution modes or outputs change. Then run:

```sh
python3 scripts/maintenance/build_workflow_documentation.py
python3 scripts/maintenance/build_workflow_documentation.py --check
python3 scripts/maintenance/build_workflow_documentation.py --check-shared
```

This generates `docs/WORKFLOW_REFERENCE.md`, `docs/analysis_catalog.csv`,
`docs/workflow_dependencies.csv` and `results/current_panels.md` and updates
the `code_snapshot` field in `docs/manuscript_index.json`. The snapshot hashes
maintained source files and each workflow's declared code. Review the curated
index when panel labels, results or handoffs change. The builder verifies
panel and table coverage, workflow and artifact links, and the canon panel
checksums. Availability labels come from the Git index, including the payloads
each CSV transport manifest declares, so a declared path Git does not track
reads as local-only in every checkout and the generated documentation is the
same in a clean clone as in a working checkout full of local caches. GitHub
uses `--check-shared` and checks the generated documentation against its
recorded availability labels.
