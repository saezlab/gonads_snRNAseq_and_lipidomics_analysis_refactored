# Resume note — 27 December 2026, evening

Read this first when picking the revision work back up. Written at the close of the
session that restructured Figures 2, 3, 6 and 7.

## Where the tree is

- Branch `james/revision-20261223`, HEAD below; **nothing has been pushed** — James does
  the push himself and has asked to be reminded.
- Working tree clean apart from this note.
- `python3 -m unittest discover -s tests` → **74 tests OK**.
- `scripts/maintenance/verify_repository_organization.py` → exit 0, `"passed": true`,
  978 files hashed, 0 byte mismatches.
- `scripts/reports/assemble_main_figures.py` → 7 main figures from 71 panels and 4
  connector pages, every panel at 100%; the only overlap is the deliberate 6C/6B one.

## Where the manuscript Doc is

- `scripts/maintenance/check_doc_figures.py check` → **all 33 images match the repository's
  assembled PDFs**, and every image looks like the figure its legend names.
- `scripts/maintenance/refresh_doc_figures.py check --doc <read>` → all seven main figures
  CURRENT; the push record was re-recorded for Figures 2, 3, 6 and 7, which had drifted
  out of step with the Doc's object ids.
- Pending tracked suggestions, not yet accepted: the Figure 3 renumbering batch, the
  Figure 6 I/J renumbering, Figure 7G's new column sentence, the Figure 2I and 2J
  legends, and Figure S9A's corrected cross-reference.

## What changed in the figures

Figures 2, 3, 6 and 7 were all restructured. The detail, item by item with its commit,
is in `misc/status/FIGURE_CHANGES.md` outside this repository, under "Done".

## Open points

Carried in `misc/status/FIGURE_CHANGES.md` under "Open questions" and "Repo hygiene".
The two that matter most before a push:

1. **Tracked files quote James by name and date** in `measured_from` notes and in script
   comments. The repository is released without working notes, so these need a sweep.
2. **`refresh_manuscript_catalog.py` cannot run** — it requires a verified replay
   directory holding `artifacts.csv`, and none exists under `results/runs`. The two
   panel-shelf rows it would have written (Figure3F, FigureS11B) were added by hand to
   `results/figure_panels/README.md`, which unblocked `build_analysis_index.py` and
   `build_workflow_documentation.py`.
