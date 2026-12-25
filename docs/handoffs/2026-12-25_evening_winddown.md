# Resume note — 25 December 2026, evening

James stopped for a break after the figure chain was rebuilt. The branch
`james/revision-20261223` is **pushed** (`3d3bd567`); everything below is state, not
work in flight.

## Green

- Nine baseline checks pass, 47 unit tests pass, the tree is clean and nothing is untracked.
- The repo-check run of 25 December is closed: `james_misc/repo_check/runs/20261225/REPORT.md`,
  `KNOWN.md` and `HISTORY.tsv` are written and the 17 GB of clones are deleted.
- All 32 figures are current end to end: repo PDF → Dropbox PNG → manuscript Google Doc,
  verified against a fresh read of the Doc.

## What James has to decide

1. **Figure 1J.** He asked for two things on 25 December and neither is done:
   move it a little to the right (row 12 of `results/figure_panels/main_figure_layout.csv`,
   `left_pt` 144.4583), and make the mouse tinting reflect the whole Figure 1D dataset rather
   than the shown subset. `results/current_panels.md` already claims the second is the case —
   confirm in `scripts/reports/cohort_panels_plasma.R` (tint logic around lines 238-307, class
   enrichment read at line 486) before changing anything or telling him it is already so.
2. **Figure 3J**: whether to show the three non-detected male hetKO animals. The suggestion on
   the table is a labelled "not detected" lane below zero rather than points at zero.
   `assay_ko_proteomics_panel()` in `scripts/reports/cohort_panels_assay_reference.R`.
3. **The five panels placed off 100%** (1J 99.7%, 2I 104.2%, 2J 102.4%, 3F 94.9%, 5G 96.4%):
   redraw each script at its slot size — 283.19 x 208.40, 126.05 x 182.30, 116.75 x 179.23,
   92.97 x 112.89, 327.82 x 179.34 pt — or leave the artwork to scale them.
4. **COSMOS**: the deduplicated fit (two PAs, matching Figure S15B) or the published fit (three).
5. **Co-corresponding authorship**, and whether *Writing - review & editing* should name more
   than the ten people it now lists.
6. The six items in `KNOWN.md` dated 25 December.

## The figure chain as it now stands

`…/resubmission/Figures` holds four subfolders and nothing else: `illustrator_ai/`,
`script_png/`, `illustrator_png/`, `supp_png/`. Deleting the old `panels/` folder broke every
placed link inside the six `.ai` files, and moving the `.ai` files may have changed those paths
again — so the artwork no longer updates itself. It is still the reference for the five panels
hand-drawn in it (2G, 3D, 4E, 4F, 6D), and `aicheck.py` reports Figure 3F and Figure 4J as
stale links, which matters only if James opens Illustrator again.
