# `variance_explained_pheatmap.pdf` has been a PDF with no page since it entered the repository

- **Found:** 2026-12-23, auditing the committed figures before the revision push. The file's
  size was implausible for a 10 x 6 annotated heatmap, and `pdfinfo` refused it with
  `Syntax Error: Invalid page count 0`.
- **Fixed in:** `de63f2d` fixed the producer on 23 December 2026 and said in its own message
  that "the tracked PDF still needs re-rendering"; this branch does that re-render and
  promotes it.
- **Present on `main`:** yes, since `4f1e469` (5 December 2025). `main` still carries the
  zero-page file.

## What was wrong

`results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/factor_analysis/variance_explained_pheatmap.pdf`
was a structurally valid PDF containing nothing:

```
3 0 obj
<< /Type /Pages /Kids [ ] /Count 0 /MediaBox [0 0 576 432] >>
```

`/Count 0`, an empty `/Kids`, no `/Type /Page` object, no `/Contents` stream and `/Font <<>>`.
The page tree, the colour space and the 8 x 6 inch media box are all there — only the drawing
is missing. A viewer opens it and shows nothing.

The cause is in `scripts/workflows/04_mofa_integration.R`, section 5b. `ComplexHeatmap` is
attached four lines above the call (it is needed for the combined figure further down) and
masks `pheatmap()` with its own version, which returns a `HeatmapList` and draws only when
that object is printed. At the top level of a script the return value is discarded, so between
`pdf(...)` and `dev.off()` nothing was ever drawn. `de63f2d` qualified the call as
`pheatmap::pheatmap()`, as the two blocks below it already were.

## Since when

Every tracked version of this file has had `/Count 0`:

| commit | date | bytes | pages |
| --- | --- | --- | --- |
| `4f1e469` | 2025-12-05 | 3,448 | 0 |
| `7eb9f9a` | 2026-11-20 | 3,448 | 0 |
| `e64194c` | 2026-12-20 | 3,448 | 0 |
| `5ba65db` | 2026-12-22 | 3,611 | 0 |
| `cefe8b3` | 2026-12-22 | 3,611 | 0 |

It was empty on the day it was first committed, stayed empty through the 20 November 2026
layout freeze, and was re-rendered empty on 22 December by the deduplicated-panel re-run — the
bytes changed because the embedded `/CreationDate` and the new R² values changed, but the
device still wrote no page.

## What is affected and what is not

**No published number, panel or claim depends on this file.** The MOFA variance panel in the
manuscript is Figure 3A (`Fig3A_MOFA_variance_explained_gonad_enrichment.pdf`), drawn by
`scripts/figures/figure_3.R`, which reads the R² matrix straight out of the model:

```r
r2 <- h5read(model_file, "variance_explained/r2_per_factor/single_group")
```

`docs/manuscript_index.json` lists Figure 3A's sources as `mofa_res_12factor.hdf5` and
`factor_enrichment_gonadal.RData`. This PDF is listed nowhere in `manuscript_index.json` or in
`results/figure_panels/panel_manifest.csv`. The two sibling figures in the same folder —
`mofa_variance_explained_with_gonadal_enrichment.pdf` (7,551 bytes, 1 page; the combined
figure the refactoring notes call "the main figure for paper") and
`gonadal_enrichment_pheatmap.pdf` (5,449 bytes, 1 page) — were never affected. Workflow 04
draws all three from the same in-memory `r2_per_factor` matrix; only this one call was masked.

**An empty PDF cannot have been looked at.** Whatever the figure was for, nobody has seen it in
the year it has been in the repository, so no reading of the results, no
interpretation and no sentence can rest on it. There is nothing downstream to re-check. The
point worth recording is the converse: a tracked output sat in a release folder for a year,
survived a layout freeze and three whole-repository re-runs, and was promoted again on
22 December without anyone opening it. Its absence from the manuscript index is the reason it
was never missed, and also the reason nothing caught it.

## The fix and how it was checked

1. `scripts/runners/mofa_varheatmap_rerender_20261223.R` re-renders the figure into a run
   directory given on the command line. It does not hold a copy of the plotting code: Workflow
   04 cannot be pointed at another output directory, and running it in place would rewrite the
   rest of the 03_* release, so the runner evaluates the workflow's own lines 522-559 with only
   the hard-coded output path redirected. The `ComplexHeatmap` attach that caused the bug is
   inside the evaluated range, so a return of the masking would again produce an empty PDF here
   rather than passing silently; the runner fails if the result has no `/Count`, no
   `/Type /Page` and no `/Contents`.
2. Re-rendered from `mofa_res_12factor.hdf5` into `results/runs/mofa_varheatmap_20261223/`:
   6,028 bytes, `/Count 1`, one `/Type /Page`, one `/Contents`. `pdftotext` returns all sixty
   cells, the ten factor labels, the six view labels and the "Variance" legend.
3. The numbers agree with the published composite to the precision each one displays — Factor 1
   reads 8.94, 1.08, 3.10, 0.83, 0.38, 30.11 against the composite's 8.9, 1.1, 3.1, 0.8, 0.4,
   30.1 — which is the check that the figure now shows what the paper shows.
4. Promoted with `scripts/runners/promote_run_20261222.py`, which reported one file copied and
   left the folder's other three alone.
5. `docs/provenance/result_layout_20261120.csv` records the new `bytes` (3,611 -> 6,028) and
   `sha256` (`2e262d41...` -> `4ec25e73...`) and appends the reason to the `role` note, which is
   what that ledger's other re-run rows do.
6. `verify_repository_organization.py` and `audit_github_readiness.py --strict` both exit 0.

R's `pdf()` embeds a creation timestamp, so the hash is not reproducible across runs; the byte
count is. An independent re-render on 23 December also produced 6,028 bytes.

## Deliberately not changed

`prior_sha256` (`3d7fff11...`) and `prior_path` in the frozen ledger row still record the
3,448-byte empty PDF as it stood at the 20 November 2026 freeze. That is a true observation —
the file genuinely was empty then — and rewriting it would hide exactly the fact this note
exists to record. The archived pre-promotion copy under
`results/legacy/pre_reorganization_baseline/`, which the verifier checks against that hash, is
not in this checkout and is also left alone.

## Still open

Nothing outside the repository: nothing was ever published from this file.

Two branches still carry a zero-page copy and will take the fix only when this branch merges:
`main` (3,448 bytes, `4f1e469`) and `james/b6-38wk-lipids` (3,611 bytes, `cefe8b3`). If either
is released before the merge, it needs the same re-render.

The wider question is not answered here: this file was caught because someone looked at its
size, not because anything checked it. No validator in the repository opens a committed PDF, so
a figure that renders blank, or renders the wrong thing, passes every check as long as its
bytes match the ledger. A page-count assertion over the tracked PDFs would have caught this in
December 2025.
