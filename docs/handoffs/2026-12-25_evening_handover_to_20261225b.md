# Handover, 25 December 2026, evening — from fcgl-20261225a to the next session

Branch `james/revision-20261223`, pushed to `98e63909`. The working tree is clean and
all nine baseline checks pass. Read this file first, then
`2026-12-25_evening_resume.md` for anything older.

## Closed since this note was written

- **Figure 4 and Figure 6 crop** — fixed and confirmed by James, `ef2a423a`. Detail below.
- **Figure 4I and 4J frame thickness** — fixed, `9eaec9c6`. The frame was 0.3 pt, which is
  1.25 pixels at 300 dpi, so each side rounded on its own and two sides printed double. Every
  side is now snapped to the assembled page's pixel grid with a 2 px stroke. **The panels have
  not been re-rendered** — the script reads the MALDI raw data — so `Figure4I.pdf` and
  `Figure4J.pdf` still carry the uneven frame and must be rebuilt before the figure is exported.
- **CF453 diet duration** — corrected to eight months throughout, `c0c66598`. James: "we did 8".
  The protocol agrees: start at 7–8 weeks of age, necropsy on day 252, so 36 weeks of diet and
  43–44 weeks of age. The repo's 32 weeks, and the "38 weeks old" derived from it, were both
  wrong. **Anything computed from 38 weeks is stale**, including today's four-arm comparison,
  which called CF459 4.6 weeks younger where the protocol makes it 9.9.
- **A second session (`j083d-22`) was opened and closed** during this work, and the two sessions
  interfered in the same clone. Its only change, the 4I/4J frame, was adopted and committed here.
  Nothing of its work is outstanding. **One session at a time on this clone.**

## Still open on Figure 4

Panel C should move right so its right edge lines up with F's. Measured: Fig4C page
224.000 × 229.000 pt, ink bbox `1 2 214 228`, placed at left 372.0199, so its ink right edge is
586.02; Fig4F page 168.200 × 166.100, ink bbox `2 0 168 164`, placed at left 422.6, so its ink
right edge is 590.6. C needs about +4.6 pt. The declared rectangles already overlap the other
way, so move the ink, not the slot.

## One thing regenerating Table S30 would break

`30_table_s30.py` rewrites Figure 1B's input as `data/metabolomics/Lipid_data_file_JPC_cleaned.csv`
where the tracked table names the current `data/lipidomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`.
The duration fix was applied as a text edit for that reason. Settle which path is right before
anyone regenerates that table wholesale.

## The crop is fixed — read this so it is not re-broken

James reported three times that Figures 4 and 6 were cropped at the top and bottom.
It was a document problem, not a figure problem, and it is now closed (`ef2a423a`).

`refresh_doc_figures.py` pushes with `imageReplaceMethod: "CENTER_CROP"`, which fills
the frame already in the Doc and takes the difference out of the edges whenever the PNG
is a different shape. Four frames matched their figure and were never cropped. Figure 4's
frame was 558.00 pt where its PNG (2408 x 2984) wants 559.22; Figure 6's was 584.39 where
its 2489 x 3228 wants 585.27. That is about three pixels of a 2,984 pixel render, which is
enough to shave a 12 pt panel letter and take an edge off a thin rectangle.

`replaceImage` cannot resize a frame, so the two images were deleted and re-inserted at
the height their own proportions ask for, at the same indices and with the same 9 pt
margins as the other four. All six now report no crop and all six match Dropbox. The new
object ids (`kix.xaft6ha03l91` for Figure 4, `kix.yof8u7fskp53` for Figure 6) and the
corrected heights are in `docs/doc_main_figure_images.json`.

**It will come back** if a future figure changes shape and is pushed with `replaceImage`.
Worth doing: make `plan` refuse to emit a `replaceImage` when the PNG and frame aspects
differ by more than a pixel, and have it print the height the frame should be instead.

## What landed today in this session

Pushed `c43a387e..98e63909`:

- `9e68d29d` The cohort root is `misc/data`, and the sorted-ploidy objects live there too.
  `scripts/figures/fcgl_paths.R` had already resolved `FCGL_ROOT` to
  `fcgl_paper/misc/data`; the workflow scripts `00b`–`00g` still said `fcgl_paper`, and
  had done since the 12 December reorganisation. They now agree. `ploidy_sci` moved from
  the top level of `fcgl_paper` into `misc/data/` with every other cohort.
- `9ea6143e` The correlation axis of the knockdown scatters names the FCG cohort.
  3G, 3K, 3L, S14E and 5F now say "FCG correlation (Pearson coefficient)" where they said
  "in vivo association". James's reason: on 3K and 3L the y axis is also in vivo (the
  hetKO livers), so the old wording read as though both axes came from the knockdown mice.
- `98e63909` Figures 3, 5 and 6 pushed into the manuscript Doc and verified.

Earlier in the session, before this handover: the eleven register close-out commits, the
six deduplication commits, and Figure 3J drawing its three undetected animals as open
circles at zero.

## Agents still running or just finished

Six reported today and their folders hold the detail. Three are still live:

- `misc/rxra_pa_panel_20261225/` — drafting a new Figure 3 panel. James asked for it after
  I pointed out that the Rxra→Pld1 link he wanted to showcase is the one edge the
  knockdown explicitly failed to support (`FigureS15B_edges.csv` has it as
  `style = "unsupported"`, Rxra arm *Pld1* +0.121, FDR 0.200). What is supported is the
  step past it: both phosphatidic acid species fall specifically in the Rxra arm,
  PA(16:0_18:2) −0.90 (FDR 2.4 × 10⁻⁶) and PA(18:1_18:2) −0.76 (7.3 × 10⁻⁵), both
  `as_predicted_and_specific`. The panel is to show the working output and the broken
  intermediate in one frame.
- `misc/cf453_zonal_coupling_20261225/` — building the CF453 zonal gene–lipid analysis the
  way Figure 5 does it for FCG, then comparing. James: "do what we did in figure 5 for
  FCG... gene-lipid associations, then networks". Briefed that **every cross-cohort
  comparison must be within sex**, because today's work showed the 23% whole-liver edge
  overlap is a pooled-sex artefact (within-sex permutation fold 1.01, p = 0.39).
- `james_misc/scratch/prededup_sweep_20261225/` — James: "there should be no pre-dedup left
  in the paper". Sweeping both Docs for any number that still comes from the 1,254-feature
  matrix rather than the 1,069-feature one.

Also live: the script self-containment audit and the Figure 6 typography pass.

## Decisions waiting on James, carried forward

1. **CF453 diet duration is settled but not yet written down.** The repo says 32 weeks, the
   protocol workbook's schedule says 36, and James said today: "we did 8" — eight months of
   Western diet, which is about 35 weeks and matches the protocol, not the repo. The repo's
   32 weeks is wrong and it feeds Table S30 and `data/cohorts/cf453/README.md` and
   `scripts/workflows/30_table_s30.py`. Nobody has changed it yet. Do that early.
2. **Figure 6J** — of the 108 cells computed, none has a bootstrap interval excluding zero,
   and the shading correlates +0.52 with each cell's own interval width. The audit's
   recommendation is to cut it, not shrink it. James has not answered.
3. **Figure 6K** — the two female arms are *below* chance (7 vs 9.9 and 7 vs 12.1). The
   Results sentence claiming an excess needs the narrower wording already drafted in
   `misc/fig6_text_20261225/results.md`.
4. **The Figure 6 legend and three Results sentences** are rewritten and ready in
   `misc/fig6_text_20261225/` and have not been put in the Doc.
5. **Which Figure 6 panels move to the supplement.** James: "i feel a bit like the first
   several [panels within figure 6] are better suited to the supp".
6. **CF459** — every animal including the controls had tamoxifen. The agent's verdict is to
   leave the cohort out of 6G entirely; James said "proceed for now".
7. **Human rho.** The repo gives 0.156 and Figures 2J–K print 0.16; neither 0.2206 nor
   0.1735 appears anywhere in the repo. Something I said earlier was wrong and the Doc may
   need checking.
8. **`cadc3ae3`**, the slot-size redraw of 1J, 2I, 2J and 5G, is still only in
   `misc/panel_rescale_20261225/repo`. It conflicts in `docs/manuscript_index.json` and in
   the assembled `Figure5.pdf` (both of which this session also touched); resolve by taking
   the panel changes and re-running `assemble_main_figures.py`,
   `build_workflow_documentation.py` and `build_analysis_index.py`.
9. **CF459 `wd_sci/`, 894 MB, exists only in the oldest filesystem snapshot**, which is next
   to rotate, and holds the only record of the five Utx genotype groups. One `cp -a` into
   `misc/data/wd_sci` saves it. Offered, not yet approved.

## Environment traps, so nobody loses an hour to them again

- `scripts/maintenance/build_workflow_documentation.py` needs Python 3.13+ (`glob.translate`).
  Use `python3` (3.15.2). It crashes with `AttributeError` under the 3.11 `if-pipeline` env.
- `scripts/reports/assemble_main_figures.py` needs `pypdf`, which **only**
  `~/miniforge3/envs/if-pipeline/bin/python` has. The opposite requirement to the above.
- R: `R_LIBS=/home/j083d/R/x86_64-pc-linux-gnu-library/4.4-clean:$PWD/.local/R-library
  /software/R/4.4.3-GCCcore-14.1.0/bin/Rscript <script>`.
- `render_saved_manuscript_panels.R` refuses an output directory that already exists. Render
  to a fresh one and copy the panels into `results/figure_panels/`, then rehash
  `panel_manifest.csv` with the raw `sha256sum` of the PDF bytes.
- `audit_github_readiness.py --strict` takes longer than two minutes. A 120 s timeout makes
  it look like a failure; it returns `ready=True`.
- `results/current_panels.md` is a build product. Panel prose lives in
  `docs/manuscript_index.json`.

## Standing rules that bit this session

- Nothing in `/tmp` or any shared space, including the session scratchpad there. Work in the
  project folder or `james_misc/scratch/<task>/`, and set `TMPDIR` into it.
- `fcgl_paper` now holds **only** the repo clone and `misc`, and James wants it kept that
  way. `misc/status/status.py` is a hook command in `~/.claude/settings.json` and reads
  `TASKS.md` from its own directory — the two must stay side by side.
- Doc figure pushes are direct edits; all prose is a tracked suggestion.
- Keeping the Doc's figures current is the standing top priority and is done without asking.
