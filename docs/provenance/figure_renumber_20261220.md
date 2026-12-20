# Figure renumber, 20 December 2026: splitting Figure 3

James, 20 December 2026: *"i want to go ahead with the figure 3 split - obvious candidates, then data
driven approach."* The narrative is *we started with the obvious candidates, then we took a more
data-driven approach*, and it supersedes the 17 December decision not to split (that proposal used a
different seam, C|D, inference versus perturbation).

## Why

The a priori arm of the paper has **no main figure**. Its results sit in Figures S10A, S11A-B and
S12A-B, while the data-driven arm — MOFA, the gene-lipid-TF network, the Cyp2c38 perturbations — owns
the whole of Figure 3. The hypothesis-driven results are the cleaner ones and they are in the
supplement.

## The map

Old Figure 3 splits. Its one a priori panel, the C22 bioactive-chain panel, starts the new Figure 3;
everything else becomes Figure 4. Old Figures 4, 5 and 6 each shift up by one.

| old | new | what |
|---|---|---|
| Figure 3G | **Figure 3A** | The sex-biased N-acyl chain is the bioactive chain (C22) |
| Figure 3A | Figure 4A | MOFA variance explained and gonadal enrichment |
| Figure 3B | Figure 4B | Species-level hepatocyte gene-lipid-TF network |
| Figure 3C | Figure 4C | Cytochrome P450 network excerpt |
| Figure 3D | Figure 4D | Primary hepatocyte siRNA experiment design (Illustrator, no PDF) |
| Figure 3E | Figure 4E | Cyp2c38 knockdown RNA expression |
| Figure 3F | Figure 4F | Cyp2c38 in vitro lipid concordance |
| Figure 3H | Figure 4G | Cyp2c38 heterozygous knockout study design (Illustrator, no PDF) |
| Figure 3I | Figure 4H | CYP2C38 abundance by KO proteomics |
| Figure 3J | Figure 4I | Female Cyp2c38 in vivo lipid concordance |
| Figure 3K | Figure 4J | Male Cyp2c38 in vivo lipid concordance |
| Figure 4A-J | **Figure 5A-J** | zonation, unchanged within the figure |
| Figure 5A-H | **Figure 6A-H** | sex-polarised zonation networks, unchanged within the figure |
| Figure 6A-K | **Figure 7A-K** | standard versus Western diet, unchanged within the figure |

New Figure 3 holds one panel today. It is to grow with the panels the a priori arm has earned and never
had: the Elovl1/Cers6 two-ended chain test (Task 24) and Pnpla3 (Task 27). The supplementary figures
**are not touched**: S10, S11 and S12 keep their panels, and the new main panels are drawn fresh rather
than moved, because emptying S11 and S12 would force a second renumber of S13-S25 on top of this one.

## What was changed mechanically, and what was not

Only **unambiguous panel identifiers** were rewritten automatically: the tokens `Figure<N><Letter>` and
`Fig<N><Letter>` for N in 3-6. Bare `Figure 3`, `Fig 5` and similar were **left for review**, because the
repository also cites other people's figures and a blind replace would corrupt them. Known external
references that must never be renumbered:

- `scripts/reports/digitize_soares_figure5.py` and `scripts/reports/cohort_panels_mouse.R` — "Soares
  Figure 5", the digitised published artwork, including the file name itself.
- `scripts/core/beyene_plasma_lipidomics.R` — the Beyene workbook sheet named "Fig 6".
- `scripts/workflows/30_table_s30.py` — "Soares et al. 2017 (digitised Fig 5)" in the PUBMOUSE source
  description.

## Blast radius, measured before starting

171 files carry a Figure 3-6 token; about 1,850 token occurrences in all. By form: `Figure3` 18,
`Figure4` 80, `Figure5` 83, `Figure6` 138, `Fig3` 77, `Fig4` 38, `Fig5` 118, `Fig6` 131, and the bare
spaced forms `Figure 3` 332, `Figure 4` 262, `Figure 5` 263, `Figure 6` 319.

In the manuscript Google Doc: Figure 3\* 28 mentions, Figure 4\* 28, Figure 5\* 25, Figure 6\* 19.

## Dropbox

`scripts/transfer_jobs/push_panels_dropbox.sh` never deletes, so every renamed panel leaves a stale twin
in the flat folder the Illustrator files link to. After this renumber James must relink; the old
`Figure3G.pdf`, `Figure4*.pdf`, `Figure5*.pdf` and `Figure6*.pdf` files stay there until he removes them
by hand.

---

# Addendum, same day: the Figure 4 middle row, and what the renumber missed

James, a few hours later: *"figure 3 is now Figure 4, can we please go back to the previous middle row
with Cyp2d9 still included"*. This undoes the **Cyp2d9 half** of commit `d4553ec` (James, 18 December,
"Reorganise Figure 3 around the C22 ceramide result"), which had moved the Cyp2d9 knockdown out of the
main figure. The C22 panel is **not** moved back: it stays where this renumber put it, Figure 3A.

## The corrected map for Figure 4

| 18-20 Dec | from 20 Dec | what |
|---|---|---|
| Figure 4E | Figure 4E | knockdown RNA, **both genes again** (was Cyp2c38 only) |
| Figure S14E | **Figure 4F** | Cyp2d9 in vitro lipid concordance |
| Figure 4F | Figure 4G | Cyp2c38 in vitro lipid concordance |
| Figure 4G | Figure 4H | Cyp2c38 heterozygous knockout study design (Illustrator, no PDF) |
| Figure 4H | Figure 4I | CYP2C38 abundance by KO proteomics |
| Figure 4I | Figure 4J | Female Cyp2c38 in vivo lipid concordance |
| Figure 4J | Figure 4K | Male Cyp2c38 in vivo lipid concordance |
| Figure S14D | — | Cyp2d9 knockdown RNA, folded back into 4E |

Figure 4 is ABCDEFGHIJK again, as old Figure 3 was before 18 December; Figure S14 is ABC.

**Reproduction.** `render_saved_manuscript_panels.R` rebuilds 4F, 4G, 4J and 4K byte-identically to the
renamed files (ignoring `/CreationDate`), and Workflow 19 rebuilds the two-gene 4E byte-identically to
the Figure 3E that stood before `d4553ec`. So the restored row is the original row, not a lookalike.

## Defects this exposed in the renumber itself

The 20 December pass rewrote `Figure<N><Letter>` and `Fig<N><Letter>` tokens and quoted bare `"NX"`
ids. Four things fell outside those forms and were left wrong in `b2bc34b`; all are fixed here.

1. **Backtick-quoted ids in R.** `switch()` arms and named vectors written as `` `4C` = ... `` were
   never seen. Three live routers were stale, so the panels they serve could not render at all:
   - `saved_panels_zonation.R::msp_zonation` — `4C/5A/5B/5C/5D` → `5C/6A/6B/6C/6D`. Four panels fell
     through the switch and returned NULL; `5C` reached the wrong branch and drew the wrong panel.
   - `saved_panels_networks.R` — `edge_width <- c(`3B` = .08, `3C` = .26, ...)[[panel]]`, which raised
     a subscript error for Figures 4B and 4C.
   - `cohort_panels_cf453.R` — `6B/6C/6E` → `7B/7C/7E`, against a Workflow 19 set already asking for 7.
   `cohort_panels_human.R` keeps `2I/2J/2K`: Figure 2 is unchanged by the split.
2. **`tests/`** was not in the file set at all. Every main-figure id in
   `test_saved_manuscript_panels.R` was stale, and its panel count still said 46 after Figure S1I.
3. **`results/figure_panels/README.md`** was not in the file set either, so all 33 of its main-figure
   rows pointed at files the rename had moved. Renumbered here from the map above; its nine missing
   rows (6G, 6H, S8E, S18B, S25A-E) are a separate, older gap that the next replay fills.
4. **`scripts/workflows/30_table_s30.py`** carries the figure and panel letter in two fields. Only the
   trailing `FigNX` ref was rewritten, so the table still **published** the old numbers in its "Figure"
   and "Panel" columns. All 41 stale pairs are now derived from the ref, with `SCHEM`, `SPECIAL` and
   the free-text discrepancy rows following.

`scripts/figures/` is deliberately **excluded**: that tree is archival and keeps pre-16-December
numbering, as its README says. The renumber had rewritten four panel codes inside `figure_3.R` while
leaving the `fcgl_save("Fig3E_...")` names around them untouched; those four are reverted.

## Three unrelated defects found while verifying, and fixed

- `panel_manifest.csv` had no row for **FigS1I** (added earlier the same day), which stopped the
  supplementary proof assembler outright; and it carried stale hashes for 1J, 1K and S3A, whose PDFs
  changed in `b96d87d`.
- `results/figure_panels/README.md` still listed **Figure1L**, dropped in the Figure 1 relettering.
- **Figure S25A-E** claimed `producer: saved_manuscript_panels` in the manuscript index, but they are
  drawn by `scripts/figures/figure_s25.R` and were never in `saved_panel_groups`; the mismatch failed
  `test_saved_manuscript_panels.R`. Set to their own workflow, `00d`. They also had no Table S30 rows,
  which stopped Workflow 30 from building at all.
