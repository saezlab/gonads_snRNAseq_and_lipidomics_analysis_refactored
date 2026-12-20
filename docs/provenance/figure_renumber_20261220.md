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
