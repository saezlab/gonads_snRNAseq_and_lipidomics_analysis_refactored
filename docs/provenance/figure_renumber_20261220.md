# Figure renumber, 20 December 2026: splitting Figure 3

James, 20 December 2026: *"i want to go ahead with the figure 3 split - obvious candidates, then data
driven approach."* The narrative is *we started with the obvious candidates, then we took a more
data-driven approach*, and it supersedes the 17 December decision not to split (that proposal used a
different seam, C|D, inference versus perturbation).

## Why

The lipid enzyme panel arm of the paper has **no main figure**. Its results sit in Figures S10A, S11A-B and
S12A-B, while the data-driven arm — MOFA, the gene-lipid-TF network, the Cyp2c38 perturbations — owns
the whole of Figure 3. The lipid enzyme panel results are the cleaner ones and they are in the
supplement.

## The map

Old Figure 3 splits. Its one panel from that arm, the C22 bioactive-chain panel, starts the new Figure 3;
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

New Figure 3 holds one panel today. It is to grow with the panels that arm has earned and never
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

---

# Second addendum, same day: Figure 3 twice more, and Figure 4 once

Three further requests, all James's, all on 20 December. They are recorded together because they
were applied as **one** reletter rather than three.

## What moved

| from | to | what |
|---|---|---|
| — | **Figure 3B** | Pnpla3 knockout liver lipidome (new; data imported the same day) |
| Figure 3B | Figure 3C | mouse and human sphingolipid sex bias by N-acyl chain length |
| Figure 3C | **Figure S11C** | FCG and wild-type chain axis |
| **Figure 4D** | **Figure 3D** | primary-hepatocyte siRNA design (Illustrator, no PDF) |
| — | **Figure 3E** | Cers6 and Elovl1 knockdown RNA (new) |
| Figure 3D | Figure 3F | enzyme knockdown by N-acyl chain length |
| Figure 3E | Figure 3G | lipid-treatment schematic (Illustrator, no PDF) |
| Figure 3F | Figure 3H | applied-species loading |
| Figure 3G | Figure 3I | genes per applied chain |
| Figure 3H | — | delivery versus response, dropped from the figure |
| Figure 3I | Figure 3J | hallmark enrichment |
| Figure 4E-4K | Figure 4D-4J | each up one letter |

Figures 3 and 4 both run A to J. Figure S11 runs A to C.

## Why

- The chain axis left the main figure because it repeats Figure 3C: *"move current panel C (the one
  with independent wild type validation) to supp, because very similar conceptually to current B"*.
  It went to Figure S11, the acyl-chain decomposition supplement, rather than back to S16.
- The siRNA schematic moved forward because Figure 3's enzyme knockdowns are the paper's first siRNA
  experiment, and the design was being introduced two figures later: *"add RNAi cartoon in front of
  current D"*. **James first said the cartoon was 5D.** It is not: Figure 5D is the Xenium
  zonation-versus-sex scatter and Figure 5's only schematic is 5G, the MALDI/FISH workflow. The only
  siRNA design cartoon in the paper is Figure 4D, and he confirmed that one.
- The dosage panel was added so the chain panel beside it is read against a measured knockdown:
  *"add a little panel showing dosage of Cers6 and Elovl1 as in 4E"*.
- The delivery panel left with the two Cyp2c38-associated lipids it argued from (first addendum's
  decision, *"i want C18:0 Cer, SM out of the figure and saved for later"*); its table keeps all five
  arms and marks the three the figure uses.

## Defects this pass had to repair, over and above the panel files

1. **Figure letter against data letter.** `saved_panels_networks.R` derived the Workflow 07 row label
   from the panel name (`letter <- substring(panel, 2L)`), which worked only while the figure letter
   and the saved table's letter agreed. They no longer do: the Cyp2d9 scatter is panel 4E and its
   saved rows are still `F`. The mapping is now explicit, with the reason beside it. The comment that
   said "do not reintroduce a lookup table" is replaced rather than ignored.
2. **Table S30 publishes the letters.** Its `Figure` and `Panel` columns are the submitted table, not
   an internal id, so every moved row had to change there too, along with `SCHEM` (Figure 3 now has
   two schematics, D and G; Figure 4 has one, G) and a new `PNPLA3KO` cohort with an explicit `XYZ`
   strain, because the April 2025 delivery records neither allele nor background.
3. **`results/figure_panels/README.md` had four dead rows** — `Figure1K` and `FigureS16C-E` — left by
   the earlier moves of the same day. They pointed at files that no longer exist and are deleted here.
   Figure 3A's producer was also wrong (`c22_ceramide_chain_specificity`; it is
   `pnpla3_candidate_panels`).
4. **`panel_manifest.csv` was still in the pre-addendum lettering**, because the first pass of the day
   deliberately deferred it. Patched in place, preserving row order; every row now hashes to the file
   it names.

## Red and blue

James, the same day: *"please in general use blue and red only for male and female ... for other
things, e.g. log FC, find different colour scheme, preferably greyscale."* Figure 3 holds no panel
that encodes sex, so Figure 3 now holds no red and no blue: the 3H colourbar runs white to near-black,
3I's C22 point and the C22 label of S11C are black against grey, 3J's enrichment bars are one grey with
no key, 3F separates its two arms by line type, and the new 3B and 3E are greyscale from the start.
Figure 3A was converted with them: it coloured the direction of an effect, which the axis already
carries, and is now black with the null contrast in light grey. **Not converted, and flagged for
James:** Figure 4D colours two gene names red and blue, and Figures 4E/4F colour their points by the
gonadal bias of the gene they are about. The second of those is arguably sex and defensible; the
first is not. Both are main-figure panels in a figure nothing else asked us to touch, so they are
left for him to decide.

---

# Third addendum, same day: Figure 3 gains a knockout-mouse schematic

James, 20 December 2026, evening: *"pls can you add a new panel 3A, a cartoon for the knockout mouse,
analogous to 4G. then shuffle all the other panels along by one letter. and make the new 3B (current
3A) 91 wide and 150 pt tall."*

## What moved

| from | to | what |
|---|---|---|
| — | **Figure 3A** | Pnpla3 knockout mouse design (Illustrator, no PDF) |
| Figure 3A | Figure 3B | Pnpla3 hepatocyte expression across five comparisons |
| Figure 3B | Figure 3C | Pnpla3 knockout liver lipidome |
| Figure 3C | Figure 3D | mouse and human sphingolipid sex bias by N-acyl chain length |
| Figure 3D | Figure 3E | primary-hepatocyte siRNA design (Illustrator, no PDF) |
| Figure 3E | Figure 3F | Cers6 and Elovl1 knockdown RNA |
| Figure 3F | Figure 3G | enzyme knockdown by N-acyl chain length |
| Figure 3G | Figure 3H | lipid-treatment schematic (Illustrator, no PDF) |
| Figure 3H | Figure 3I | applied-species loading |
| Figure 3I | Figure 3J | genes per applied chain |
| Figure 3J | Figure 3K | hallmark enrichment |

Figure 3 now runs A to K and holds three schematics, A, E and H. No other figure changed.

## Why, and what else changed in the panels

- The knockout block of Figure 4 opens with its design (4G), and Figure 3 opens with a knockout whose
  lipidome is its second result; the schematic gives the reader the same entry point in both. It is
  drawn by James in Illustrator, so it has no PDF and no `panel_manifest` row, as 3E, 3H and 4G do not.
- **3B was redrawn at 91 x 52.9 mm** (150 pt), down from 104 x 56 mm. Its left margin came down from
  30 mm to 21 mm and its x range went out to 1.70 so that the widest p value, 7.5 x 10^-4, stays
  inside the page and the comparison labels stay clear of the tick labels. Nothing it plots changed.
- **3I's axes were flipped**, in the same pass and at James's request (*"flip I axes for consistency
  with J"*): the treatments are now the rows, in the order and on the side they have in 3J, and the
  measured species run along the x axis, which also puts the axis title on x as 3J has it. Its source
  table keeps the row order it had before the flip, so the change shows up in the panel and nowhere
  else.

## What was touched

`pnpla3_candidate_panels.R`, `pnpla3_ko_lipidomics.R`, `c22_ceramide_chain_specificity.R`,
`cohort_panels_plasma.R`, `cohort_panels_assays.R`, `19_manuscript_cohort_panels.R` (panel keys),
`30_table_s30.py` (rows A-K, a new schematic row and `SCHEM`), `docs/manuscript_index.json` (spec
`ABCDEFGHIJK`, ten refs remapped, one entry added) and `panel_manifest.csv` (rows renamed in place,
every row rehashed). The panel PDFs were renamed with `git mv` in descending order; the six whose
content did not change were restored from the index, so only `Figure3B.pdf` and `Figure3I.pdf` carry
new bytes. The Google Doc legend and the Results cross-references are shifted separately, as tracked
suggestions.

## Later the same evening: five panels turned portrait

James, in three messages: *"please rotate B and F so they are longer than they are wide"*, then, asked
which way the content should run, *"with the groups down the left and the gene expression along the
bottom"*, then *"pls do the same for C"* and *"also for I and J pls, tall and narrow"*.

| panel | was | is | how |
|---|---|---|---|
| 3B | 91 × 52.9 mm | **80 × 105 mm** | layout unchanged (comparisons down the left, expression along the bottom); x range out to 1.90 for the widest p value |
| 3C | 62 × 50 mm | **52 × 78 mm** | the two volcanoes stacked instead of side by side; shared axes unchanged |
| 3F | 49.6 × 42 mm | **47 × 62 mm** | rotated: Ctrl and KD are rows, expression along the bottom, the two genes stacked |
| 3I | 62 × 50 mm | **46 × 62 mm** | same matrix; species labels at 45°, which is what lets three of them fit |
| 3J | 49.6 × 30 mm | **46 × 52 mm** | same bars |

3F is the only one that needed new code: `assay_scaled_box()` draws every dosage panel in the paper
(4D, 6E, S14C, S15B, S15D, S16A) and none of those was asked to turn, so the rotated version is drawn
in `assay_csb334_dosage()` itself rather than by adding an orientation switch to the shared helper.
Nothing any of the five panels plots changed, and no source table changed.

## 3B again, an hour later: two comparisons in Figure 4D's format

James: *"i want B to show just gonadal male vs gonadal female, male sham vs gdx and be formatted as in
4D"*, then *"by 4A pvalues i meant the new 3B pvalues"* — *"rotate the pvalues so they are vertical,
then shrink the x axis"*.

3B now draws two of its five comparisons, gonadal sex in the 43 FCG mice and sham against
gonadectomised males in the hormone cohort, as two boxes per facet with the groups on the x axis, the
facet named beneath it and the p value bracketed above, which is Figure 4D's geometry. Each facet is
scaled to its own largest mouse, as 4D scales each gene to its own largest well. The p values are
turned on their side: upright, "p = 7.5 × 10⁻⁴" is wider than the facet it belongs to and would set
the width of the whole panel. 50 × 58 mm, after 80 × 105 mm, 91 × 52.9 mm and 104 × 56 mm the same
day; this supersedes the portrait layout above.

The three comparisons the panel no longer draws — gonadectomy in females, testosterone and estradiol
add-back in gonadectomised males — are **not** dropped from the repository: both
`pnpla3_per_mouse_expression.csv` and `pnpla3_regulation_contrasts.csv` keep all five, with a new
`in_figure` column marking the two drawn. The manuscript's sentence about testosterone and estradiol
rests on Table S10a, which is unchanged. The Figure 3 legend in the Doc still describes five
comparisons and has to be rewritten; that suggestion is queued.

The bracket is drawn in `pnpla3_candidate_panels.R` rather than by `msp_box_bracket()`, which cannot
turn its label and still draws every other boxed panel in the paper.

# Fourth addendum: a fourth panel for the middle row, and Figure 3 A–L

James: *"i need a 4th panel for the middle row of fig 3"*, and, asked what it should show, chose the
in vivo sex bias of the two enzymes.

**New Figure 3E.** *Cers6* and *Elovl1* hepatocyte expression in the 43 FCG mice, gonadal female
against gonadal male, one point per mouse, in Figure 4D's geometry and Figure 3B's style (p values on
their side, each gene scaled to its own largest mouse). It is the premise of the row it opens — the
enzyme at each end of the N-acyl chain axis carries the sex bias of the end it makes — and until now
that premise was only in the text and Table S3: *Cers6* logFC −0.97, p = 3.9 × 10⁻¹²; *Elovl1* +0.72,
p = 2.2 × 10⁻⁶, both on the gonadal contrast and both null on chromosomal sex. Nothing is refitted;
the p values come from `ttop_full_long.csv`, the fit behind Table S3, as 3B's gonadal p value does.
Boxes are red and blue because the x axis is the sex of the animal; the gene name under each pair is
coloured by that gene's own direction, as in 3H. Source data:
`chain_specificity/tables/enzyme_sex_bias_per_mouse.csv` and `..._contrasts.csv`.

It is drawn by `pnpla3_candidate_panels.R`, which already reads the FCG pseudobulk object; that
object is now read once for all three genes rather than once per gene.

**Everything from E on moved up one letter**, so Figure 3 runs A–L with three schematics, A, F and I:

| was | is | what |
|---|---|---|
| — | **3E** | *Cers6* and *Elovl1* sex bias in vivo (new) |
| 3E | 3F | siRNA design (Illustrator) |
| 3F | 3G | knockdown efficiency |
| 3G | 3H | knockdown effect by chain length |
| 3H | 3I | lipid-treatment schematic (Illustrator) |
| 3I | 3J | applied-species loading |
| 3J | 3K | genes per applied chain |
| 3K | 3L | hallmark enrichment |

Checks: `panel_manifest.csv` 154 rows, every row hashing to its file; Workflow 30 builds with 172
panel rows (one more than before), discrepancies 12 and 19 XYZ rows unchanged; repository
verification passed with 1,051 files and no byte mismatch; the saved-panel and workflow-documentation
tests pass.
