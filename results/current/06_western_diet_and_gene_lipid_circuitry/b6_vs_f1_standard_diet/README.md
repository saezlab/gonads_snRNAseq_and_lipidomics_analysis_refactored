# Standard-diet sex bias in pure C57BL/6J against the F1 cohort (Figures S19A and S19B)

Written by [`scripts/reports/b6_vs_f1_standard_diet_sex_bias.R`](../../../../scripts/reports/b6_vs_f1_standard_diet_sex_bias.R),
whose header holds the method, the test and the limits in full, and drawn by
[`scripts/reports/b6_vs_f1_standard_diet_panels.R`](../../../../scripts/reports/b6_vs_f1_standard_diet_panels.R).
Both are run, in that order, by **Workflow 51**
([plan](../../../../docs/workflow_plans/51_b6_vs_f1_standard_diet.md)), which is what Figures S19A
and S19B name as their producer. The inputs are the Workflow 49 lipid tables and the Workflow 50
crosswalk, read directly.

Run on 22 December 2026, reproduced byte-for-byte on 23 December 2026 on the merged branch, and
re-run on 24 December 2026 after Workflow 49 stopped merging BMP into the PG of the same formula.
That re-run adds one B6 lipid and moves one
shared BMP from disagreeing to agreeing; every number below is the 24 December run, reproduced
table-for-table by Workflow 51 on 27 December 2026 when the panels were drawn:

```sh
Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --output=FRESH_DIR
```

## What the comparison is

Figure 7 rests on a 38-week-old **F1 hybrid** cohort (CF453) kept on standard or Western diet. A
reviewer can answer that its standard-diet sex differences are an artefact of the F1 background or
of the age rather than of sex. CSB343 is an independent 38-week-old **pure C57BL/6J** liver
lipidome (Janvier Labs), measured in its own batch, standard diet only. This folder asks whether the lipids that
differ by sex on CF453 standard diet differ in the same direction there.

**Design.** 6 female and 6 male B6 mice on standard diet (CSB343, `F_SD` and `M_SD`), against 7
female and 7 male F1 mice on each of standard and Western diet (CF453, 28 mice). 1,492 B6 and 1,015
CF453 lipids pass the QC-CV ≤ 30 % cut; 812 are measured in both, of which 667 are
retention-time-confirmed against the FCG panel in both cohorts (`tables/cohorts.csv`).

**Test.** Agreement is tested by relabelling the sex of the twelve B6 mice. With six per sex the
sex effect is a difference of group means, so all choose(12, 6) = 924 relabellings are enumerated
exactly; the p value is the share whose agreement count reaches the observed one. A binomial test
is not used and must not be quoted: lipids are strongly correlated with one another, so its
independence assumption fails and it returns a p value far too small.

## Which table holds which number

| File | Content |
| --- | --- |
| `tables/cohorts.csv` | The two cohorts side by side: mice, lipids passing QC, lipids dropped, 812 shared and 667 RT-confirmed in both |
| `tables/agreement.csv` | The headline. Of the **310** lipids sex-biased on CF453 standard diet (BH q ≤ 0.05), **222 (71.61 %)** go the same way in B6, permutation **p = 0.131** over 924 relabellings. Split by the sex favoured: male-biased 125 of 148 (84.46 %, p = 0.093), female-biased 97 of 162 (59.88 %, p = 0.290). Over every shared lipid: 474 of 812 (58.37 %, p = 0.166) |
| `tables/agreement_rt.csv` | The same question over the RT-confirmed subset only: 191 of 264 (72.35 %, p = 0.127), and 394 of 667 (59.07 %, p = 0.147) over all shared. A name match alone can pair two different compounds; this is the conservative read |
| `tables/opposite.csv` | The **88** CF453 sex-biased lipids that go the other way in B6, one row each, 32 of them significant in B6 as well. Listed so the disagreements can be read rather than summarised away |
| `tables/opposite_classes.csv` | Those 88 counted by lipid class (25 classes) against the class's share of the tested set: 28.39 % opposite overall, 10.32 % opposite and B6-significant |
| `tables/gap.csv` | The Figure 7F quantity — half the gap between the FCG male-biased and FCG female-biased lipids (389 of them in the shared set) — averaged over the mice of each cohort and arm |
| `tables/gap_sex.csv` | The sex difference of that gap, which is what Figure 7F plots: B6 standard diet **0.770** (t test p = 1.6 × 10⁻⁶), CF453 standard diet **0.482** (p = 2.2 × 10⁻⁴), CF453 Western diet **0.751** (p = 4.9 × 10⁻¹⁰) |
| `tables/gap_per_mouse.csv` | The same gap for each of the 40 mice, the per-animal values behind `gap.csv` and `gap_sex.csv` |
| `tables/classes.csv` | Mean male-minus-female effect of each of the 18 lipid classes with at least five species in the shared set, in all three arms; 13 of 18 agree in direction between B6 and CF453 standard diet |
| `tables/effects.csv` | Every one of the 812 shared lipids: B6 effect, p and q, the CF453 standard- and Western-diet effects and q, each cohort's Workflow 50 annotation status and the harmonised class |
| `panels/FigureS19A.pdf`, `source_data/FigureS19A_lipids.csv` | Figure S19A, 84 × 60 mm: the 310 tested lipids, CF453 against B6, coloured by the sex CF453 favours, the two agreeing quadrants shaded |
| `panels/FigureS19B.pdf`, `source_data/FigureS19B_classes.csv` | Figure S19B, 112 × 64 mm: the same question by lipid class |
| `input_sha256.csv` | SHA-256 of the six inputs: both cohorts' lipid and sample tables, the Workflow 50 crosswalk and the FCG fit |
| `sessionInfo.txt` | The R environment of the run |

## Limits

These belong with any sentence that uses these numbers.

- **71.61 % is not significant** (p = 0.131), and neither is any other agreement figure here. The
  direction of the standard-diet sex difference is reproduced in a second background; the
  permutation does not let that be called more than consistent. Any external-cohort comparison
  quoted beside it needs the same test or the same caveat.
- The two cohorts were measured in separate batches on different backgrounds (F1 hybrid against
  pure C57BL/6J). **Effect sizes are not comparable; direction is.** In particular, the B6
  standard-diet gap (0.770) being as large as the CF453 Western-diet gap (0.751) is not evidence
  about diet.
- **CSB343 has no Western-diet arm.** Nothing here tests whether Western diet widens the sex
  difference; that claim rests on CF453 alone and must keep saying so.
- The lipids tested are chosen by their CF453 significance, so their B6 effects are shrunk towards
  zero by regression to the mean. Direction agreement is unaffected; the ratio of the two effect
  sizes is not.
- **The half-gap is computed and not drawn.** `gap_sex.csv` stays in this folder; neither panel
  shows it, for the reason given two points above.
- 1,503 → 1,492 B6 lipids is this script's QC-CV filter, not the Workflow 49 deduplication
  (which is 2,112 → 1,503).

The output names are deliberately cohort-neutral: the same script serves the Blakytny manuscript's
last figure, which makes the same point.
