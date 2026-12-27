# Workflow 51 — standard-diet lipid sex bias in pure C57BL/6J, against the F1 cohort

## Why

Figure 7 and most of Figure S19 rest on one cohort, CF453: 38-week-old **F1 hybrids**
(*Mus musculus castaneus* mother × C57BL/6J father) on standard or Western diet. A
reviewer can answer that the standard-diet sex differences in that cohort are an
artefact of the hybrid background, or of the age, rather than of sex. CSB343 is an
independent 38-week-old **pure C57BL/6J** liver lipidome — six females and six males
from Janvier Labs, standard diet only, measured in its own batch. It had been in the
Workflow 49 intake since 24 December 2026 and was used by no panel and no table.

This workflow asks whether the lipids that differ by sex on CF453 standard diet differ
in the same direction there, and draws the two supplementary panels that report it.

Supporting role: the F1-artefact objection to the Figure 7 standard-diet sex bias.
Produces Figures **S19F** and **S19G**.

## Why it is a numbered workflow

The analysis and the drawing were written first as two scripts under `scripts/reports/`,
and that is where the code still lives. The repository requires every canonical panel to
name a numbered workflow that produces its data
(`scripts/maintenance/build_analysis_index.py`, assertion *"Canonical panel requires an
indexed workflow producer"*), so Figures S19F and S19G could not be registered with the
assembler while the comparison had no workflow number: they were drawn on 27 December
2026 and taken straight back off the panel shelf. Workflow 51 is the entry point those
panels name. It runs the two scripts in order and copies neither the method nor the
geometry.

## Inputs

| File | Supplies | Tracked |
|---|---|---|
| `data/metabolomics/b6_38wk_liver_csb343/b6_38wk_liver_csb343_lipids.csv` and `..._samples.csv` | CSB343: 6 F + 6 M pure C57BL/6J livers, standard diet, one batch; 1,492 lipids pass QC-CV ≤ 30 % | yes |
| `data/metabolomics/cf453_liver_diet_20260617/cf453_liver_diet_20260617_lipids.csv` and `..._samples.csv` | CF453: 7 mice per sex on each of standard and Western diet; 1,015 lipids pass the same cut | yes |
| `data/metabolomics/lipid_crosswalk.csv` | Workflow 50 names and retention-time status; 812 lipids are measured in both cohorts, 667 RT-confirmed in both | yes |
| `results/current/01_.../lipidomic/ttop_full_list.RData` | the FCG male- and female-biased lipid sets behind the per-mouse gap, the quantity Figure 7F plots | yes |

Everything is tracked; the workflow runs from the repository alone.

## Plan and decision rules

- **The lipids tested** are those sex-biased on CF453 standard diet at BH q ≤ 0.05 (310
  of the 812 shared). Agreement is the share of them whose B6 male-minus-female effect
  has the same sign.
- **The test is a permutation, never a binomial test.** With six mice per sex the sex
  effect is a plain difference of group means, so all `choose(12, 6) = 924` relabellings
  of the twelve B6 mice are enumerated exactly by one matrix product, and the p value is
  the share whose agreement count reaches the observed one. A binomial test assumes the
  lipids are independent; they are strongly correlated, so it would return a p value far
  too small and must not be quoted anywhere.
- **A conservative read is reported alongside**, over the 264 tested lipids whose
  annotation is retention-time confirmed against the FCG panel in *both* cohorts. A name
  match alone can pair two different compounds.
- **Direction only.** The two cohorts are different batches on different genetic
  backgrounds, so effect sizes are not comparable. No identity line is drawn, no effect
  sizes are compared, and the half-gap of `gap_sex.csv` is deliberately not drawn: B6
  standard diet (0.770) happens to sit beside CF453 Western diet (0.751), and three bars
  side by side would read as evidence about diet, which this comparison cannot give.
- **The disagreements are listed, not summarised away**: `opposite.csv` holds all 88
  tested lipids that go the other way in B6, and `opposite_classes.csv` counts them by
  class.

## What comes out

| File | Content |
|---|---|
| `tables/cohorts.csv` | The two cohorts side by side: mice, lipids passing QC, 812 shared, 667 RT-confirmed in both |
| `tables/agreement.csv` | The headline: **222 of 310 (71.61 %)**, permutation **p = 0.131**; male-biased 125 of 148 (p = 0.093), female-biased 97 of 162 (p = 0.290) |
| `tables/agreement_rt.csv` | The same over the RT-confirmed subset: 191 of 264 (72.35 %, p = 0.127) |
| `tables/opposite.csv`, `tables/opposite_classes.csv` | The 88 disagreeing lipids, and their count by class |
| `tables/classes.csv` | Mean male-minus-female effect of each of the 18 classes with ≥ 5 shared species, in all three arms; 13 of 18 agree |
| `tables/effects.csv` | All 812 shared lipids: both cohorts' effects, q values, annotation status and harmonised class |
| `tables/gap.csv`, `tables/gap_sex.csv`, `tables/gap_per_mouse.csv` | The Figure 7F half-gap per cohort, per arm and per mouse. Computed, recorded and **not drawn** |
| `panels/FigureS19F.pdf`, `source_data/FigureS19F_lipids.csv` | 84 × 60 mm. The 310 lipids, CF453 against B6, coloured by the sex CF453 favours, the two agreeing quadrants shaded |
| `panels/FigureS19G.pdf`, `source_data/FigureS19G_classes.csv` | 112 × 64 mm. The same by lipid class |
| `input_sha256.csv`, `sessionInfo.txt` | Provenance of the run |

## Validation

The drawing step recomputes no statistic. It reads the tables the analysis step has just
written — not the promoted copy, so a run that changed a number cannot draw the old one —
and `stopifnot` asserts that what it draws is still that result (310 lipids, 222
agreeing, the 148/125 and 162/97 splits, 18 classes with 13 agreeing) and that no point
has grown past its axis. The workflow stops unless both panels come out.

## Commands

```sh
Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --output=<fresh dir>
Rscript scripts/workflows/51_b6_vs_f1_standard_diet.R --validate-only
```

The run directory has the shape of `results/current`, so
`<output>/06_western_diet_and_gene_lipid_circuitry/b6_vs_f1_standard_diet/` promotes
straight onto the published folder, and the two panels go to
`results/figure_panels/FigureS19/`.

## Limits that travel with every number

- **71.61 % is not significant** (p = 0.131), and neither is any other agreement figure
  here. The direction of the standard-diet sex difference is reproduced in a second
  background; the permutation does not let that be called more than consistent.
- **Effect sizes are not comparable; direction is.** Separate batches, different
  backgrounds.
- **CSB343 has no Western-diet arm.** Nothing here tests whether Western diet widens the
  sex difference; that claim rests on CF453 alone and must keep saying so.
- The lipids tested are chosen by their CF453 significance, so their B6 effects are
  shrunk towards zero by regression to the mean. Direction agreement is unaffected; the
  ratio of the two effect sizes is not.

## Notes

The output names are deliberately cohort-neutral: the same comparison serves the
Blakytny manuscript's last figure, which makes the same point.
