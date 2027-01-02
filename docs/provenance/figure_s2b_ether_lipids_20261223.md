# Figure S2B — ether versus diacyl lipids across the menopause

- **Added:** 2026-12-23.
- **Producer:** `subclass_panel_s2b()` in `scripts/reports/cohort_panels_subclass.R`,
  over `scripts/core/lipid_subclass_structure.R`, reached through
  `scripts/workflows/19_manuscript_cohort_panels.R --cohort=subclass --panels=S2B`.
- **Updated 2026-12-27:** recomputed on the AusDiab-only match (305 lipid
  species, against 270 when a species had to be measured in Busselton too), and
  three errors corrected — see "Where the match comes from" and the female-biased
  counts below.
- **Given a letter 2026-12-27.** The panel was built as `plasma_ether_lipids` and
  carried no figure letter from 23 to 27 December, so it was in no manifest row
  and cited nowhere: it was meant to be S3C, and S3C went to the sci-RNA-seq QC
  panel of the `atlas` set in the 26-to-19 consolidation. It is now **Figure S2B**,
  one of the two sub-class drill-downs that replaced the four species-level
  structural regressions S2B-S2E. This file was `figure_s3c_ether_lipids_20261223.md`
  until then.
- **Changed with the letter:** the mouse column now draws **every measured FCG
  feature** of the four headgroups (244 diacyl and 97 ether), not the 148 matched
  species, because the mouse claim rests on the whole lipidome; and a fourth
  column was added, the per-mouse ether-minus-diacyl score in six cohorts. The two
  human columns are unchanged.
- **Why it exists:** Figure 1J was not split by ether linkage, to keep its class
  order identical to Figure 1D. This panel carries the split instead.

## What it shows

The same three columns as Figure 1J — the mouse gonadal effect, the human sex
effect, and the human menopause effect within women — for the four headgroups
that are measured in both an ether and a diacyl form, eight rows in all. The
third column prints, per row, the percentage of species higher after menopause.
The mouse column draws every measured FCG feature of those headgroups (PC
103 diacyl / 37 ether, PE 88/44, LPC 35/8, LPE 18/8; 244 and 97 in all); the two
human columns draw the matched species (96 and 52), and the per-row counts are in
`FigureS2B_row_counts.csv`.

Beside them, the cohort column: the ether-minus-diacyl score as one number per
mouse, male minus female, with Welch's 95% interval and a permutation p over
labels shuffled within stratum.

| Cohort | mice M/F | ether − diacyl, male − female (95% CI) | permutation p |
| --- | ---: | ---: | ---: |
| FCG, testes v ovaries | 22/21 | −0.34 (−0.42 to −0.26) | 0.0002 |
| CSB343, B6 38 weeks | 6/6 | −0.70 (−0.95 to −0.45) | 0.0014 |
| CF453, standard diet | 7/7 | −0.55 (−0.89 to −0.21) | 0.0082 |
| CF453, Western diet | 7/7 | −1.15 (−1.36 to −0.95) | 0.0004 |
| Cyp2c38 controls | 7/8 | −0.42 (−0.69 to −0.16) | 0.0050 |
| CSB177 sham | 6/6 | +0.07 (−0.27 to +0.42) | 0.876 |

The split replicates in every cohort but the CSB177 sham mice, which are drawn
rather than left out. **The effect is relative**: across the FCG features of
these headgroups diacyl species average +0.30 log2 in gonadal males and ether
species −0.05, so the result is that ether species do not share the male bias of
diacyl species, not that ether lipids are higher in females
(`FigureS2B_mouse_levels.csv`).

| Headgroup | Form | n | higher after menopause | within-headgroup Fisher p |
| --- | --- | ---: | ---: | --- |
| LPC | diacyl | 24 | 20 (83.3%) | 6.75e-04 |
| LPC | ether | 8 | 1 (12.5%) | |
| LPE | diacyl | 7 | 5 (71.4%) | 1 |
| LPE | ether | 3 | 3 (100%) | |
| PC | diacyl | 42 | 22 (52.4%) | 6.67e-05 |
| PC | ether | 17 | 0 (0%) | |
| PE | diacyl | 23 | 22 (95.7%) | 4.29e-10 |
| PE | ether | 24 | 2 (8.3%) | |

Pooled over the four headgroups: **6 of 52 ether species against 69 of 96
diacyl species are higher after menopause, Fisher p = 6.48e-13, odds ratio
0.0523**. Three of the four headgroups are individually significant; LPE is not,
and its three ether species run the other way. The panel draws all 148 species
and the text does not claim a uniform effect.

Species that are both female-biased **in human plasma** and higher after
menopause: **0 of the 52 ether species**, against 125 of the 253 non-ether
species in the full matched set. The code tests `human_sex_log2 < 0`; this
document said "mouse liver" until 27 December 2026, which is a different
contrast and a different answer — for mouse the counts are 4 of 52 and 92 of
253. PE is the clearest case: 22 of 23 diacyl species and 2 of 24 ether species
are higher after menopause.

## Where the match comes from

The mouse and human species are joined at lipid species level — class with total
carbons and double bonds — by
`beyene_match_lipidomes()` in `scripts/core/beyene_plasma_lipidomics.R`, and the
ether forms are separate classes in that join ("PC O-" is not "PC"). This
document said until 27 December 2026 that the match goes through the Workflow 50
formula-and-retention-time crosswalk. It does not, and never did. What the
22 December deduplication changed is the mouse lipidome the match reads, not how
the match is made; see
[the deduplication fix](../corrections/2026-12-21_duplicate_lipid_features.md).

## Checked

Every number above was recomputed independently from the shipped
`TableS3b_human_plasma_lipidome_comparison.csv` before the panel was written,
and again from the panel's own `*_ether_tests.csv` afterwards; the two agree.
The species table holds 148 rows — 96 diacyl and 52 ether — matching the counts
in the tests table.

## Plasmalogens are inside the ether rows, not beside them

A plasmalogen and the corresponding plain ether are the same lipid species —
`LPC(P-18:0)` and `LPC(O-18:1)` differ by where the unsaturation sits, not by
formula — so the crosswalk matches both to one row and averages them. **40 of
the 52 ether rows carry at least one Beyene plasmalogen name**, across all four
headgroups; some rows are a plasmalogen alone (`LPE O-16:1` is `LPE(P-16:0)`),
others pool the two forms (`PC O-32:1` is `PC(O-32:1)` and `PC(P-16:0/16:0)`).
The panel therefore tests ether lipids including their plasmalogen subclass, and
cannot separate the two. That is a limit of the published human data, not of the
crosswalk.

## Not covered

The human values are the published summary statistics of Beyene et al. 2020; the
ether assignment is theirs, taken from the names they report. No mechanism is
tested here, and nothing in this panel distinguishes a change in ether-lipid
synthesis from a change in their turnover.
