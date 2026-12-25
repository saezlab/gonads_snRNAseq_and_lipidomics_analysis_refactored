# Figure S3C — ether versus diacyl lipids across the menopause

- **Added:** 2026-12-23.
- **Producer:** `plasma_ether_panel()` in `scripts/reports/cohort_panels_plasma.R`,
  reached through `scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma
  --panels=S3C`.
- **Why it exists:** Figure 1J was not split by ether linkage, to keep its class
  order identical to Figure 1D. This panel carries the split instead.

## What it shows

The same three columns as Figure 1J — the mouse gonadal effect, the human sex
effect, and the human menopause effect within women — for the four headgroups
that are measured in both an ether and a diacyl form, eight rows in all. The
right-hand column prints, per row, the percentage of species higher after
menopause.

| Headgroup | Form | n | higher after menopause | within-headgroup Fisher p |
| --- | --- | ---: | ---: | --- |
| LPC | diacyl | 23 | 19 (82.6%) | 8.58e-04 |
| LPC | ether | 8 | 1 (12.5%) | |
| LPE | diacyl | 7 | 5 (71.4%) | 1 |
| LPE | ether | 3 | 3 (100%) | |
| PC | diacyl | 41 | 22 (53.7%) | 5.56e-05 |
| PC | ether | 17 | 0 (0%) | |
| PE | diacyl | 23 | 22 (95.7%) | 3.57e-09 |
| PE | ether | 24 | 3 (12.5%) | |

Pooled over the four headgroups: **7 of 52 ether species against 68 of 94
diacyl species are higher after menopause, Fisher p = 3.09e-12, odds ratio
0.0609**. Three of the four headgroups are individually significant; LPE is not,
and its three ether species run the other way. The panel draws all 146 species
and the text does not claim a uniform effect.

Species that are both female-biased in mouse liver and higher after menopause:
**0 of the 52 ether species**, against 112 of the 218 non-ether species in the
full matched set. PE is the clearest case — 22 of 23 diacyl species and 0 of 24
ether species.

## Why this is only visible now

The panel compares mouse liver with human plasma through the Workflow 50
crosswalk, which matches species by molecular formula and corrected retention
time rather than by name. Before the 22 December deduplication the comparison
was joined on names, which are not stable between experiments, and the ether and
diacyl forms of a headgroup were not reliably separated. The result is a
by-product of
[the deduplication fix](../corrections/2026-12-21_duplicate_lipid_features.md).

## Checked

Every number above was recomputed independently from the shipped
`TableS3b_human_plasma_lipidome_comparison.csv` before the panel was written,
and again from the panel's own `FigureS3C_ether_tests.csv` afterwards; the two
agree. The species table holds 146 rows — 94 diacyl and 52 ether — matching the
counts in the tests table.

## Plasmalogens are inside the ether rows, not beside them

A plasmalogen and the corresponding plain ether are the same sum composition —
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
