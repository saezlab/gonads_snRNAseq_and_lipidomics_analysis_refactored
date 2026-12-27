# Figure S3C — ether versus diacyl lipids across the menopause

- **Added:** 2026-12-23.
- **Producer:** `plasma_ether_panel()` in `scripts/reports/cohort_panels_plasma.R`,
  reached through `scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma
  --panels=plasma_ether_lipids`.
- **Updated 2026-12-27:** recomputed on the AusDiab-only match (305 sum
  compositions, against 270 when a species had to be measured in Busselton too),
  and three errors corrected — see "Where the match comes from" and the female-
  biased counts below. **The panel still has no figure letter.** S3C now belongs
  to the sci-RNA-seq QC panel of the `atlas` set; this file keeps its old name
  until the panel is given a slot, and the filename and heading are to be
  re-pointed at whatever letter it lands on.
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

The mouse and human species are joined on lipid class and sum composition, by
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
