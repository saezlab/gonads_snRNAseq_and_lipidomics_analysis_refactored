# Task 8 — MALDI-MSI contrasts resampled at the core and the mouse level

Revision control, 19 December 2026. Workflow `scripts/workflows/42_maldi_resampled_contrasts.R`,
plan `docs/workflow_plans/42_maldi_resampled_contrasts.md`, outputs in this directory.
Every number below comes from `task08_statistics.csv` in this directory; none is quoted from memory.

## 1. Input inventory (established before anything was computed)

Only tracked repository files were read. The read-only upload folder `DO-0012/maldi_msi` was
neither read nor written.

| File | Grain | What it carries |
| --- | --- | --- |
| `data/maldi_msi/expt4/samples.csv` | 6 rows | core → sex. Cores 01/03/05 female, 02/04/06 male. `mouse_note` on every row: **one tissue-microarray core per mouse**. |
| `data/maldi_msi/expt4/core_zone_means.csv` | 13,536 rows = 2 zone methods × 6 cores × 2 zones × 564 ions | the mean raw intensity of one ion over the tissue pixels of one core and one zone, with `n_pixels`. |
| `data/maldi_msi/expt4/notebook_results_fish.csv` / `..._leiden.csv` | 564 ions each | QC flags, Moran's I, the notebook's tests. 497 of 564 ions are unflagged under both zone methods. |
| `data/maldi_msi/expt4/pixels.csv.gz` | 550,497 pixels | coordinates, tissue flag, FISH zone, Leiden zone and **one** ion intensity, taurocholate m/z 514.28. |
| `data/maldi_msi/expt2/sections.csv` | 2 rows | one whole section per sex. |
| `data/maldi_msi/expt2/section_zone_means.csv` | 2 × 2 × 2 × 373 | per-section, per-zone mean intensity. |
| `data/maldi_msi/expt2/pixels.csv.gz` | 380,950 pixels | tissue flag, both zone calls, Cyp2f2 FISH, and **five** m/z only (the four Figure 4 lipids plus one ¹³C isotope). |

Pixels averaged into each Experiment 4 FISH-zone mean (`A_unit_audit_pixels_per_mean.csv`):
30,414–48,843 per core and zone; 477,404 zoned tissue pixels in all.

### Two gaps, declared in the plan before any result and not worked around

1. **Per-pixel intensities of the 564 Experiment 4 ions are not in the repository.** A pixel-level
   recomputation of the Figure 4H contrasts across all ions is therefore impossible from tracked
   files and was **skipped**, not approximated. What is possible — and was done — is the exact
   pixel-versus-mouse comparison for the one ion whose per-pixel values are tracked (section 5).
2. **In Experiment 4, core and mouse are the same unit** (one core per mouse, 6 cores, 6 mice).
   A core-level resample and a mouse-level resample are numerically identical, so one set of
   numbers is reported rather than the same numbers twice under two names.
   Experiment 2 has one mouse per sex, so no between-mouse resample exists there at all.

## 2. The premise checked first: Figure 4H is already a mouse-level analysis

The task was set on the assumption that the Figure 4H contrasts are computed over pixels or spots.
**They are not.** Workflow 24 takes one mean intensity per ion × mouse × zone as its unit and never
sees a pixel: per-sex zonation is a paired t-test across the 3 mice of that sex, the sex difference
per zone a Welch t-test on 3 versus 3 mice, the sex × zone interaction a pooled t-test on the
per-mouse log2 PC / PP. Every Figure 4H effect is a log2 ratio of means of per-mouse means.

Reproducing Figure 4H from `core_zone_means.csv` matches the published panel source data to
4.66 × 10⁻¹⁵ on both combined effects, and 0 of 497 ions change category (**rule R1, pass**).
So the pseudo-replication the reviewer is guarding against is not present in the published analysis.
The resampling below therefore tests something else and more useful: whether six mice are enough to
hold the Figure 4H picture up.

## 3. Mouse-level (= core-level) bootstrap — Figure 4H, FISH zones, 497 unflagged ions

2,000 replicates, mice resampled with replacement within sex, pericentral and periportal of the same
mouse always kept together, `set.seed(42)`.

| Category | Published | Bootstrap median | Bootstrap 95 % interval |
| --- | --- | --- | --- |
| Female pericentral | 115 | 115 | 104 – 126 |
| Female periportal | 57 | 57 | 41 – 78 |
| Male pericentral | 22 | 21 | 15 – 34 |
| Male periportal | 41 | 41 | 30 – 62 |

Per ion: 97.8 % of the 497 ions keep their published category in at least half of the replicates
(**R2a, pass**; mean category stability 0.880, 11 ions below 0.5, minimum 0.364). Of the 235 ions in
one of the four zoned-and-sex-biased quadrants, 99.6 % — 234 of 235 — keep the sign of their combined
zonation effect in at least 95 % of replicates (**R2b, pass**; the single exception stands at 0.943).
The sex-effect sign is as stable in 221 of those 235.
Leiden zones give the same picture (`B_bootstrap_category_counts_maldi_zone.csv`:
108 [95 – 114], 66 [47 – 94], 25 [15 – 39], 41 [38 – 62]).

**The ordering of the four categories, and the female-pericentral excess that Figure 4H is drawn to
show, survive mouse-level resampling. The exact counts do not: read them as the intervals above.**

## 4. Negatives, reported in full

**Rule R3 failed.** The prespecified rule was that removing any one mouse must not change any of the
four category counts by more than 25 % of its published value. The largest relative change over the
six leave-one-mouse-out refits is **0.409** (FISH zones; 0.320 with Leiden zones), so the rule fails
and is not rewritten. Where it fails:

| Dropped | Female PC | Female PP | Male PC | Male PP | Ions changing category | Pearson r vs full (zonation / sex) |
| --- | --- | --- | --- | --- | --- | --- |
| published | 115 | 57 | 22 | 41 | — | — |
| core 01 (F) | 114 | 45 | 21 | 47 | 42 | 0.998 / 0.985 |
| core 03 (F) | 118 | 63 | **31** | 41 | 43 | 0.998 / 0.994 |
| core 05 (F) | 118 | 67 | 17 | 35 | 54 | 0.999 / 0.991 |
| core 02 (M) | 119 | 64 | 22 | 32 | 35 | 0.999 / 0.992 |
| core 04 (M) | 114 | 69 | 19 | 41 | 32 | 0.999 / 0.995 |
| core 06 (M) | 113 | 53 | 19 | 47 | 35 | 0.999 / 0.986 |

The failure is driven by the two smallest categories — male pericentral (22 ions) moves to 31 when
female core 03 is dropped, and female periportal (57) moves between 45 and 69. The large category,
female pericentral, moves only between 113 and 119. The underlying continuous effects barely move at
all (Pearson r ≥ 0.998 for zonation, ≥ 0.985 for sex, in every refit): what is fragile is the
hard threshold rule (|zonation| > 0.05, |sex| > 0.2) applied to small counts, not the measurement.
This is the same fragility the bootstrap intervals in section 3 already show, and it is why those
intervals, rather than the point counts, are the honest summary.

**Mouse-level power is limited, as expected with three mice per sex** (`F_mouse_level_power_*.csv`,
FISH zones, BH across the 497 unflagged ions): q < 0.05 for 37 ions (female zonation), 212 (male
zonation), 43 (female vs male pericentral), 58 (female vs male periportal) and 177 (sex × zone
interaction). Smallest q values 0.043, 0.0083, 0.042, 0.021 and 0.0027. Figure 4H is a
descriptive effect-size map, not a per-ion significance claim, and the counts above are its ceiling.

## 5. Pixel-level testing is anticonservative — demonstrated on tracked data

Taurocholate (m/z 514.28, Experiment 4, all six cores, FISH zones) is the one ion whose per-pixel
values are in the repository, so the two levels can be run on exactly the same data
(`E_pixel_vs_mouse_level.csv`).

| Contrast | Level | n units | Effect (log2 ratio) | p |
| --- | --- | --- | --- | --- |
| Pericentral vs periportal, both sexes | pixel | 477,404 pixels | −0.812 | underflows double precision (< 2.2 × 10⁻³⁰⁸) |
| Pericentral vs periportal, both sexes | mouse (Figure 4H design) | 6 mice | −0.798 | 9.5 × 10⁻⁵ |
| Female vs male, pericentral | pixel | 259,838 pixels | −0.085 | 1.5 × 10⁻¹¹³ |
| Female vs male, pericentral | mouse | 6 mice | −0.110 | **0.85** |
| Female vs male, periportal | pixel | 217,566 pixels | −0.036 | 8.1 × 10⁻¹⁷ |
| Female vs male, periportal | mouse | 6 mice | −0.058 | **0.89** |

Both levels recover the same effect sizes; only the p values differ, by at least 304 orders of
magnitude on the zonation contrast (**R5, pass**). The sex contrast is the sharper lesson: at the
pixel level a sex difference of log2 −0.085 reaches p = 10⁻¹¹³, while the same data tested between
mice are flatly null (p = 0.85). That is precisely the artefact the reviewer is worried about, and
precisely the artefact the published design avoids.

For completeness, the four Figure 4 lipids in Experiment 2 are reported pixel-level only
(bottom of `E_pixel_vs_mouse_level.csv`): with one mouse per sex there is no mouse-level test to
run, and the sub-10⁻³⁰⁸ p values there are uninterpretable as between-animal evidence. Experiment 2
is already described in the manuscript as descriptive, and it stays that way.

## 6. Aggregation weighting is immaterial (R4, pass)

Weighting each mouse by its tissue-pixel count instead of equally leaves the combined effects
essentially unchanged: Pearson r = 0.9991 (zonation) and 0.99992 (sex) across the 497 ions, 8 ions
change category, and the four counts move 115/57/22/41 → 115/58/21/40. Leiden zones: r = 0.9983 and
0.9998, 24 ions change category.

## 7. The n behind Figure 4G, stated explicitly

Figure 4G is a hand-drawn schematic of the same-section MALDI-MSI + RNA FISH workflow; it has no
producing code. Its n is the n of the cohort it depicts, counted here from the tracked tables
(`G_figure4g_n.csv`):

- **Experiment 4 (the experiment behind Figure 4H and, since 19 December, Figure 4I–J):
  6 mice — 3 female (cores 01, 03, 05) and 3 male (cores 02, 04, 06) — one tissue-microarray core
  per mouse.** 550,497 MALDI pixels in all, of which 477,404 are tissue pixels assigned to a zone by
  Cyp2f2/Cyp2e1 RNA FISH. Source: `data/maldi_msi/expt4/samples.csv`, `expt4/pixels.csv.gz`.
- **Experiment 2 (the whole sections behind Figures S22A and S23A, S23C–D): 2 mice — 1 female
  (`slide2_sec3_female`) and 1 male (`slide5_sec2_male`)**, one whole section each. 380,950 MALDI
  pixels, 341,698 tissue pixels zoned by FISH. Source: `data/maldi_msi/expt2/sections.csv`,
  `expt2/pixels.csv.gz`.

This **agrees with the Table S30 row for Figure 4 panel G** ("female 3, male 3 mice … || female 1,
male 1 … | 6 mice || 2 mice"), which is confirmed, not assumed. No discrepancy was found.
Note that the 4G row of Table S30 lists both experiments because the schematic covers both; with
Figure 4I–J now drawn from Experiment 4, the primary cohort depicted is the six Experiment 4 mice.

## 8. Draft sentence for the reviewer letter

> We agree that the unit of analysis matters here, and we have made it explicit. The Figure 4H
> contrasts were never computed over pixels: each ion contributes one mean intensity per mouse and
> zone (one tissue-microarray core per mouse; 3 female and 3 male mice, 30,414–48,843 tissue pixels
> averaged into each mean), and zonation, sex and sex × zone effects are tested across mice. To
> quantify what would happen otherwise, we tested the one ion for which we retain per-pixel values
> (taurocholate) at both levels on the same data: the effect size is the same, but the p value falls
> by more than 300 orders of magnitude, and a sex difference that is null between mice (p = 0.85)
> reaches p = 10⁻¹¹³ when pixels are treated as replicates. We have added a mouse-level bootstrap
> (2,000 replicates, mice resampled within sex) of the Figure 4H categories: 115 [95 % CI 104–126]
> female-pericentral, 57 [41–78] female-periportal, 22 [15–34] male-pericentral and 41 [30–62]
> male-periportal ions, with 98 % of ions keeping their category in the majority of replicates and
> 234 of 235 quadrant ions keeping the sign of their zonation effect. Leave-one-mouse-out refits
> leave the continuous effects almost unchanged (Pearson r ≥ 0.998 for zonation) but move the two
> smallest categories by up to 41 %, so we now quote the bootstrap intervals rather than the point
> counts. Figure 4G is a schematic of this workflow; its cohort is 6 mice (3 per sex, one core each)
> for Experiment 4 and 2 mice (1 per sex, one whole section each) for the Experiment 2 whole
> sections, and we have added these n to the legend.

## 9. Files written

- `scripts/workflows/42_maldi_resampled_contrasts.R`
- `docs/workflow_plans/42_maldi_resampled_contrasts.md`
- `results/revision_controls/task08_maldi_resampling/` — `task08_statistics.csv` (3,241 statistics,
  tidy), `A_`–`G_` per-analysis CSVs, `prespecified_rules_outcome.csv`,
  `panels/Task08_resampling.pdf`, `input_provenance.csv`, `session_info.txt`, this file.

Nothing under `data/`, `results/current/`, `results/figure_panels/` or `DO-0012/maldi_msi` was
written; no figure was renumbered; no manuscript or letter text was touched.
Registration in `docs/manuscript_index.json` and `docs/workflow_dependencies.json`, and the row in
`results/revision_controls/REPORT.md`, are left to the orchestrating session.
