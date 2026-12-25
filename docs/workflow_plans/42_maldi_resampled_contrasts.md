# Workflow 42: MALDI-MSI contrasts resampled at the core and mouse level

Revision control **Task 8**. Script `scripts/workflows/42_maldi_resampled_contrasts.R`;
output `results/revision_controls/task08_maldi_resampling/`.

The reviewer concern this answers: the Figure 4H contrasts might be computed over MALDI
pixels, so that many measurements from the same tissue core and the same animal are
treated as independent replicates (pseudo-replication). The control asks for the same
contrasts resampled at the core level and at the mouse level, and for the n behind
Figure 4G to be stated explicitly.

**This plan was written, and its decision rules fixed, before any statistic below was
computed. No threshold is revised after seeing an outcome.**

## 1. Input inventory (established first, from tracked repository files only)

All inputs are tracked files under `data/maldi_msi/`. The read-only upload folder
`DO-0012/maldi_msi` is never written to and is not read by this workflow.

| File | Grain | Content |
| --- | --- | --- |
| `expt4/samples.csv` | 6 rows | core -> sex, with `mouse_note`. Cores 01/03/05 female, 02/04/06 male. **One tissue-microarray core per mouse**, so in Experiment 4 core and mouse are the same unit, 1:1. |
| `expt4/core_zone_means.csv` | 13,536 rows = 2 zone methods x 6 cores x 2 zones x 564 ions | `mean_intensity`: the mean raw intensity of one ion over the tissue pixels of one core and one zone, with `n_pixels`. This is already one value per ion x mouse x zone. |
| `expt4/notebook_results_fish.csv`, `..._leiden.csv` | 564 ions | QC flags (`flagged`), Moran's I and the notebook's own tests. 497 ions are unflagged (to be verified). |
| `expt4/pixels.csv.gz` | 550,497 pixels of cores 01-06 | coordinates, tissue flag, FISH zone, Leiden zone and **one** RMS-normalised ion, taurocholate m/z 514.28 (`rms_514.28`). |
| `expt2/sections.csv` | 2 rows | one whole section per sex (`slide2_sec3_female`, `slide5_sec2_male`). |
| `expt2/section_zone_means.csv` | 2 zone methods x 2 sections x 2 zones x 373 ions | per-section, per-zone mean intensity. |
| `expt2/pixels.csv.gz` | 380,950 pixels of both sections | tissue flag, FISH and Leiden zone, registered Cyp2f2 FISH, and RMS-normalised intensity of **five** m/z only (700.56, 771.63, 861.54, 862.54, 909.54), i.e. the four Figure 4 lipids and one isotope. |

### Gaps that follow from the inventory, declared in advance

1. **Per-pixel intensities of the 564 Experiment 4 ions are not in the repository.**
   `expt4/pixels.csv.gz` carries one ion (taurocholate). A pixel-level recomputation of
   the Figure 4H contrasts for all ions is therefore **not possible from tracked files**
   and will be skipped rather than approximated. No proxy, no simulated grouping.
2. **Core and mouse are the same unit in Experiment 4** (one core per mouse). A
   core-level resample and a mouse-level resample are therefore numerically identical,
   and only one set of numbers is produced; this is stated, not hidden by reporting the
   same figures twice under two names.
3. **Experiment 2 has one mouse per sex**, so no between-mouse resample exists there.
   Its effects are descriptive, which is what the manuscript already says.

## 2. Prespecified analyses

Zone method: `fish_zone` is primary throughout (as in Figure 4H); `maldi_zone` (Leiden)
is repeated as a sensitivity analysis. "Unflagged" means `flagged == FALSE`.
Published point estimates are reproduced from `core_zone_means.csv` with the Workflow 24
code path before anything new is computed; any discrepancy is reported, and the
computation is trusted over any number quoted elsewhere.

Combined effects follow the manuscript definition exactly:
`zonation = mean(log2 PC/PP female, log2 PC/PP male)`,
`sex = mean(log2 F/M pericentral, log2 F/M periportal)`, each log2 ratio taken as
`log2((mean of the per-mouse means + 1e-6) / (mean of the per-mouse means + 1e-6))`;
categories by the text rule `|zonation| > 0.05` and `|sex| > 0.2`.

**A. Unit audit.** Establish, from the code and by reproduction, the unit on which each
Figure 4H statistic is computed. Report the number of pixels behind every core x zone
mean, so the degree of within-mouse averaging is on the record.

**B. Mouse-level (= core-level) bootstrap.** Resample mice with replacement within sex
(3 female, 3 male), B = 2000, `set.seed(42)`, recompute the four log2 fold changes, the
two combined effects and the four Figure 4H category counts in each replicate.
Report for every unflagged ion: the point estimate, the bootstrap 2.5th and 97.5th
percentiles of both combined effects, the proportion of replicates in which the
combined zonation effect keeps its sign, the same for the sex effect, and the proportion
of replicates in which the ion keeps its published category ("category stability").
Report for each of the four categories: the published count and its bootstrap 95
percentile interval.

**C. Leave-one-mouse-out (LOMO).** Six refits, each dropping one mouse (so 2 vs 3 mice).
Report the four category counts, and the Pearson and Spearman correlation of both
combined effects with the full-data estimate, for each refit.

**D. Pixel-count weighting.** Recompute the combined effects weighting each mouse by the
number of tissue pixels in that core and zone instead of equally. Report the correlation
with the equal-weight estimates and the change in the four category counts.

**E. Pseudo-replication demonstration, where tracked per-pixel data exist.** For
taurocholate (m/z 514.28, Experiment 4, all six cores, FISH zones) compare
(i) a pixel-level Welch t-test that treats each tissue pixel as an independent unit with
(ii) the mouse-level paired t-test of the Figure 4H design, on the same data. Report both
p values and both effect estimates with 95% confidence intervals. The same comparison is
reported for the four Figure 4 lipids in Experiment 2 (pixel level only; with one mouse
per sex no mouse-level test exists there, which is the point).

**F. Per-ion power at the mouse level.** Number of unflagged ions with BH q < 0.05 for
each of the four contrasts and for the sex x zone interaction, reported in full
including zeros.

**G. Figure 4G n.** Figure 4G is a schematic. Its n is the n of the cohort it depicts.
Establish it by counting rows in `expt4/samples.csv` and `expt2/sections.csv` and the
pixels in the tracked pixel tables, and cross-check against the Table S30 row for
Figure 4 panel G. Report agreement or disagreement; trust the count.

## 3. Decision rules, fixed before any result

- **R1 (unit).** The Figure 4H design is declared *not* pseudo-replicated if every
  Figure 4H statistic takes exactly one value per ion x mouse x zone as its unit, and the
  reproduction from `core_zone_means.csv` matches the published log2 fold changes to
  < 1e-4.
- **R2 (bootstrap stability).** The Figure 4H picture is declared robust to mouse-level
  resampling if **both**: (a) at least 80% of unflagged ions keep their published
  category in at least half of the bootstrap replicates, and (b) among ions published in
  one of the four zoned-and-sex-biased quadrants, at least 80% keep the sign of the
  combined zonation effect in at least 95% of replicates.
- **R3 (LOMO).** No single mouse is declared to drive the picture if removing any one
  mouse changes none of the four category counts by more than 25% of its published value.
- **R4 (weighting).** The equal-weight aggregation is declared immaterial if the Pearson
  correlation between pixel-weighted and equal-weight combined effects is >= 0.99 for
  both effects.
- **R5 (pseudo-replication demonstration).** The pixel-level test is declared
  anticonservative relative to the mouse-level test if its p value is smaller by more
  than three orders of magnitude at a comparable effect size.

Every outcome, including every failure of R1-R5, is reported with the estimate and an
interval. A rule is not rewritten after the result is seen.

## 4. Outputs

- `results/revision_controls/task08_maldi_resampling/task08_statistics.csv` - one tidy
  CSV of every statistic (long format: `analysis`, `zone_method`, `scope`, `id`, `mz`,
  `quantity`, `estimate`, `ci_low`, `ci_high`, `n_units`, `note`).
- Per-analysis CSVs for readability (ion-level bootstrap table, LOMO table, category
  counts, pixel-vs-mouse demonstration, Figure 4G n).
- `panels/Task08_resampling.pdf` - bootstrap category counts and category stability,
  house style (`msp_theme()`, Arial, `cairo_pdf`, plain "log2").
- `SECTION.md` - plan, result and a draft sentence for the reviewer letter.
- `session_info.txt`, `input_provenance.csv` (path, bytes, SHA-256).

## 5. What this workflow does not do

It writes nothing under `data/`, `results/current/`, `results/figure_panels/` or
`DO-0012/maldi_msi`; it renumbers no figure; it changes no manuscript or letter text; it
does not touch `docs/manuscript_index.json` or `docs/workflow_dependencies.json`.
