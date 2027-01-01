# Workflow 15: Direct diet impact on CF453 sex and zonation differences

## Current parent, modes and public-clone prerequisites (18 November 2026)

Default parent is `analysis_current("cf453_models/models.rds")`; default output
is `analysis_current("cf453_direct_diet")`. The parent is a generated Workflow14
cache, not a raw-input path. Its adjacent `provenance_sha256.csv` is required,
unless explicitly supplied with `--parent-provenance=PATH`. No Workflow14
association/network output is needed. All recorded inputs are verified through
`analysis_verify_inputs()`; frozen RDS identities can bridge to the exact public
CSV export, while new parents verify their actual manifest/payload hashes.

CLI accepts `--parent`, `--parent-provenance`, `--output`, `--models-only` or
`--plot-only` (mutually exclusive modes). There is no `--validate-only`.
Default execution refits the three direct RNA contrasts from the saved modeled
RNA/design/rho, saves `diet_analysis.rds` and tables/provenance, and exports the
four-panel alternative. `--models-only` performs that numerical stage without
panels/reports; Workflow17 uses it before16. `--plot-only` reads
`<output>/diet_analysis.rds` and rewrites plots/reports without fitting; parent
arguments are not used to choose another cache in this mode. New fits reject an
existing output except a lone `QA/` directory. Source-loading only defines APIs.

Both model RDS caches are ignored in Git. In a public clone, first run14
`--models-only --output=<fresh14>`, then15
`--parent=<fresh14>/models.rds --output=<fresh15> --models-only`. The script
never creates a missing parent automatically. Its approved current default
contains model-stage output; the older four-panel delivery is the
`historical_cf453_direct` archive. New scientific runs preserve both releases.

Production parent reuse checks the recorded input-data identities, not every
mutable code/plan row in a historical provenance file. New exports record current
code/docs hashes. Historical strict export-QA can separately compare all recorded
source/plan hashes and therefore report source-snapshot drift after documentation
edits. Preserve approved manifests/results; do not refresh them to hide that drift.

Requested 2 November 2026 to replace the 30-panel presentation with four
independent panel groups focused on direct differences between diets.
Preserve Workflow 14 and its historical outputs. This workflow contains no
cross-cohort/network conservation analysis or separate-diet network discovery.

## Inputs and model

Use the validated selected Workflow14 `models.rds`, containing its data-driven
eligible-gene ledger, 56 profiles from 28 mice, named eight-cell RNA design,
mouse blocking correlation, and the four-cell/28-mouse lipid model. Verify the
recorded source-input SHA256 hashes against Workflow 14 provenance before use.
This is a model extension on the same supplied normalized RNA and log2 lipid
data, not a new normalization or change to animal/feature eligibility.

Refit limma on saved modeled_rna and its design, with saved mouse rho, and
retain mean-variance-trend/robust empirical Bayes moderation. Positive sex
direction is male minus female; positive zone is PP minus PC; diet is WD minus
SD. Equal averaging defines the marginal two-way interactions.

Let DS_PC and DS_PP be the WD-minus-SD change in male-minus-female expression
within each zone. Let DZ_female and DZ_male be the WD-minus-SD change in
PP-minus-PC expression within each sex.

Three primary direct interaction contrasts are:
- diet_sex = (DS_PC + DS_PP)/2;
- diet_zone = (DZ_female + DZ_male)/2;
- diet_sex_zone = DS_PP - DS_PC = DZ_male - DZ_female.

BH correction pools all genes x these three contrasts. A separate three-df
moderated F test of exactly these independent contrasts asks whether diet
changes any sex/zone difference, with BH across genes. Its covariance must
include correlations between contrasts. Use only this three-column fit for
the omnibus F, not a fit containing redundant conditional contrasts.

Secondary BH family: all genes x four conditional interactions. Identities:
DS_PC = diet_sex - diet_sex_zone/2;
DS_PP = diet_sex + diet_sex_zone/2;
DZ_female = diet_zone - diet_sex_zone/2;
DZ_male = diet_zone + diet_sex_zone/2.

The new primary family differs from Workflow 14's SD/WD sex-zone family;
do not transfer its FDR detection counts, including the old 194 count.
Raw three-way estimates/p values must replay the prior model.

Lipid inference retains the direct sex x diet contrast on 966 primary
features (one measurement per mouse, no lipid zone replicates), BH across
that interaction's species. Plot female and male WD-minus-SD effects; the
direct interaction tests their difference. Do not compare separate-diet
significance or interpret a uniform diet main effect as changed sex difference.

## Four compact panel groups

A. One three-facet overview of the primary RNA diet interactions, showing
effect estimates and adjusted evidence. Label only a few directly ranked genes.
B. One heatmap of the top up-to-20 omnibus-FDR genes, ranked q, p, gene symbol,
with the four conditional interaction estimates and secondary-FDR markers.
C. One four-example plot: largest absolute diet_sex estimate among primary
FDR<=0.05 genes (mean across zones per mouse); largest distinct diet_zone
estimate (PP-PC per mouse); two further distinct genes ranked by absolute
diet_sex_zone estimate (PP-PC). Ties break by q, p, gene symbol. These are large
estimated changes selected from the same data, not independently validated
or necessarily the most biologically important genes. Leave unsupported groups
empty rather than relax FDR criteria.
Show independent mouse points, model group means and nominal 95% intervals.
Lines connect SD/WD group means; they never imply the same animals changed diet.
D. One whole-liver lipid plot: female WD-SD versus male WD-SD, identity line
and direct diet x sex FDR highlighting. Labels rank by interaction q/p/ID.

Revised manuscript Figure 6E takes the `sex_diet` effect and BH q directly
from `tables/lipid_results.csv` and displays them as a volcano plot. The
[Figure 6E and S20C render contract](16_cf453_diet_rewiring_figure6.md#revised-manuscript-figure-6)
defines the saved-table handoff.

Figure S19C uses the two within-sex WD-versus-SD estimates and the FCG lipid
reference for the descriptive matched-lipid comparison. See the [saved-panel replay](saved_manuscript_panels.md).

Four panel files in PDF, plus alternative SVG/PNG formats (12 graphic exports),
four matching source CSVs, concise methods/legends and a portable ZIP. No extra
main or supplementary plots and no assembled manuscript figure. Store under
`analysis_current("cf453_direct_diet")` or a fresh explicit output.

## Implementation and verification

Entry: `scripts/workflows/15_cf453_diet_impact_figure6.R`.
Core: `scripts/core/cf453_diet_impact.R`; plots and report in matching modules.
Run every new/modified R script immediately. Verify contrasts with independent
base GLS, marginal half-weights, four decomposition identities, 3df F with full
covariance, all BH families, old raw three-way replay, model-derived group
intervals, example selection and exact plotted mouse summaries. Verify lipid
interaction as a difference of diet effects and same 28 animals. Render and
inspect all four PDFs and check vector SVGs and source-data completeness.
Record input/model/code hashes, package versions and interpretation limits.

RNA effects are natural-log normalized expression differences, not log2FC.
Lipid effects are log2 abundance differences. Same limitations on original
count aggregation, nuclei/batches/litter and randomization provenance remain.
Diet-modified observational associations do not isolate hormones or establish
causality. Selected examples and nominal intervals are not independent validation.

## Historical two-marker four-panel results and verification (2 November 2026)

The pooled 55,458-test direct-diet RNA family identifies 166 diet x sex,
350 diet x zone and 137 three-way genes at BH q<=0.05. The separate omnibus
3-df test identifies 605 genes. The four conditional contrasts have their own
73,944-test BH family. All raw three-way effects and p values replay Workflow
14 exactly; 137 versus its previous 194 is a change of testing family, not a
change of input expression or raw three-way fit.

The 20 omnibus-ranked heatmap genes decompose the supported changes.
Magnitude-ranked significant examples are Egfr (diet x sex, -2.1065775),
Limch1 (diet x zone, +0.8022413), Meg3 (three-way, +0.8781388) and Cyp3a11
(three-way, -0.7334390), in natural-log normalized expression units. All 28
mouse values per example and all 16 fitted group means/nominal intervals
are retained. No original network ranking determines these examples.

Direct lipid sex x diet interaction: 249/966 primary species (221 positive,
28 negative). This is a test of differential mean diet response, distinct from
the exploratory gene-lipid correlation tests in Workflow 14.

Independent actual-data verification passes 170 check groups, maximum absolute
difference 1.239009e-13, covering all model covariances, F/t probabilities, BH
families, decomposition identities, example selection and mouse summaries,
lipid inference and input hashes. A fresh complete default CLI run passes 17
exact replay checks for the numerical results and all four source tables.
Input/model/current-code SHA256 records are written by the workflow.
All four PDFs were rendered
and individually inspected; PDF bounds/text, vector-only SVG and 300-dpi PNG
checks pass. Exactly four PDF/SVG/PNG panel groups and four CSV sidecars are
delivered, without an assembled figure or extra supplementary plots.

Exact historical reproduction requires the matching `historical_cf453_models`
parent explicitly; the default parent now selects expanded-marker data. Use a
fresh `--output` with that chosen parent.
`--plot-only` uses saved `diet_analysis.rds`; `--models-only` fits and exports
without plotting. New full runs require a fresh destination. The validated
Workflow 14 models.rds is the input; if absent, first run Workflow 14 with
`--models-only` rather than its network analysis. Portable packaging uses
`python3 scripts/reports/package_cf453_diet_impact.py`.

## Versioned score-zonation update (16 November 2026)

The parent provenance manifest now defaults to `provenance_sha256.csv` beside
the supplied `--parent` cache, with an optional `--parent-provenance=PATH`.
An explicitly supplied historical parent remains supported; current defaults
select the expanded-marker release. Gene eligibility is
validated against the parent ledger rather than a historical 18,486-gene count;
the 28-mouse/56-profile balanced design and all contrast/FDR rules remain fixed.

The versioned `cf453_direct_diet/` stage under
`results/current/` uses the newly fitted CF453 model
cache and runs models-only: no older four-panel alternative is regenerated.
Its 18,604 genes yield 163 diet-by-sex, 333 diet-by-zone and 140 three-way
discoveries in the declared pooled family, and 593 omnibus discoveries.
The 267 lipid interactions and four magnitude-ranked example genes are unchanged.
All raw three-way estimates/p values replay the matching updated Workflow 14
fit; this does not assert equality with the historical two-marker-input fit.
Independent actual-data verification passes 170 groups. Cohort-reference
guards distinguish the actual historical `results/zonation/` directory from
the unrelated version-root name `results/current/`.

## Lipid response and pathology within Western diet animals (15 December 2026)

`scripts/reports/cf453_lipid_response_pathology.R` tests whether animals with a larger lipid response to Western diet have
a higher composite pathology score (14 animals, 7 per sex). It finds no clear relation: the rank correlation within sex is
0.27 (females 0.60, males -0.05; permutation p = 0.37). The lipid response varies little between animals (93% to 105% of the
average for their sex), and the test has little power. Supporting check only: it is not used in a figure or in the text.

## Reprocessed hepatocytes (16 December 2026)

Workflows 14 to 16 were rerun on the hepatocytes of `scripts/reports/cf453_reprocessing.R` (workflow 00d plan). The direct
tests now give 148 diet-by-sex, 332 diet-by-zone and 133 three-way discoveries (163, 333 and 140 with the original labels).
The lipid results are unchanged: 267 interactions, with a largest difference of 1e-13 in any estimate. The independent QA
passes 170 check groups.

## Figures 5G, S19D and S19E (16 December 2026)

`scripts/reports/cf453_sex_bias_by_diet.R` asks whether sex differences grow or shrink on Western diet, and in which lipid
classes.

**5G.** The gonadal sex-biased features of the FCG cohort (q ≤ 0.05) are measured in CF453: 4,097 hepatocyte genes
(TMM log2 CPM of whole-hepatocyte pseudobulks) and 427 lipids, matched by name. The panel shows the mean male-minus-female
log2 difference of the FCG male-biased and of the FCG female-biased features on each diet. The tested quantity is half the gap
between them, so a shift of all features towards one sex cancels out. Selecting in another cohort avoids regression to the mean.

| | SD | WD | Change | p |
| --- | --- | --- | --- | ---: |
| Genes | 0.45 (0.36-0.54) | 0.30 (0.23-0.38) | -32% | 0.030 |
| Lipids | 0.48 (0.34-0.60) | 0.74 (0.67-0.82) | +56% | 0.0045 |

The result holds for genes with FCG |t| > 4 (p = 0.004), for log-normalised expression (p = 0.020) and without
triglycerides (p = 0.004).

**Text only (drawn as the right half of 5G until 24 December 2026).** Lipids with a sex difference at q ≤ 0.05 (contrasts `sex_SD` and `sex_WD`): 372 on SD (179 higher in males) and
554 on WD (361 higher in males), 258 on both.

**S19E** (5H until 16 December). Mean male-minus-female difference of all lipids in each class, for the 20 classes of old Figure 6L. The change is
significant in eight classes (BH q ≤ 0.05: TG, PI, PE, LPE, DG, LPC, PS, Cer), always towards higher levels in males. CE moves
the other way (q = 0.052).

**Test.** The diet x sex term of a linear model on one mean per mouse, as in 5B, 5C and 5E. Intervals are bootstrapped over mice
within sex and diet. Freedman-Lane permutation p values are saved beside the model p values and agree with them. The first
version of 5G shuffled the diet labels within each sex. That also shuffles the diet effect that both sexes share, which makes
the test too conservative, so it was replaced.

**S19D.** The Workflow 14 lipid model with body weight added. All 249 interaction effects keep their direction and the median
effect keeps 88% of its size, but only 70 of the 249 stay at q ≤ 0.05. Body weight differs by sex and diet and is partly a
result of the diet, so the adjusted test has less power and is a sensitivity check.

**Limits.**

- The wider lipid difference comes from the male-biased lipids (0.42 to 1.01). The female-biased lipids do not change
  (0.53 on SD, 0.48 on WD; p = 0.67).
- Genes and lipids within a set are correlated. The tests use one value per mouse, so this is accounted for, but each
  p value rests on seven mice per group.
- The expression data are from hepatocytes and the lipid data from whole liver.
- The analysis was chosen after seeing the main results and is exploratory.

## Lipid class harmonisation (18 December 2026)

See the Workflow 14 plan. Workflow 15 estimates are unchanged; only the class column of `tables/lipid_results.csv` changed.
**S19E** now shows the 18 Figure 1 classes with at least five species in CF453 (LPI, 3 species, and LPG, 1, are no longer shown)
and FA includes the 15 FAHFA species (70 lipids). BH runs over the 18 classes shown. The p values of the classes that stay are
unchanged. Nine classes now reach q ≤ 0.05: the same eight towards higher levels in males (TG, PI, PE, LPE, DG, LPC, PS, Cer) and
CE towards higher levels in females (q = 0.046, before 0.052; p = 0.023 in both). FA: p = 0.26 (FA without FAHFA 0.43).

## Re-run on the deduplicated lipidome (22 December 2026)

`cf453_sex_bias_by_diet.R` reads `cf453_direct_diet/tables/lipid_results.csv` through
`analysis_current()`, so it follows Workflow 15, but it was left out of
`scripts/runners/lipid_dedup_rerun_20261221.sh` and never re-run after Workflow 15 was. The
promoted tables still held 1,129 pre-deduplication rows keyed `WDSD_...`. Found by the lipid
intake audit (gap D), re-run and promoted; the runner now has a `fig6sbd` step.

Everything above is the re-run. The gene rows of `tables/main.csv` and `tables/sensitivity.csv`
are byte-identical, as they must be. What changed:

| Quantity | Before | After |
| --- | --- | ---: |
| FCG sex-biased lipids measured in CF453 | 454 (276 male-biased, 178 female-biased) | 427 (259, 168) |
| 5G lipids, half the gap, SD → WD | 0.484 → 0.736, +52%, p = 0.0066 | 0.477 → 0.743, +56%, p = 0.0045 |
| 5G female-biased lipids, change | +0.007, p = 0.95 | +0.050, p = 0.67 |
| 5G right, sex-different lipids | 438 SD / 657 WD / 308 both | 372 SD / 554 WD / 258 both |
| S19E classes at q ≤ 0.05 | 9 of 18 | 9 of 18, the same nine, same directions |
| S19D interaction lipids | 267, 75 surviving adjustment | 249, 70 surviving |
| `tables/body_weight.csv` rows | 1,129 | 966 |

Every conclusion the panels carry is unchanged, and the 5G lipid result is slightly stronger. Also
fixed here: `input_sha256.csv` recorded the two `analysis_current()` / `analysis_path()` roles as
absolute paths, so the promoted manifest carried the checkout's location; it now goes through
`analysis_portable_manifest()`.

## Figures S20D to S20G

Written by `scripts/reports/cf453_sex_bias_by_diet.R` together with the panels above; tables in
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_sex_bias_by_diet/tables/`.

**S20D.** The N-acyl chain axis of Figures 3J and S7D on each diet. Chain-resolved sphingolipids are
those of `scripts/core/n_acyl_chain.R`, the rule of Figure S7D; the eight chain lengths carried by at
least three species hold 91 species. The curve is the median limma t of the species of a chain length
in the Workflow 15 contrasts `sex_SD` and `sex_WD` (male minus female). The standard-diet curve has to
equal the one saved for Figure S7D, which is checked on every run. Both curves follow the FCG curve
(Spearman rho 0.88 on SD and 0.95 on WD over the eight chain lengths).

The test is that of S19E with the species of a chain length in place of the lipids of a class: the
mean male-minus-female log2 difference on each diet, bootstrap intervals over mice, and the diet x sex
term of a linear model on one mean per mouse (seven mice per sex and diet). BH runs over the eight
chain lengths. Freedman-Lane permutation p values are saved beside the model p values.

| Chain length | Species | SD | WD | Change | p | q |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| C16 | 12 | −0.60 (−0.76 to −0.43) | −0.23 (−0.31 to −0.14) | +0.37 | 0.0014 | 0.011 |
| C18 | 6 | −1.90 | −1.56 | +0.34 | 0.22 | 0.29 |
| C20 | 8 | +0.32 | +0.11 | −0.21 | 0.32 | 0.36 |
| C22 | 18 | +1.01 (0.80 to 1.22) | +1.28 (1.07 to 1.49) | +0.27 | 0.11 | 0.17 |
| C23 | 7 | −0.04 | −0.02 | +0.02 | 0.94 | 0.94 |
| C24 | 27 | −0.52 | −0.15 | +0.37 | 0.043 | 0.087 |
| C25 | 7 | −1.36 | −0.77 | +0.59 | 0.014 | 0.0497 |
| C26 | 6 | −0.89 | −0.30 | +0.59 | 0.019 | 0.0497 |

C16, C25 and C26 carry a star in the panel (q ≤ 0.05). The C16 ceramides (7 species; −0.54 on SD,
+0.01 on WD, p = 3.4 × 10−4) and the C16 sphingomyelins (4 species; −0.57, −0.36, p = 0.030) are also
tested on their own and are not part of the BH family.

**S20E and S20F.** *Cers6* and *Scd1* in the Workflow 14 gene model (`scripts/core/cf453_standalone.R::cf6_models`):
natural-log normalised expression of the pericentral and the periportal profile of each mouse, one
mean for each sex x diet x zone cell, mouse as a block, empirical Bayes with trend and robust. The
contrasts are averaged over the two zones, so that the difference between the two sex contrasts is
the diet x sex contrast of Table S33; the script checks that it reproduces the estimate, t and p saved
there. Each point is one mouse, the mean of its two zone profiles, and the group means of the points
reproduce the contrasts. The p value above each pair of boxes is the diet contrast in that sex.

| Contrast | Effect (natural log) | 95% interval | p | q |
| --- | ---: | ---: | ---: | ---: |
| Sex on SD (male minus female) | −0.67 | −0.83 to −0.50 | 1.3 × 10−10 | 2.1 × 10−8 |
| Sex on WD | −0.27 | −0.43 to −0.10 | 0.0020 | 0.035 |
| Diet in females (WD minus SD) | −0.11 | −0.28 to +0.06 | 0.19 | 0.69 |
| Diet in males | +0.29 | +0.12 to +0.45 | 0.0010 | 0.028 |
| Diet x sex | +0.40 | +0.16 to +0.63 | 0.0013 | 0.086 |

q of the four simple effects: BH over the 18,680 modelled genes, each contrast on its own. q of the
diet x sex contrast: that of Table S33, whose family is the three primary Workflow 15 contrasts of
every gene. `tables/enzymes.csv` also holds the same contrasts inside each zone, with the Workflow 14
families, and for *Sgms1*, *Scd1*, *Elovl6* and *Elovl1*. *Scd1* does not differ between the sexes
on SD (+0.02, p = 0.82) and is higher in males on WD (+0.80, q = 2.5 × 10−8). It rises on WD in both sexes (p = 4.1 × 10−8 in
females, 2.4 × 10−19 in males). `tables/enzyme_cpm.csv` gives the same genes in counts per million of the whole-hepatocyte
pseudobulk: *Scd1* 30 on SD and 154 on WD in females, 31 and 472 in males.

**S20G.** The *Scd1* lipid set of old Figure 3G in this cohort: chain-resolved TG and DG carrying a 16:1 or 18:1 chain (183 species), beside
the other chain-resolved TG and DG (96). The chain rule is `ekd_chains()` of `scripts/core/validation_enzyme_kd.R`, the one of the
knockdown test. Each lipid is measured from its mean over all the standard-diet animals and the species of a set are averaged in each
mouse. Intervals and test are those of S19E.

| Set | Male minus female, SD | WD | Change | p |
| --- | ---: | ---: | ---: | ---: |
| With 16:1 or 18:1 | +0.10 (−0.18 to 0.38) | +0.64 (0.46 to 0.83) | +0.54 | 0.0069 |
| Without | −0.23 (−0.59 to 0.17) | +0.60 (0.45 to 0.74) | +0.83 | 0.0011 |
| Difference between the sets | +0.33 | +0.04 | −0.29 | 0.034 |

The last row is the three-way set x diet x sex contrast, taken from the with-minus-without difference in each mouse.

The Western-diet shift of each set within one sex, in log2, is in the same table as `diet_female` and `diet_male`; `change` is
`diet_male` minus `diet_female` by construction and the run asserts it.

| Set | Female, WD minus SD | Male, WD minus SD |
| --- | ---: | ---: |
| With 16:1 or 18:1 | +1.69 | +2.23 |
| Without | −0.50 | +0.33 |

The rise on WD in both sexes is confined to the species that carry 16:1 or 18:1. The change of the sex difference is not: it is at least as
large in the other species.

`scd1_lipid_set_tests.csv` is the published source of every number Figure S20G prints and the Results quote. The report reads it back
through `sbd_paths()[["scd1_tests"]]`, checks each column of this run against it to 1e-8 and then draws the committed values, in the
way the *Cers6* and *Scd1* gene contrasts are read back from Table S33. A data or code change that moved a number stops the run
instead of leaving the panel and the text disagreeing.

**Limits.**

- The diet x sex contrast of *Cers6* does not pass its family (q = 0.086). The sex difference on each
  diet and the rise in males do pass theirs.
- The lipids are whole liver and the expression is from hepatocytes. Both changes are measured in the
  same mice, and no test links one to the other.
- Both analyses were chosen after the main results were known and are exploratory.
