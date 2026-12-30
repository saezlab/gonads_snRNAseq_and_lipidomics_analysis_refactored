# Workflow 55 - do the Four Core Genotypes results recur in the other cohorts of the paper?

## Why

Four Results sentences state that a Four Core Genotypes (FCG) result recurs in independent
adult cohorts: the lipid sex effect, the gene expression and transcription factor program, the
enzyme-level bias, and zonation with its sex dependence. This workflow computes every one of
those comparisons from repository data, with the feature sets and thresholds fixed from FCG.

## Decision rules, fixed before any cohort was read

- **Feature sets come from FCG only**, at the manuscript's own threshold, BH FDR < 0.05
  (lipids: FDR <= 0.05, the 648 of Table S1). A second, strong set at the manuscript's
  |t| > 5.4 is reported for genes and zonation. No threshold is tuned on a cohort.
- **Direction agreement** is the share of matched FCG-biased features whose cohort effect has
  the FCG sign. Its chance level is the mean over relabelled samples, near 50%, with the
  2.5-97.5% range drawn, because correlated features make that range far wider than a binomial.
- **p values permute samples, never features.** Every relabelling of the sex labels is
  enumerated within the cohort. For zonation within one sex the zone labels are swapped within
  mouse. p is the share of relabellings that agree at least as well as the data, one-sided,
  so its floor is one over the number of relabellings.
- **Correlation** is Pearson over all matched features: log2 fold change for lipids, moderated
  t for genes and proteins (the FCG gene effect is in SD units, so only t is comparable).
- **A cohort is left out only for lack of data**, and `cohorts.csv` states which.

## Cohorts

| cohort | what it is | lipids | genes | zonation |
|---|---|---|---|---|
| B6 38 wk | CSB343, C57BL/6J, 38 weeks, 6 M 6 F | yes | no data | no data |
| *Cyp2c38* WT | wild-type controls of the hetKO cohort, 7 M 8 F | yes | proteome only | no data |
| *Pnpla3* WT | wild-type controls of the hetKO cohort, 5 M 7 F lipids | yes | saved contrasts | interaction only |
| GDX sham | sham arm of the gonadectomy cohort, 10 weeks, 6 M 6 F | yes | yes | yes |
| Sorted hepatocytes | TFN29, 5 M 5 F, pericentral and periportal fraction of each | yes | yes, bulk RNA | yes |
| CF453 SD, CF453 WD | F1 hybrid (castaneus x C57BL/6J), 38 weeks, 7 M 7 F per diet | yes | yes | yes |
| TMT | bulk liver proteome of wild-type mice, 6 M 6 F | - | protein | - |

CF453 answers a question about background and diet, and is labelled so. Postnatal day 14 is
not adult (Figure S5A). Xenium measured a panel chosen for FCG sex bias (Figure 2F-G). The
published 3-month multiome is compared elsewhere (`ncb_young_multiome_crossval.R`).

## Methods

RNA: counts summed per mouse, `filterByExpr`, TMM, `voom`, `limma` with sex as the only term.
Proteomes: the normalisations of Workflows 02 and 53, unchanged, and the saved fits must
reproduce. Lipids: features passing QC CV <= 30% and measured in every sample, on log2 TIC, named
through the Workflow 50 crosswalk. Zone effects: per-mouse periportal minus pericentral log2 CPM,
`limma-trend`; the published marker genes that define the zones are removed. Transcription factor
activity: univariate linear model score on the t statistics, as `decoupleR::run_ulm`
(asserted equal), regulons of at least 20 targets, CollecTRI with the curated ESR1 and AR sets.
Enzymes: 324-gene panel, Fisher's exact test on BH FDR < 0.05 calls, on each layer's own universe
and on the genes shared by all layers; and a threshold-free version, the probability that a panel
enzyme has a larger |t| than another gene, tested by permuting samples.

## Inputs outside the repository

`../misc/data/metabolomics/lipid_crosswalk.csv` (Workflow 50), as every other lipid comparison.

## Outputs

`results/current/<section>/cross_cohort_conservation/`: 01 lipids, 02 genes, 03 enzymes, 04
zonation; each a summary table and the per-feature table behind it. `cohorts.csv` is in 01.
Panels: S1I (lipids), S5F (genes), S7C (enzymes) and S17A (zonation), drawn by
`scripts/reports/cross_cohort_conservation_panels.R`.

## Limits

- All cohorts but FCG are intact males against intact females, so gonadal and chromosomal sex
  coincide in them. They replicate a sex effect, not its gonadal attribution.
- *Pnpla3* genes come from saved contrasts without per-mouse data, so they carry no permutation p.
- Zones in the nucleus cohorts are assigned from expression; sorted fractions are assigned by
  surface markers and are the independent test.
