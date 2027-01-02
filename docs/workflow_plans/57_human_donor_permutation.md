# Workflow 57 · Donor-level test of the human–mouse agreement

Workflow 19 reports the share of mouse sex-biased genes (|t| > 5.4) that keep their direction in human
hepatocytes (Figures S6F and S6H, Table S14), and the rank correlation of the two sets of t-statistics (Figure S6E).
Its binomial p value treats every gene as an independent observation. Genes are co-regulated: when the sex labels
are shuffled between donors, the agreement itself moves by tens of percentage points. The unit of replication is the
donor, and [Workflow 57](../../scripts/workflows/57_human_donor_permutation.R) tests at that level.

## Method

- **Model.** The Workflow 19 fit, called from `scripts/reports/cohort_panels_human.R`: edgeR TMM, `voom` and
  `duplicateCorrelation` twice with the donor as block, sex-by-zone means, at least 20 nuclei per donor and zone.
- **Null.** Sex labels are permuted between whole donors, the two zones of a donor moving together, and the whole fit
  and every statistic are recomputed.
  - Donors aged 50 or younger (9 female, 4 male): all 715 relabellings, an exact test.
  - Donors older than 50 (11 female, 11 male): 1,000 random relabellings of 705,432.
- **Positive control.** Pericentral and periportal profiles are swapped at random within a donor (1,000 draws), which
  tests the agreement in zonation.
- **p values.** One-sided: relabellings at least as high as observed. Two-sided: at least as far from 50% (agreement)
  or from zero (correlation). The panels print the two-sided value. The observed labelling counts as one draw.

## Results

Run on 1 January 2027, seed 20270101. The observed values reproduce Table S14 exactly.

| Donors | Contrast | Genes | Agreement | 95% of relabelled donors | p, one-sided | p, two-sided |
| --- | --- | --- | --- | --- | --- | --- |
| ≤50 y | Overall | 855 | 59.1% | 35.7–62.3% | 0.11 | 0.28 |
| ≤50 y | Pericentral | 884 | 65.2% | 31.4–66.1% | 0.048 | 0.15 |
| ≤50 y | Periportal | 663 | 54.0% | 37.9–61.4% | 0.30 | 0.63 |
| >50 y | Overall | 845 | 57.4% | 38.3–61.4% | 0.14 | 0.26 |
| >50 y | Pericentral | 873 | 51.4% | 34.7–65.3% | 0.46 | 0.89 |
| >50 y | Periportal | 654 | 58.1% | 40.4–59.9% | 0.063 | 0.13 |

| Donors | Mouse contrast | ρ | 95% of relabelled donors | p, one-sided | p, two-sided |
| --- | --- | --- | --- | --- | --- |
| ≤50 y | Gonadal | 0.16 | -0.19 to 0.16 | 0.043 | 0.12 |
| ≤50 y | Chromosomal | 0.01 | -0.11 to 0.12 | 0.44 | 0.91 |
| ≤50 y | Gonadal minus chromosomal | 0.15 | -0.20 to 0.19 | 0.076 | 0.17 |
| >50 y | Gonadal | 0.04 | -0.18 to 0.19 | 0.36 | 0.70 |
| >50 y | Chromosomal | 0.02 | -0.11 to 0.11 | 0.34 | 0.76 |
| >50 y | Gonadal minus chromosomal | 0.02 | -0.23 to 0.23 | 0.47 | 0.88 |

Zonation, positive control: 59.9% of 2911 genes, 95% of swapped draws 41.1–59.2%, p = 0.021.

The direction is the expected one, but with four male donors no agreement in sex bias is distinguishable from
relabelled donors. The gene-level p values of `TableS14_concordance_summary.csv` (`p_binomial`) and the McNemar test of
`TableS14_age_comparison.csv` are kept as descriptive output only and must not be quoted as evidence.

## Run

```sh
# 12 parts of 15 cores, about 15 minutes; then the summary, about 2 minutes
Rscript scripts/workflows/57_human_donor_permutation.R --part=1/12 --draws=DRAWS --cores=15
Rscript scripts/workflows/57_human_donor_permutation.R --summarise --draws=DRAWS
```

`--output=DIR` redirects the two CSVs. Workflow 19 reads the summary for Figures S6F and S6H and stops if the
agreement it tested is not the one drawn.
