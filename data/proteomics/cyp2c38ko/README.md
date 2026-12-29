# Cyp2c38 hetKO liver proteomics

Liver proteomes of 32 mice, the same mice as the lipidomics in
`data/metabolomics/cyp2c38ko_liver_20260609_*.csv`. DIA-NN, gene-level maxLFQ,
proteomics facility project P4562.

| File | What it is |
|---|---|
| `cyp2c38ko_liver_proteomics.csv` | 8,999 proteins. Annotation, the facility's KO versus WT statistics in each sex, then one column of maxLFQ intensity per mouse. |
| `cyp2c38ko_liver_samples.csv` | One row per mouse: sample name, sex, genotype, and the label used in the organ-weight records. |

Samples have the same names, in the same order, in the proteomics and the
lipidomics: `Cyp-11_M-KO` is mouse 11, male, hetKO. There are 8 female WT
(`F-Ctrl`), 8 female hetKO, 7 male WT and 9 male hetKO.

An intensity of 0 means not detected. CYP2C38 is not detected in Cyp-16, Cyp-28 and
Cyp-32. The statistics are blank for proteins the facility did not test.

Cyp-11 and Cyp-12 were told apart from the data: PLIN2 protein against the
triglyceride fraction, and the match of the whole proteome to the lipidome. Both are
male hetKO, so no group comparison depends on it.

`wp1_pairing_protein()` in `scripts/core/cyp2c38_protein_pairing.R` filters (at least 2
razor peptides; detected in at least 75% of one group) and quantile-normalises, which
reproduces the facility's 8,349 normalised proteins.
