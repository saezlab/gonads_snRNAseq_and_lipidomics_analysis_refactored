# Cyp2c38 hetKO organ weights of the omics mice (Figure S11A)

Workflow 19 (`--cohort=phenotype`, [cohort_panels_phenotype.R](../../../../scripts/reports/cohort_panels_phenotype.R))
plots body weight, liver weight and liver weight as a percentage of body weight
for the 32 mice whose liver went to the lipidomics and proteomics of Figure 3H-K:
8 wild-type and 8 hetKO females, 7 wild-type and 9 hetKO males. Within each sex
the genotypes are compared by two-sided Wilcoxon rank-sum tests (nominal p).

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=phenotype --input=. \
  --organ-weights=data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv \
  --omics-key=data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv --output=<fresh folder>
```

`--omics-key=all` renders the earlier whole-cohort version (53 records: 13 and 13
females, 14 and 13 males).

## Joining the organ records to the omics mice

The organ-collection table (`data/phenotyping/cyp2c38ko/`) holds two batches. Its
first 32 rows (batch 1) are the 32 mice of the CSB327 sample key
(`data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv`); no batch-2 label occurs
in the key. Two discrepancies between the tables are resolved in code, with asserts:

- Rows 4 and 8 both carry label 19 and no row carries label 20. Both rows are male
  hetKO in both tables, so the plot does not depend on which is which. Row 4 is
  label 20 (Cyp-8) and row 8 is label 19 (Cyp-4): the sample sheet of laboratory
  notebook entry CSB327 lists weights and time of death per label, and all 32 rows
  match it one to one. Until 24 December 2026 the two were the wrong way round.
- Labels 23, 24 and 27 have opposite genotypes in the two tables (organ table:
  23 WT, 24 hetKO, 27 WT; key: 23 hetKO, 24 WT, 27 hetKO). The key is used because
  the CSB327 sample sheet gives the same genotypes and the proteomics agrees with it: every female hetKO in the key has less CYP2C38 than
  every female wild type, and Cyp-11 (label 27) sits at the male hetKO level
  (`data/proteomics/cyp2c38ko/README.md`). The organ table's genotypes would give 8
  and 8 males instead of the 7 and 9 of the omics design. `FigureS11A_collection_records.csv`
  lists both genotypes per mouse (`collection_genotype`, `key_genotype`).

## Results

| Measure | Sex | n +/+ | n +/− | median +/+ | median +/− | p |
| --- | --- | --- | --- | --- | --- | --- |
| Body (g) | Female | 8 | 8 | 21.04 | 20.08 | 0.23 |
| Body (g) | Male | 7 | 9 | 27.29 | 26.43 | 0.54 |
| Liver (g) | Female | 8 | 8 | 1.111 | 1.050 | 0.65 |
| Liver (g) | Male | 7 | 9 | 1.375 | 1.390 | 0.84 |
| Liver/body (%) | Female | 8 | 8 | 5.19 | 5.28 | 0.51 |
| Liver/body (%) | Male | 7 | 9 | 5.04 | 5.26 | 0.61 |

Files: `FigureS11A_points.csv`, `FigureS11A_wilcoxon.csv`,
`FigureS11A_collection_records.csv`, `input_sha256.csv`.
