# 17 December 2026: Figure S14A regenerated (since 804d6f0)

For Aurélien. One commit added to the open pull request from `james/first-submission-style`. It closes the open item on
Figure S14A in the two earlier notes of this date.

- The C24 arm is now labelled C24:1 ceramide, the species that was applied.
- The counts now equal Table S21: 1,726 genes for C22:0 (the old panel said 1,725) and 2 for C16:0 (it said 3). The old panel
  predated the 12 December refresh of that table.
- No table or script changes. The run reproduces Table S21 exactly.

Details: [correction note](../corrections/2026-12-17_c24_ceramide_arm_mislabelled.md), addendum.
To reproduce:

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays --panels=S14A \
  --csb335=data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb335.tsv \
  --csb335-metadata=data/RNA/primary_hepatocytes/salmon/coldata_JC_20261024.csv --output=results/runs/NAME
```
