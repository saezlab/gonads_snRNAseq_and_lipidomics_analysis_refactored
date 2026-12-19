# Workflow 39 — Within-sex gene-lipid correlations (revision control, Task 5)

## What it answers

Every edge of the Figure 3 network is a Pearson correlation across 43 FCG
animals whose dominant axis of variation is gonadal sex. A gene high in males
and a lipid high in males will correlate strongly whether or not they have
anything to do with each other. This workflow recomputes all 636,732 edges
within each sex and as a partial correlation adjusting for gonadal sex, splits
each edge's covariance into between-sex and within-sex parts, and rescores the
Figure 3F and S14E validations against each version of the network.

It changes no manuscript panel and no supplementary table.

## Running it

From the repository root:

```
Rscript scripts/workflows/39_within_sex_gene_lipid_correlations.R \
  --output=results/revision_controls/task05_within_sex_correlations \
  [--threshold=0.65] [--near-zero=0.2]
```

## What is recomputed, and what is not

The edges are the tracked ones. The gene and lipid rosters come from the
published network and only the coefficient is recomputed, from the same two
tracked matrices Workflow 04 used: the hepatocyte pseudobulk `scaled_RNA` split
files and the cleaned FCG lipid table. The pooled recomputation must return the
published coefficient to within 1e-10 or the run stops, so the within-sex
numbers are the same quantity measured in a subset rather than a
reimplementation.

Four coefficients per edge: pooled (43 animals), female (21), male (22), and
partial (43, both variables residualised on the gonadal-sex indicator, which
for a binary covariate is the sex-adjusted correlation). Edges whose gene has no
variance inside a stratum are carried as missing and counted, never dropped.

## The Figure 5 zonal networks

They are not recomputed, because they are built inside one gonad type and one
zone already (`scripts/core/engines/05_zonation_analysis_legacy.R`), so they are
within-sex by construction. The workflow checks that claim rather than asserting
it, by recomputing `cormat_ova_central` from the tracked zone pseudobulk counts
over the 21 ovaries-pericentral animals alone.

**Correction, 19 December 2026.** An earlier version of this plan recorded a
repository gap here, on the grounds that the zonal networks were built from
`data/RNA/scaled_RNA_zonation.csv`, which is absent. That was wrong, and
Workflow 39b withdraws it. The literal string at
`scripts/core/engines/05_zonation_analysis_legacy.R` line 83 is a template that
`zmu_runtime05` in `scripts/core/zonation_update_fcg.R` rewrites to the input
directory before sourcing the engine; the matrix itself is tracked at
`data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv` and is also regenerated
from the tracked pseudobulk transport. Workflow 39b recomputes all 21,318
published `cormat_ova_central_full` weights from that tracked matrix and
reproduces them exactly (max absolute difference 1.17e-15, r = 1.000000). The
r = 0.981 that this workflow reports is the agreement of a *different*
normalisation — zone pseudobulk counts rather than the scaled matrix — and is a
property of the substitute used here, not of the repository.

## Decision rule, fixed before any result

The pooled network rests on shared sex bias rather than within-sex coupling if,
over the edges the published network would display (pooled |r| >= 0.65), **both**
the median |within-sex r| is below 0.30 **and** fewer than 25% of those edges
keep |r| >= 0.65 in both sexes. If only one holds the result is reported as
mixed. Neither threshold was revised after the numbers were seen.

## Reading the numbers fairly

The summary reports, for each stratum, the median |r| that stratum's sample size
produces under independence. Without it a within-sex median is easy to read as a
weakened signal when it is in fact the noise floor: 21 and 22 animals give a
floor near |r| = 0.15.

## Result

The verdict is shared sex bias on both criteria. The matched-lipid ULM of
Cyp2c38 falls from -4.27 to null against every within-sex and sex-adjusted
network, Cyp2b9 reverses sign, and Cyp2d9 — the arm the paper reports as failed
— scores strongly in all three. The Task 5 section of
`results/revision_controls/REPORT.md` gives the full tables and a drafted
paragraph that states the co-regulation reading as a result.

## Outputs

`reproduction_check.csv`, `edge_coefficients.csv.gz` (one row per edge: four
coefficients and the covariance split), `stratum_summary.csv`,
`undefined_edges.csv`, `class_summary.csv`, `ulm_validation_by_network.csv`,
`zonal_network_check.csv`, `all_statistics.csv`, `Task5_within_sex.pdf`,
`input_inventory.csv`, `sessionInfo.txt`.
