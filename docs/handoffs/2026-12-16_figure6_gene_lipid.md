# Figure 6: gene-lipid associations on both diets

Written 16 December 2026 for Aurélien, before the next push of `james/first-submission-style`.

## Why

The figure should cover gene-lipid associations that depend on diet and those that do not, resolved by sex and zone, and fill
the page. Your gene sets, correlations and diet-sensitive examples are unchanged.

## What changed

| Panel | Before | Now |
| --- | --- | --- |
| 6H | Lipid classes (now S24D) | Tracked genes (6I before), wider |
| 6I | Tracked genes | New: agreement of the correlations between diets |
| 6J | Class heatmap, two blocks | Same values, one block of four rows |
| 6K | Correlation trajectories of the diet-sensitive links | The same links as networks, beside links that are the same on both diets |
| S24E | | New: agreement with the Figure 3 and Figure 5 associations of the FCG cohort |

The earlier 6K view is still drawn by `scripts/reports/cf453_manuscript_panels.R` (`Trajectories6K`).

## Please check

- In three of four sex-and-zone blocks the correlations agree between diets more than by chance (q = 0.033). The agreement is
  weak (r about 0.15), and the male blocks depend partly on one mouse.
- No block changes between diets more than by chance, so the text should call the diet-sensitive links candidates.
- The Figure 5 links are not reproduced within one sex in this cohort. This bears on the wording for Figure 5 as well.

Method and numbers: [workflow 16 plan](../workflow_plans/16_cf453_diet_rewiring_figure6.md#figures-6i-6j-6k-and-s24e-16-december-2026).
Script: `scripts/reports/cf453_gene_lipid_stability.R`.
