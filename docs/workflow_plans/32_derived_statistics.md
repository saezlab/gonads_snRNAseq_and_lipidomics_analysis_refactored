# Workflow 32 · Derived manuscript statistics

Some numbers in the manuscript and the response letter are not written by the
workflow that fits the data. They are tests, intervals or counts computed from
its saved output. [Workflow 32](../../scripts/workflows/32_derived_statistics.R)
computes them from the tracked results, so each one has code and a saved value:

```sh
Rscript scripts/workflows/32_derived_statistics.R --output=results/runs/workflow32_derived_statistics
```

It uses base R plus edgeR (TMM normalisation) and reads no RDS object. Each row of `derived_statistics.csv`
gives the claim, the statistic, its value, the tracked source file and a note.
The promoted copy is in
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/derived_statistics/`.

| id | Claim | Result of the 25 December 2026 run |
| --- | --- | --- |
| `fig5a_zonation_r` | Figure 5A: male and female zonation biases correlate, r = 0.78 across 20,123 genes, p < 1e-300 | r = 0.7805, n = 20,123, log10 p = −4106 (p underflows, so it is reported on the log scale) |
| `human_fisher_z` | Human: the gonadal ρ in donors ≤ 50 y and > 50 y do not differ, Fisher z p = 0.76 | ρ 0.1561 (13 donors) vs 0.04288 (22 donors), z = 0.2931, **p = 0.769** |
| `fig6c_retention_ci` | Figure S20C: 33 of 40 selections retained, 95% CI 68–91% | Wilson 68.1–91.3% (Clopper–Pearson 67.2–92.7%) |
| `fig6_diet_by_sex` | Discussion: under Western diet the lipidome was remodelled more strongly in males | 698 lipids change in males and 722 in females (q ≤ 0.05); median \|log2 effect\| 1.01 vs 1.06; of the 249 interaction lipids, 221 respond more positively in males, but only 118 have the larger absolute effect in males (131 in females) |
| `fig6d_bootstrap` | old Figure 6L legend: bootstrap intervals from 999 resamples; every interval includes zero | 999 requested, 999 defined per context; 108 of 108 intervals include zero |
| `hepatocyte_receptor_cpm` | Letter, Reviewer 1 point 2: Nr2f1, Nr4a2 and Vdr (0.07, 1.23, 0.46 CPM) and the lyso-PS receptors Gpr34, P2ry10 and Gpr174 (0.001, 0.020, 0.005 CPM) are absent or barely expressed in primary hepatocytes | TMM CPM per delivery, all wells and control wells. Lyso-PS receptors in CSB335 (all wells): 0.001, 0.021, 0.004. Nr2f1 0.08–0.17, Nr4a2 0.69–2.72, Vdr 0.35–0.82 depending on delivery and wells; the letter's 0.07 / 1.23 / 0.46 are the mean CPM of the four non-targeting control wells of the April 2025 round (`results/causal_modelling/factor1_ko_validation_targets/expression_audit/gene_expression.csv`, `historical_culture_control_mean_CPM`), which this workflow does not recompute |
| `liver_celltype_receptor_cpm` | Letter, Reviewer 1 point 2: P2ry10 22.5, Gpr174 40.1 and Gpr34 3.18 CPM in hepatic immune cells | 22.5, 40.1 and 3.18 (mean per-mouse pseudobulk CPM); 0.10–0.14 in hepatocytes |
| `p14_nuclei` | Methods: P14 sci-RNA-seq of 3 male and 3 female mice, 94,535 nuclei | 6 mice, 3/3 by chrY and Xist, 94,535 post-QC nuclei (sum over `data/cohorts/p14/sex_assignment.csv`) |

`human_fisher_z` moved on 24 December 2026, when `ea4dd71f` re-ran Workflow 32 over the
Table S14 re-export of `49d73e9d` (limma 3.68.5): ρ 0.1568 → 0.1561, 0.04212 → 0.04288,
z 0.2968 → 0.2931, p 0.767 → 0.769. `derived_statistics.csv` followed and this table did not,
until 25 December 2026. Every other row above is unchanged since 23 December.

The claim column transcribes the manuscript. `human_fisher_z` transcribes it as
**p = 0.76**, where the computed 0.769 rounds to 0.77, and `ea4dd71f`'s own message quotes the
sentence as "Fisher z p = 0.77". One of the two is wrong and the manuscript decides which;
the transcription is left as it stands until then.
