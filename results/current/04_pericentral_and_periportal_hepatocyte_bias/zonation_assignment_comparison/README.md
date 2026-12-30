# Score-based versus two-marker zonal assignment, three cohorts

Outputs of the assignment comparison run by James on the per-nucleus exports in
`data/cohorts/<cohort>/zonation_score_per_nucleus.csv.gz` (`sessionInfo.txt` in
each folder records the R session). Imported on 12 December 2026 from
`fcgl_paper/{fcg,gdx,wdsd}_sci/zonation_assignment_comparison/`; `cf453/` is the
`wdsd_sci` cohort. Provenance: `docs/provenance/offrepo_data_import_20261212.csv`.

| File | Content | Manuscript / letter |
| --- | --- | --- |
| `A1_crosstab.csv` | nuclei by original vs score-based call | 84.9% vs 67.3% assigned; 93.2% agreement |
| `A2_transitions_by_group.csv` | net reassignment per group | GDX: 4.2% intact female, 2.2% intact male, 2.3% / 2.7% gonadectomised |
| `A3_per_sample_proportions.csv`, `A3_group_summary.csv`, `A3_pairwise_tests.csv` | per-mouse zone proportions and Wilcoxon tests | Figure 5A among assigned nuclei (+4.2 points, p = 0.003); GDX +2.7 (p = 0.59) and CF453 −2.3 (p = 1.00); two-marker +13.2 and +10.9 |
| `B1_contrast_comparison.csv`, `B1_per_gene_tstats.csv.gz` | gene-level t statistics under both assignments | r = 0.99 (FCG), r ≥ 0.97 (GDX, CF453); Table S23 |
| `B2*`, `B3*` | zonation agreement and gonadal/zonation gene overlap (FCG B3: 73.5% original, 73.2% score; not the 72.4% / 65% quoted in the letter, whose source is not in this folder) | — |

The `B1` tables are rebuilt by `Rscript scripts/reports/zonation_assignment_contrasts.R` from the two-marker and
score-based pseudobulk counts under `data/RNA/pseudobulk_csv/`. For CF453 both sides use the reprocessed cohort.

`cohort_meta_analysis.csv` is written by
`scripts/reports/zonation_cohort_meta_analysis.R` from the three
`A3_per_sample_proportions.csv` files: fixed effect +3.0 points (p = 0.013),
random effects +2.0 points (p = 0.33), I² = 50%, 73% of the weight on FCG.
