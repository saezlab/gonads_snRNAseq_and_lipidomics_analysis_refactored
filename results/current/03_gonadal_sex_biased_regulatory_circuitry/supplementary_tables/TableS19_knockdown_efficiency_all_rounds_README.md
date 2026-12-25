# Table S19: which ULM convention the `ulm_score` column holds

`ulm_score`, `ulm_p` and `ulm_q` are the **matched-lipid** ULM, and the
`ulm_convention` column says so on every scored row. `decoupleR::run_ulm()` is run
over only those lipids the in vivo network assigns to the knocked-down gene, each
weighted by its in vivo correlation. This is the statistic Figure S14E (Cyp2d9) and
Figure 3G (Cyp2c38) plot. It is computed by `fig3fg_matched_ulm()` in
`scripts/core/validation_fig3fg.R`, and extended to every arm of every lipidomics
round, each against the network its round was drawn from, by
`scripts/core/validation_all_round_concordance.R`.

The repository holds a second, equally live convention, the **whole-matrix** ULM:
the same fit is run over the entire knockdown lipid matrix, with every lipid the
network does not match carried at a weight of zero. Figure 5F prints a whole-matrix
score, and `TableS9_global_knockdown_ULM.csv` (Table S18) holds the whole-matrix
scores for the April round.

The two conventions give different numbers for the same arm. **Neither is stale.**
For Mtmr11 in the 2025-04-23 round, against the prespecified male periportal network:

| Convention | Lipids in the fit | Score | p |
| --- | --- | --- | --- |
| matched-lipid — this table | 325 matched lipids | −7.19 | 4.5e−12 |
| whole-matrix — Figure 5F | the same 325, within a 554-lipid background at weight 0 | −6.65 | 7.2e−11 |

The whole-matrix pair is written by `scripts/core/zonation_update_fcg.R` to
`results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg07/Mtmr11_male_PP_prespecified_ULM.csv`.

A third ULM convention exists in the repository for **TF regulon** activity:
`decoupleR::run_ulm()` over CollecTRI-derived regulons, scoring a gene statistic
rather than a lipid one (`scripts/reports/rxra_regulon_activity.R`). It never applies
to this table, and the three must not be conflated.

Rows with no `ulm_score` carry no `ulm_convention`. Their `lipid_outcome` says why:
"not in network", "too few matched lipids", "not validated" or "no lipidomics".
