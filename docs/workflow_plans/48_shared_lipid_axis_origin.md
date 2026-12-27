# Workflow 48 — origin of the si-Mtmr11 / si-Cyp2d9 shared lipid axis

## Why

The revised manuscript concedes that the si-Mtmr11 lipid response is "not specific
to the Mtmr11 network": the same knockdown shifts 131 of the 173 sex-polarised
zonation networks, and the Mtmr11 network is moved at least as hard by si-Cyp2d9
(−7.52 against −6.65, Workflow 35). Before that concession is framed as convergent
biology, three technical explanations have to be excluded, and the "131 of 173"
figure needs a null it has never had.

Supporting role: Reviewer 2 point 5 and the Figure 6F / S17 knockdown claims. This
workflow produces no manuscript panel; it is a revision control, like 35–47.

## Inputs

| File | Supplies | Tracked |
|---|---|---|
| `results/current/03_.../in_vitro_validation/knockdown_t_table.csv` | round-2 lipid limma t, 554 lipids × 5 arms | yes |
| `data/metabolomics/transfections_hepatocytes_20250423/transfections_hepatocytes_20250423_lipids.csv` with `data/metabolomics/lipid_crosswalk.csv` | round-2 per-replicate abundances, 577 lipids × 24 wells, read through the Workflow 50 crosswalk | yes |
| `results/current/01_.../supplementary_tables/TableS1_FCG_lipids_as_run.csv` | in vivo FCG lipid t, including Testes vs Ovaries (repointed 25 December 2026 from the pre-deduplication `lipidomic/tval_full_df.csv`) | yes |
| `data/RNA/primary_hepatocytes/sirna_duplexes.csv` | the 11 Silencer Select duplexes | yes |
| `results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv` | per-gene 3'UTR length and seed match, 11 duplexes | yes (derived, Workflow 45) |
| `results/current/03_.../knockdown_shared_response/FigureS10A_classifications.csv.gz` | per-gene log2FC and BH FDR, five April arms | yes |
| `results/current/05_.../supplementary_tables/TableS13_selected_zonation_genes.csv` | the 173 zonation genes and their contexts | yes |
| `results/current/05_.../fcg05/networks/cormat_*_full_SIF.csv` | the four context networks | yes |
| `results/current/05_.../fcg07/zonation_network_validation_scores.csv` | tracked decoupleR ULM, for the reproduction check | yes |
| `results/revision_controls/task04_target_expression_gate/arm_table.csv` | per-arm target CPM and knockdown depth | yes (derived, Workflow 38) |
| `results/revision_controls/task04_target_expression_gate/round1_lipid_fits.csv` | round-1 lipid limma fits, both March rounds | yes (derived, Workflow 38) |

Everything is tracked; the workflow is reproducible from the repository alone.

**A gap that is recorded, not filled.** The round-2 lipidomics carries no extraction
batch, no plate or well position and no MS injection order anywhere in the
repository — the tracked matrix names condition and replicate only, and
`assay_source_data` holds facility workbooks for 19 and 25 March but none for
23 April. The three tests that need those fields are written to
`all_statistics.csv` with value `NA` and the detail "NOT RUN", never approximated.

## Plan and decision rules, fixed before any result was printed

- **Q1 seed.** Guide = antisense; seed = positions 2–8; site = its reverse
  complement. Decide against biology if si-Mtmr11 and si-Cyp2d9 share a 7mer seed,
  or 6 of 7 contiguous bases, **or** if either arm's arm-specific-down gene set is
  enriched (Fisher one-sided p < 0.05) for the other duplex's site, on Workflow 45's
  universe and arm-specific definition.
- **Q2 batch.** Decide against biology if the si-Mtmr11 / si-Cyp2d9 lipid
  correlation falls below **r = 0.5** when the replicate/plate block is taken out,
  either by fitting within replicate or by blocking in limma. *The rule did not fix
  whether the within-replicate arm is summarised by its minimum or its median; both
  are reported and the ambiguity is declared in `SECTION.md`.*
- **Q3 duplex.** Informative **only if** the two Mtmr11 rounds used different
  duplexes. If the same duplex was used, round-to-round agreement cannot discriminate
  a seed artefact and is reported as reproducibility only. Stated in advance so a
  high agreement cannot be read as evidence it is not.
- **Q4 networks.** Report percentiles and a permutation null, not a verdict. Two
  nulls, 10,000 draws each: free permutation of the lipid labels, and permutation
  within harmonised lipid class (conservative). The ULM is the closed-form
  reimplementation from Workflow 35 and must reproduce the tracked decoupleR scores
  to better than 1e-6 or the run aborts.

## Outputs

In `results/revision_controls/task48_shared_lipid_axis/`:

| File | Contents |
|---|---|
| `SECTION.md` | the written answer, every number footnoted to its file |
| `all_statistics.csv` | all 89 statistics, one row each, with source file |
| `input_inventory.csv` | every input read, with byte size |
| `duplex_seeds_recomputed.csv` | the 11 seeds and sites, recomputed in base R |
| `seed_identity_matrix.csv` | 11 × 11 identical bases out of 7 |
| `cross_seed_enrichment_with_ci.csv` | 5 arms × 11 duplex seeds, OR with 95% CI |
| `batch_within_replicate.csv`, `batch_models.csv` | the Q2 correlations |
| `round1_arm_correlations.csv` | 7 × 7 between-arm r, 25 March round |
| `network_ranks_mtmr11.csv` | all 173 networks, ULM and p for both arms |
| `permutation_null_counts.csv` | 20,000 draws, both nulls |
| `figure_panel_a_source.csv`, `figure_panel_b_source.csv` | figure source data |
| `Task48_shared_axis.pdf` | the two-panel figure |

## Result

Seed artefact and batch effect are both excluded. The axis is real and reproducible
but belongs to **transfection**, not to Mtmr11 or Cyp2d9: in the 25 March round,
duplexes against Abcb1a, Kitl and Mindy3 produce the same saturation axis, and
si-Mindy3 correlates with si-Mtmr11 at r = 0.88. The 173 "networks" share one
325-lipid membership set exactly (one distinct set; effective 5.69 independent
networks), so 131 of 173 is far beyond any permutation null yet is not 131
independent findings. Full argument and figures in `SECTION.md`.

## Dependencies and vulnerabilities

- Depends on Workflows 35 (network and ULM definitions), 38 (round-1 fits, target
  expression) and 45 (seed-match matrix). It recomputes rather than copies: the ULM
  is checked against the tracked decoupleR scores and the seeds against Workflow 45.
- **Vulnerable to the lipid name vocabulary.** The in vivo and in vitro tables are
  matched on the canonical name; a change to `wp1_canonical_lipid()` would change
  the 325 matched lipids. The count is printed, never assumed.
- **Vulnerable to the round-2 metadata gap.** Should the facility supply the
  injection order for 23 April, the three NOT RUN tests become runnable and the Q2
  answer should be revisited; the replicate block is a proxy for the plate, not for
  within-run drift.
- The permutation null is a null for the *count* of networks at p < 0.05, not for
  any individual network's score; Workflow 35 holds the per-network null.

## Note, 25 December 2026: the numbers above moved with the lipid deduplication

This plan was written against the 1,254-lipid FCG matrix and kept those figures after
the 21 December deduplication (1,254 → 1,069) and the re-runs that followed. Every number
outside the prespecified decision rules, which are untouched, is now read from the tracked
outputs:

| what | was | is | read from |
| --- | --- | --- | --- |
| networks shifted by si-Mtmr11 at p < 0.05 | 133 of 173 | **131 of 173** | `fcg07/zonation_network_validation_scores.csv` (si-Cyp2d9 139, si-Cyp2b9 87, si-Sult3a1 102, si-Cyp2c38 35) |
| the Mtmr11 network, si-Cyp2d9 against si-Mtmr11 | −7.66 / −6.79 | **−7.52 / −6.65** | the same file, `condition` cyp2d9 and mtmr11 on `source` mtmr11 |
| shared lipid membership set | 345 | **325** | `task48_shared_lipid_axis/network_ranks_mtmr11.csv`, `n_lipids_in_set` on all 173 rows |
| effective independent networks | 5.8 | **5.69** | `task48_shared_lipid_axis/all_statistics.csv`, participation ratio of 173 |
| lipids matched to the in vivo sex axis | 345 | **325** | the same file, "lipids matched to the in vivo gonadal sex axis" |
| r, si-Mindy3 against si-Mtmr11 | 0.87 | **0.88** (0.8787) | `task48_shared_lipid_axis/round1_arm_correlations.csv` |

The "345" of the Result section and the "345" of the vulnerabilities were two different
quantities that happened to agree before the dedup. Both are now 325, but for different
reasons: the membership set went to 325 with the 22 December re-run, and the matched set
followed on 25 December, when the workflow's last pre-deduplication input -- the in vivo
FCG t table, which was still `lipidomic/tval_full_df.csv` at 1,254 features -- was
repointed to `supplementary_tables/TableS1_FCG_lipids_as_run.csv` at 1,069 and the
workflow re-run. The matched set fell 331 -> 325; the six names lost are the
sum-composition PCs Workflow 49 merged, PC(34:3), PC(36:6), PC(37:2), PC(38:1),
PC(38:2) and PC(42:6). The eight premise statistics moved with it:

| premise statistic | at n = 331 | at n = 325 |
| --- | --- | --- |
| Spearman rho, si-cyp2b9 vs in vivo gonadal lipid t | +0.1931, p = 4.21e-4 | **+0.1943, p = 4.38e-4** |
| Spearman rho, si-cyp2c38 | +0.1903, p = 5.09e-4 | **+0.2008, p = 2.77e-4** |
| Spearman rho, si-cyp2d9 | +0.0219, p = 0.691 | **+0.0297, p = 0.593** |
| Spearman rho, si-sult3a1 | +0.0410, p = 0.458 | **+0.0491, p = 0.377** |
| Spearman rho, si-mtmr11 | +0.0407, p = 0.460 | **+0.0501, p = 0.367** |
| rho si-Mtmr11 vs si-Cyp2d9, matched lipids | 0.80143 | **0.80099** |
| the same rho, partialling out the in vivo sex axis | 0.80139 | **0.80086** |

Nothing here changes the answer -- the axis still belongs to transfection, the two arms
that carry it still do not track the in vivo gonadal axis, partialling that axis out
still removes none of the sharing, and the Mtmr11 network is still moved harder by
si-Cyp2d9 than by si-Mtmr11.

The manuscript's own concession may still read "133 of 173"; that is a manuscript question
and is not settled here.
