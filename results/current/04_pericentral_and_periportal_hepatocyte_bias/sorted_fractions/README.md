# Figure S15E source data (sorted hepatocyte fractions)

Workflow 19 `--cohort=sorted --panels=S15E`, rerun on 12 December 2026 from the
negative-ion export archive `20261106_Lipidomics_Hepatocytes_Exp1.tar`
(SHA256 `565c08c6…1143574`, kept locally under `fcgl_paper/misc/data/spatial_sorting_metabolomics/`).
The rerun is byte-identical to the 9 December run behind the promoted
`results/figure_panels/FigureS15/FigureS15E.*`.

- `FigureS15E_sorted_lipid_zonation_stats.csv`: PI 36:2 and PI 40:6, sex × zone
  interaction across 5 female and 5 male mice (pooled t-test and exact
  relabelling p). PI 36:2 p = 0.0022 (exact 0.0079); PI 40:6 p = 0.19.
- `FigureS15E_sorted_lipid_zonation_points.csv`: per-mouse log2 PC / PP.
- `FigureS15E_lipid_relative_fits.csv`, `FigureS15E_lipid_samples.csv`: the
  lipidome-wide relative-abundance fits and the sample table.
- `FigureS15E_inferred_zone_summary.csv`, `_per_gene`, `_per_edge`, `_per_lipid`:
  inferred (Figure 6) vs measured (sorted) zone agreement with permutation
  nulls; 37 of 107 genes agree (34.6%; null 40.2%, p = 0.37).
- `FigureS15E_sorted_lipidome_zonation.csv`, `FigureS15E_sorted_lipidome_ledger.csv`:
  the cleaned two-mode sorted lipidome (774 lipids) with per-sex PC − PP, and
  the fate of every measured feature.

The inferred-zone tables and the two-part panel were added on 13 December 2026;
the four earlier tables were unchanged by that rerun. The counts above are those of the
24 December 2026 rerun, after the BMP-into-PG repair:
774 lipids, 671 edges, 37 of 107 genes. The 22 December rerun on Workflow 49/50
features gave 764 lipids, 650 edges and 38 of 107 genes (35.5%, p = 0.47), and the
8 December run before any deduplication gave 914 lipids, 46 of 112 genes and p = 0.93.
The conclusion is the same in all three: inferred and measured zone do not agree
beyond chance.

A second, older copy of this result sits in
`results/current/05_sex_polarised_zonation_gene_lipid_interactions/sorted_zone_association/`
and was re-run on 25 December 2026: every count now agrees with the tables here, and only
the permutation p values differ, because each script draws its own permutations.
**These tables are the ones Figure S15E draws and the ones of record**; see that folder's README.

Rerun:

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15E \
  --sorted-lipids=PATH/20261106_Lipidomics_Hepatocytes_Exp1.tar --output=results/runs/NEW_DIR
```

## Sex checks of the sorting

`Rscript scripts/reports/sorted_hepatocyte_sex_checks.R` writes `sex_checks/` from the TFN29 counts and
the source data of Figures 4J, S15A and S15E.

- `cdh1_sex_effect.csv`: E-cadherin (`Cdh1`), the antigen of the sort, male against female: p = 0.588 in the
  pericentral and 0.844 in the periportal fraction.
- `zonal_position_tests.csv`, `_per_mouse.csv`, `zonal_position_genes.csv`: position of each fraction from 101
  zonated genes without sex bias: p = 0.199 pericentral, 0.619 periportal, 0.094 for their separation.
- `lipid_sex_by_zone_adjusted.csv`: the sex × zone differences of PI 36:2, SM 40:1;O2 and PI 40:6 before and after
  adjustment for the separation of each mouse: PI 36:2 p = 0.0022 and 0.016, SM 40:1;O2 p = 0.016 and 0.10.

## Figure S15F: sorted fractions vs MALDI-MSI (added 19 December 2026)

Workflow 19 `--cohort=sorted --panels=S15F`, run 19 December 2026 on the tracked
curated exports and the Workflow 24 tables `TableS26_expt4_ion_statistics.csv`
and `TableS26_expt2_ion_statistics.csv`. Panel: `results/figure_panels/FigureS15/FigureS15F.pdf`.

- `FigureS15F_sorted_maldi_ions.csv`: one row per matched unflagged Experiment 4
  ion (126; 103 primary [M-H]-): sorted species, m/z error, sorted and MALDI per-sex
  log2 PC / PP, both interaction tests, Experiment 2 sign, `concordant` (both
  p < 0.1, same sign; 10 ions) and `discordant` (both p < 0.1, opposite; 4).
  Counts of the 24 December 2026 rerun on the repaired Workflow 49 tables
  (22 December rerun: 125 ions, 797 species; before that: 121 ions, 3 discordant,
  1,049 species).
- `FigureS15F_sorted_maldi_summary.csv`: Spearman rho, sign agreement and the
  overlap of the two significant sets at p < 0.05 and < 0.1 (primary and all).
- `FigureS15F_sorted_maldi_zonation.csv`: per-sex zonation agreement.
- `FigureS15F_sorted_maldi_species.csv`: every sorted species with its interaction
  statistics (807; the S15E values for PI 36:2 and PI 40:6 are reproduced).
- `FigureS15F_sorted_maldi_expt2_ions.csv`: the Experiment 2 matches.

## Figure S17H: N-acyl chain axis in each gonadal sex and zone

Workflow 19 `--cohort=sorted --panels=6I` (`scripts/reports/cohort_panels_sorted_chain.R`), on the
tracked curated exports and the FCG curve of Figures 3H and S7D
(`fcg_sex_effect_by_nacyl_chain.csv`). Panel: `results/figure_panels/FigureS17/FigureS17H.pdf`.
Profiles are the sample-median-centred log2 raw areas of the S15E lipid fits, both ion modes, reduced
to the 83 chain-resolved sphingolipids. Every sex effect in these tables is male minus female.

- `FigureS17H_chain_axis.csv`: median limma t (male against female, five mice per sex,
  fitted inside one zone) of the species of each N-acyl chain length with at least three species.
  C16 (9 species): −6.90 pericentral, −3.06 periportal. C22 (15 species): +6.37, +4.42.
- `FigureS17H_chain_axis_vs_fcg.csv`: Spearman correlation of each zone's curve with the FCG curve
  over the eight chain lengths (0.86 pericentral, 0.95 periportal).
- `FigureS17H_chain_set_tests.csv`: one mean per mouse and zone for each chain length. Sex inside each
  zone (pooled-variance t-test), zonation inside each sex (paired t-test on log2 PC / PP) and the
  sex × zone interaction (pooled-variance t-test and the exact test over the 252 relabellings of sex),
  with BH over the eight chain lengths for each test. C16 is lower in males in both zones
  (−1.21 log2, q = 1.9 × 10−4; −0.94, q = 1.0 × 10−3) and C22 higher (+1.10, q = 6.8 × 10−5; +0.95,
  q = 2.7 × 10−4). No sex × zone interaction passes BH (C16: p = 0.023, exact p = 0.040, q = 0.18).
- `FigureS17H_chain_set_group_means.csv`: the four drawn curves. The mean and standard error of the
  per-mouse means in each gonadal sex and zone. C16: females 1.96 pericentral and 1.97 periportal,
  males 0.75 and 1.03 log2. C22: females 0.82 and 0.87, males 1.92 and 1.82. The difference between
  the two groups of a zone is the sex effect of `FigureS17H_chain_set_tests.csv`, which the producer
  asserts on every run. The panel drew the median t of `FigureS17H_chain_axis.csv` as two curves until
  27 December 2026, when it took four curves in the four sex × zonation colours. Later the same day
  the C16 attribution stopped being a larger, fully saturated marker and became a pale tint behind
  the C16 half-interval of the x axis, in the style of Figure 1J; every marker is now one size and
  at full strength, and no number changed. Later again on 27 December 2026 the panel was redrawn at
  150 pt wide (was 158), a significance star was set over the middle of the tint and the `Cers6` name
  moved out of the tint to its right. The star means one thing only, and is defined in the legend:
  the sex effect at C16 is significant in BOTH zones (q = 1.9 × 10−4 pericentral, 1.0 × 10−3
  periportal). It is **not** a sex × zone interaction — no chain length passes BH on that term, C16
  included — and the producer asserts both of those on every run, so the glyph cannot outlive the
  result it stands for. No number changed.
  On 28 December 2026 the sorting cartoon left Figure 5 for Figure 4F, this panel became **5I** again
  and was REDRAWN at 199 pt wide so that the row's two ink gaps could be levelled at 29.7974 pt. It
  gained a heading, "Spatially sorted hepatocytes", 12 pt Arial Bold in a 15 pt strip at the top of
  its own page, paid for out of the plot so that the page stays 175 pt tall and the row keeps one
  bottom edge. It also gained a SECOND tint: Elovl1 (male, blue) over C24-C26, beside Cers6 (female,
  red) over C16, each in the gonadal colour of that enzyme's own measured sex bias in hepatocytes,
  each with one significance star and the gene named just outside its band. A tint marks a stretch an
  enzyme this work KNOCKED DOWN acts on; it is not a claim that the enzyme explains the values drawn
  over it, and the colour is the enzyme's sex bias and not the lipids' — Elovl1 is male-biased while
  the C24-C26 lipids under its band are female-biased here. Elovl1's star covers C24, C25 and C26,
  every one of which is significant in both zones (q 1.4 × 10−4 to 0.034). No number changed.
- `FigureS17H_chain_set_per_mouse.csv`: those per-mouse means.
- `FigureS17H_chain_species_sex_within_zone.csv`: the per-species fits behind the medians.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=6I \
  --output=results/runs/NEW_DIR
```
