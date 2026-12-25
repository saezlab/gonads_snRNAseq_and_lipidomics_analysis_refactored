# Workflow 34 · Acyl chain-length signature across cohorts

Figures 1 and 3 and supplementary panels S12A/B report that the hepatic lipid
sex bias is organised by acyl chain, that the signal sits in the sphingolipid
N-acyl position, and that C22 is the one N-acyl length running male inside an
otherwise female-biased sphingolipid class. All of that comes from the Four
Core Genotypes cohort alone, where gonadal sex and sex-chromosome complement
are separable but both are present from conception. A reviewer asked whether
the chain signature is gonadal rather than chromosomal, and whether it survives
removing and replacing the hormones in adulthood.

Workflow 34 answers both from saved fits. It decomposes the gonadectomy and
hormone-replacement contrasts (csb177) and the XO-versus-XX female contrast
into acyl chains with the published rules, and compares each with the FCG
gonadal effect. The reviewer response cites the correlations, the C22 result
and the power statement.

Workflow 27 is the transcriptomic counterpart: reversal of the hepatocyte
gonadal programme by male gonadectomy, in genes, GO modules and TF activity.

Run [Workflow 34](../../scripts/workflows/34_chain_length_cohorts.R) from the
repository root:

```sh
Rscript scripts/workflows/34_chain_length_cohorts.R --output=results/runs/<fresh_dir>
```

A full rerun needs a fresh output directory. The default is dated. The run of
18 December 2026 is `results/runs/chain_length_cohorts_20261218/`, with its own
`README.md` and a `REPORT.md` that carries the narrative and the verdicts.

## Scope, and one thing the repository does not have

There is **no standalone gonadectomy lipidomics cohort**. GDX-versus-sham
exists only as the vehicle arms inside csb177: `m_g_v` (4) against `m_s_v` (4),
and `f_g_v` (5) against `f_s_v` (6). The gonadectomy and hormone contrasts are
therefore computed on the same 38 mice and share their vehicle controls, and
are not independent replications of one another. The independent axis is
csb177 against XO/XX, with FCG as the published reference.

## Inputs

Nothing is refitted. All moderated t come from saved limma fits:

- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData`:
  the FCG lipidomics fit, "Testes vs Ovaries", 1,069 species from 43 mice. The
  reference effect, and the subject of the stage 1 reproduction check.
- `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS10b_hormone_replacement_lipids.csv`:
  the csb177 fit, 1,129 species, 38 mice in eight groups, seven contrasts, from
  `scripts/figures/figure_s8.R` (Workflow 19).
- `results/current/01_.../supplementary_tables/TableS5.csv`: the XO-versus-XX
  fit, 799 species, 14 XO against 10 XX females (Workflow 19 `--cohort=xo`).
  No lipid in it reaches BH FDR < 0.05.
- `data/cohorts/gdx_hormone_replacement/lipidomics_samples_used.csv`: the group
  roster, for group sizes and the power statement.
- `results/current/01_.../lipidomic/enrichment/lipid_class_enrichment_gonadal.csv`:
  the published class enrichment. The eight classes with p < 0.05 are the eight
  the manuscript calls, and are read from here rather than hard-coded.
- `results/current/01_.../figure_script_source_data/FigS11AB_acyl_chain_sex_bias.csv`:
  the published FCG chain table, the stage 1 validation target. The panels
  are now S12A/B; the file keeps its older name, and the workflow accepts either.
- `results/current/01_.../lipidomic/structural_model/lipid_only_chain_length_effects.csv`:
  the saved FCG within-class carbon coefficients, a second validation target.

Cleanup (mode aggregation, internal-standard removal, QC-based deduplication,
log2) was applied when those fits were made and is **not** re-applied here, so
per-step feature counts are not recoverable from this workflow. Surviving
feature counts are 1,129, 799 and 1,069.

## Method

Chain parsing and the per-chain tests live in
[`scripts/core/chain_decomposition.R`](../../scripts/core/chain_decomposition.R)
and are those of `scripts/figures/figure_s11.R`, unchanged: chains read from
molecular-species names only; `_` between glycerolipid chains and `/` between a
sphingoid base and its N-acyl chain; cardiolipins need four tokens; modifiers
and ether prefixes stripped to the carbon:double-bond core; sum-composition
names, lyso species, FA and CE excluded; one count per distinct chain. Within
each position set (any position, glycerolipid chain, N-acyl, sphingoid base)
each chain gets a two-sided Wilcoxon rank-sum against the other species of the
set, a one-sample signed-rank against zero, and BH FDR over the set.

Two rules are new, because later facility exports annotate species the FCG
export does not. Both are stated at the top of the module:

- **SE and SL are dropped** (14 csb177 and 12 XO species). `SE 28:1/18:1` is a
  sterol ester whose first token is the sterol backbone; `SL 17:0;O/14:0` is a
  sulfonolipid with base/N-acyl architecture that the FCG reference never
  assigned to a position set.
- **Glycerolipid tokens above 26 carbons are dropped.** TG estolides are
  annotated as plain molecular species, e.g. `TG(16:0_28:0_18:1)`, where the
  long token is an esterified branch rather than one acyl chain. This affects
  68 csb177 and 11 XO species against one in the whole FCG lipidome. The
  species' genuine chains are kept. Without the filter csb177 reports 78
  glycerolipid chains against FCG's 50; with it, 55.

Neither touches the FCG lipidome, and stage 1 asserts that explicitly.

Sign conventions follow `contr_ha` in `figure_s8.R`, oriented so that positive
is the male or androgen direction: `sham_sex` is `m_s_v - f_s_v`, matching the
FCG "Testes vs Ovaries" orientation; `m_gdx_vs_sham` is `m_g_v - m_s_v`;
`m_testo_vs_veh` is `m_g_t - m_g_v`; `xo_vs_xx` is XO minus XX.

### Stages

1. **Reproduce the published FCG chain analysis.** Decompose the FCG fit and
   compare the result with `FigS11AB_acyl_chain_sex_bias.csv` column by column.
   All 146 chains and every column must match, at the precision the published
   CSV was written to. The workflow stops otherwise, so a change to the shared
   module cannot silently alter the published analysis.
2. **Per-chain statistics for all nine contrasts**, with chain-resolution
   coverage overall and per class.
3. **Agreement with the FCG gonadal effect**: per-chain Spearman within each
   position set, sign agreement, how many FCG-significant chains reproduce in
   direction, and a species-level Spearman over the lipids shared with the FCG
   fit. Also the global-shift diagnostic, and the whole comparison repeated
   after median-centring each contrast.
4. **Class level and within-class structure**: per-class rank-sum against the
   rest of the lipidome; correlation with the FCG per-class pattern; the eight
   called classes; `logFC ~ C + DB + C:DB` per class, the model of
   `scripts/core/structural_analysis.R`, whose FCG coefficients are checked
   against the saved file; and the two regions the manuscript names (SM around
   40:2, TG around 50:3).
5. **The C22 claim** across N-acyl lengths, and the n per group that 80% power
   would need at the effect size observed, from `d = t * sqrt(1/n1 + 1/n2)`.
6. **Figures.** Figure 1, per-chain median t by contrast (the analogue of
   S12A); Figure 2, N-acyl chain length by contrast (the analogue of S12B).
   Gonad palette of the plotting config: ovaries red, testes blue.

## Guards

`CL_EXPECTED` holds the values the reviewer letter and the run README quote:
the FCG species and status counts (1,069; 798 / 152 / 119), the 146 published
chains, the csb177 and XO species counts (1,129 and 799), csb177 chain-resolved
(832), and the four species-level correlations (-0.687, +0.526, +0.518,
+0.035; the male-GDX and sham-sex values read -0.511 and +0.419 until 24
December 2026, when those two contrasts of Table S10b moved to the rule-B fit
of all 22 vehicle mice). A change in any of them stops the workflow with the old and new value,
as `GR_EXPECTED` does in Workflow 27. Stage 4 additionally requires that the
FCG structural coefficients reproduce the saved file to 1e-8, and stage 5 that
C22 is still the only male-leaning N-acyl length in the FCG cohort.

## Outputs

Under the output directory, `tables/` (17 CSVs) and `figures/` (two figures,
PDF and PNG), plus `sessionInfo.txt`.

`tables/chain_statistics_all_contrasts.csv` is the main table: one row per
chain per position set per contrast, with species and class counts, median t,
both p-values and both BH q. The others carry coverage
(`chain_coverage*.csv`), the FCG comparisons
(`comparison_species_level.csv`, `comparison_with_fcg_gonadal.csv`,
`comparison_median_centred.csv`, `chain_statistics_median_centred.csv`), the
compositional diagnostic (`global_shift_diagnostic.csv`), the class and
structural results (`class_level_tests.csv`, `class_level_correlation.csv`,
`class_eight_called.csv`, `within_class_structure.csv`,
`within_class_regions.csv`) and C22 (`c22_nacyl_by_length.csv`,
`c22_summary.csv`, `c22_power.csv`, `sphingolipid_nacyl_by_length.csv`).

## What the 18 December 2026 run found

> This run predates the 22 December 2026 lipid deduplication. Its numbers below, and those under
> Method and Vulnerabilities, are the ones of that run and have not been replaced; rerun the
> workflow for current values.

Androgen-dependent, not X-dosage-dependent. Species-level Spearman against the
FCG gonadal effect: male castration **-0.50** (p = 1.8e-34), testosterone
replacement **+0.53** (p = 4.7e-39), the csb177 sham sex effect **+0.40**
(p = 8.4e-22), XO against XX **+0.07** (p = 0.13). The signal is specific to
the N-acyl position (per-chain rho -0.95 and +0.94 for male gonadectomy and
testosterone, against -0.15 and -0.06 for glycerolipid chains). C22 is the only
male-leaning N-acyl length in the FCG cohort and again under testosterone, and
the deepest reversal under castration (median t -2.49, q = 0.0036).

## Vulnerabilities

- **Not independent.** The gonadectomy and hormone contrasts share mice and
  vehicle controls, so this is one replication plus a negative control.
- **Compositional.** TIC normalisation makes abundances compositional. Female
  gonadectomy moves 79.7% of the lipidome one way (signed-rank p = 3.5e-101),
  so sign-agreement percentages for that contrast are largely restating the
  displacement. Spearman is rank-based and unaffected; the centred tables are
  there to show the difference. Do not read class-level shifts as absolute.
- **Small groups.** Three to six mice per hormone arm. The per-chain
  correlations rest on 10 N-acyl chains and should not be quoted without the
  species-level number. `c22_power.csv` gives the n per group needed at the
  observed effect size: 5 and 6 for the sham sex effect and male castration,
  but 475 for the testosterone arm, whose weight comes from pooling 531 lipids,
  not from the C22 test.
- **Female arms are uninformative, not null.** Extra-gonadal estradiol makes
  ovariectomy a weak perturbation; required n is 49-271 per group. Do not
  report them as negative results.
- **Three results do not reproduce** and are reported as failures in the run's
  `REPORT.md`: the class-level correlation (Cer and HexCer run male in the
  csb177 shams, against -4.0 and -7.4 in FCG), the within-class carbon and
  double-bond regressions (only BMP survives correction in FCG itself, and none
  of the four saved classes reproduces in csb177), and the TG 50:3 region. The
  SM 40:2 region does reproduce and moves with androgen.
- **Chain counts are not comparable across cohorts without the filters.** If
  `CHAIN_DROP_CLASSES` or `CHAIN_MAX_GLYC_CARBONS` is changed, the cohorts stop
  being comparable with the published FCG reference even though stage 1 still
  passes, because stage 1 only exercises the FCG lipidome.
