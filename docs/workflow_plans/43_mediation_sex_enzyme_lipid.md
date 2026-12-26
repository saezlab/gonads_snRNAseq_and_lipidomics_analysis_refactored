# Workflow 43 — Formal mediation: gonadal sex → enzyme expression → lipid abundance

Revision control, **Task 9**. Script `scripts/workflows/43_mediation_sex_enzyme_lipid.R`,
outputs `results/revision_controls/task09_mediation/`.

The manuscript argues that gonadal sex acts on the hepatic lipidome *through*
sex-biased lipid-metabolic enzymes. Everywhere in the paper that claim is carried
by a correlation (the Figure 3 gene–lipid network) plus a knockdown. Neither is a
mediation model. This workflow writes the mediation model down explicitly,
estimates it, bootstraps it, and — the part that decides what may be said — runs
the Imai–Keele–Yamamoto sensitivity analysis that asks how much unmeasured
mediator–outcome confounding would be needed to abolish the indirect effect.

**This plan was fixed in writing before any estimate was printed.** Nothing below
was revised after a result was seen. The seed is `20261219`.

---

## 1. Input inventory (checked first; the analysis only proceeds if it passes)

Mediation needs exposure, mediator and outcome **in the same animal**. Both
cohorts pass; neither needs a proxy, an imputation or a simulated pairing.

| File | Shape | Supplies |
|---|---|---|
| `results/current/02_.../fcg_gonad_chromosome/samples.csv` | 43 rows | the FCG mouse roster: `mouse_id`, `rna_sample_id`, `lipid_sample_id`, `gonad`, `chromosome`. This is the tracked animal-level linkage between the two assays. |
| `data/RNA/scaled_RNA_{1,2,3}.csv` | 20,123 genes × samples (split by column) | FCG hepatocyte pseudobulk scaled expression — the **mediator** |
| `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` | 48 rows × 1,069 lipids | FCG lipid intensities, one row per mouse (43 FCG + 5 XYT-WT; the 5 WT are not used) — the **outcome**. The Workflow 49 table, replacing the pre-deduplication `data/metabolomics/Lipid_data_file_JPC_cleaned.csv` (1,254 lipids) on 22 December 2026 |
| `data/RNA/meta_data_df.csv` | per sample × cell type | FCG `gonadal_type`, cross-checked against `samples.csv` |
| `data/RNA/scaled_RNA_gdxhr_{1,2,3}.csv` | 20,123 genes × samples | GDX hepatocyte pseudobulk scaled expression — the GDX **mediator** |
| `data/metabolomics/gdx_hormone_csb177/gdx_hormone_csb177_lipids.csv` | 1,129 rows, named through the Workflow 50 crosswalk; the 22 vehicle mice only | GDX lipid intensities — the GDX **outcome**. The Workflow 49 table, replacing the pre-deduplication facility merge `data/metabolomics/lipidomics_gdxhr.csv` (1,211 rows) on 22 December 2026 |
| `data/RNA/meta_data_df_gdxhr.csv` | 110 rows | GDX `group` (`f-g-v`, `f-s-v`, `m-g-v`, `m-s-v`) per mouse |
| `data/RNA/enzyme_panel/enzyme_panel_97_list.csv` | 97 rows | the **a priori** lipid-metabolic enzyme panel (Figure S11 / Table S15) with its hepatocyte-expression flag |
| `results/current/03_.../mofa/networks/hepatocyte_gene_lipid_network_full_SIF.csv` | 540,796 rows = 766 genes × 706 lipids | the published gene–lipid Pearson *r*; used only to pick which pairs are tested |

Linkage facts the script asserts (`stopifnot`) before estimating anything:

* FCG — 43 mice, each with one hepatocyte pseudobulk column and one lipid row;
  gonad × chromosome = XXO 10, XYO 11, XXT 11, XYT 11; 21 Ovaries, 22 Testes.
* GDX — 22 vehicle mice, each with one hepatocyte pseudobulk column and one lipid
  column; `f-g-v` 5, `f-s-v` 6, `m-g-v` 5, `m-s-v` 6; the group encoded in the
  lipid column name agrees with the RNA metadata for every mouse.
* Lipid intensities are strictly positive in both cohorts and are log2-transformed.

If any assertion fails the run stops. **No proxy pairing is permitted.**

## 2. The pair roster — fixed before estimation

Three filters, in this order:

1. **Mediators.** The 97-enzyme a priori panel, kept if `expressed == True` in
   hepatocytes **and** present in the published network's 766 genes → **64**
   enzymes. The enzyme list itself is a priori (it predates this analysis and was
   not chosen from any mediation statistic).
2. **Outcomes.** The network's 706 lipid targets kept if the species is measured
   in **both** the FCG and the GDX lipid tables, so the two cohorts test the same
   pairs → **458** lipids.
3. **Pairs.** Of the 64 × 458 = 29,312 candidates, keep those whose published
   network coefficient is `|r| >= 0.65` — the same threshold the manuscript uses
   to display an edge → **867** pairs (23 enzymes × 208 lipids).

The same 867 pairs are carried unchanged into every cohort and contrast.

Before the 22 December 2026 lipid deduplication (Workflow 49) these three filters
read 62 enzymes, 828 → 481 lipids and 886 pairs (22 × 210).

**Declared limitation, stated now.** Filter 3 selects on a correlation computed in
the FCG animals themselves, so the FCG mediation estimates are post-selection and
their nominal significance is optimistic. The GDX cohort is independent of that
selection and is the out-of-sample test. This is why the decision rule below does
not let FCG alone license a claim.

## 3. The model

Exposure `X` binary, mediator `M` = scaled expression, outcome `Y` = log2 lipid.

```
total     Y = a1 + c  * X + z1 * Z + e1
mediator  M = a2 + a  * X + z2 * Z + e2
outcome   Y = a3 + c' * X + b * M + z3 * Z + e3
```

* **ACME** (indirect) = `a * b`; **ADE** (direct) = `c'`; **total** = `c`.
  With linear models and no X×M interaction `a*b + c' = c` exactly; the script
  asserts this to 1e-10. Proportion mediated = `a*b / c`.
* `Z` is the **sex-chromosome complement** (XX/XY) in FCG only. It is crossed with
  gonad by the Four Core Genotypes design, so it is a genuine measured
  pre-treatment covariate of both mediator and outcome. The GDX cohort is
  wild-type, where gonadal sex and chromosome are confounded, so `Z` is dropped
  there and the GDX models carry no covariate.

### Contrasts

| Label | Cohort | n | X = 1 | X = 0 | Role |
|---|---|---|---|---|---|
| `FCG` | FCG | 43 | Testes (22) | Ovaries (21) | primary |
| `GDX_A` | GDX, sham only | 12 | `m-s-v`, testes (6) | `f-s-v`, ovaries (6) | **primary replication** — the literal repeat of the FCG exposure |
| `GDX_B` | GDX, males | 11 | `m-s-v`, testes present (6) | `m-g-v`, castrated (5) | secondary: the intervention that removes the exposure |
| `GDX_C` | GDX, females | 11 | `f-g-v`, ovariectomised (5) | `f-s-v`, ovaries present (6) | secondary: loss of the ovarian signal, coded so its expected sign matches FCG |

`GDX_B` and `GDX_C` are reported in full but carry no decision rule; only `GDX_A`
replicates the exposure contrast itself.

## 4. Inference

* **Bootstrap.** 10,000 nonparametric resamples of **mice**, stratified by
  exposure group so group sizes are fixed (necessary at n = 5–6, or resamples go
  degenerate). Seed 20261219; one shared index matrix per contrast, reused across
  all 886 pairs, so the pairs are resampled jointly.
* 95% **percentile** CI for ACME, ADE and the total effect.
* Bootstrap two-sided p = `2 * min(Pr(ACME* <= 0), Pr(ACME* >= 0))`, floored at
  `1/B`, computed over the resamples in which both regressions are defined. The
  number of degenerate resamples is reported per pair and never silently dropped.
* **Multiplicity.** Benjamini–Hochberg across the 886 pairs, applied separately
  within each contrast. q < 0.05.

## 5. Sensitivity analysis over rho

The sequential-ignorability assumption is that `e2` and `e3` are uncorrelated.
Let `rho = cor(e2, e3)`. For the linear–linear model, Imai, Keele & Yamamoto
(2010, *Statistical Science* 25:51–71, Theorem 2) give

```
ACME(rho) = (a * sigma1 / sigma2) * { rho_tilde - rho * sqrt((1 - rho_tilde^2)/(1 - rho^2)) }
```

where `sigma1` is the residual SD of the **total** model, `sigma2` the residual SD
of the mediator model, and `rho_tilde = cor(e1, e2)`. Setting `ACME(rho) = 0`
gives `rho = rho_tilde` exactly, so

> **rho\*** — the correlation between the mediator and outcome error terms at
> which the indirect effect crosses zero — **is `rho_tilde = cor(e1, e2)`.**

The script computes `rho*` in closed form and **verifies** it by checking
`ACME(0) = a * sigma1 * rho_tilde / sigma2` against the fitted `a * b` to 1e-8.
No package is installed; `mediation` is absent from this R library and the
formula is implemented directly.

Also reported per pair, as in `medsens`:

* `R2_star_product = rho*^2` — product of the shares of **residual** variance in
  mediator and outcome that an unobserved confounder would have to explain.
* `R2_tilde_product = rho*^2 * (1 - R2_M) * (1 - R2_Y)` — the same in units of
  **total** variance, with `R2_M` from the mediator model and `R2_Y` from the
  outcome model.

## 6. Decision rule — fixed now, never revised

* **D1, mediation as modelled (FCG).** Share of the 886 pairs with BH q < 0.05 for
  ACME **and** `sign(ACME) == sign(total effect)`. **Supported if >= 50%.**
* **D2, replication (GDX_A).** Share of the same 886 pairs with BH q < 0.05 for
  ACME in `GDX_A` **and** the same ACME sign as in FCG. **Replicated if >= 25%.**
  Reported alongside: the nominal-p version, and a two-sided exact binomial test
  of point-estimate sign concordance between FCG and `GDX_A` over all 886 pairs
  against p = 0.5.
* **D3, robustness.** Median `|rho*|` over the pairs that are BH-significant in
  FCG. **Robust if >= 0.5; fragile if < 0.3; mixed in between.**

**Claim gate.** The reviewer letter may assert that gonadal sex acts on the
lipidome *through* these enzymes only if D1 is supported **and** D2 replicates
**and** D3 is not fragile. If any fails, the letter reports the decomposition
descriptively and says what the analysis cannot establish.

## 7. Everything is reported

Every pair's estimate and interval is written out whatever it shows, including
pairs with a null ACME, pairs whose sign disagrees between cohorts, and pairs with
a small `rho*`. There is no filtering of the output table by significance.

## 8. Outputs

All in `results/revision_controls/task09_mediation/`:

| File | Contents |
|---|---|
| `input_inventory.csv` | every file read, its size, its sha256, what it supplied |
| `sample_linkage.csv` | the per-mouse exposure/mediator/outcome linkage actually used, both cohorts |
| `pair_roster.csv` | the 886 pairs and the three filters that produced them |
| `mediation_estimates.csv` | one row per pair per contrast: a, b, c, c', ACME, ADE, proportion mediated, bootstrap CIs and p, BH q, rho\*, the two R2 products, degenerate-resample count |
| `contrast_summary.csv` | per contrast: counts past each threshold, median effects, median \|rho\*\| |
| `decision_rule.csv` | D1, D2, D3 evaluated, with the prespecified threshold beside each |
| `sensitivity_curve_example.csv` | ACME(rho) over rho in [-0.9, 0.9] for the pair with the largest \|ACME\| in FCG, as a worked illustration of the closed form |
| `all_statistics.csv` | **one tidy row per statistic reported anywhere** |
| `Task9_mediation.pdf` | three panels, house style |
| `sessionInfo.txt` | R and package versions |
| `SECTION.md` | plan, result, and the draft sentence for the reviewer letter |

House style for the panels: `theme_classic(base_size, base_family = "Arial")`,
`axis.line`/`axis.ticks` linewidth .25, tick length .8 mm, legend key 3 mm,
2 mm margin, PDF only via `grDevices::cairo_pdf`, plain "log2".

## 9. Run

```
Rscript scripts/workflows/43_mediation_sex_enzyme_lipid.R \
  [--output=results/revision_controls/task09_mediation] [--boot=10000] [--seed=20261219]
```
