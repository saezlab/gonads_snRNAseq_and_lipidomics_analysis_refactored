# Task 9 — Formal mediation: gonadal sex → enzyme expression → lipid abundance

Script `scripts/workflows/43_mediation_sex_enzyme_lipid.R`.
Plan `docs/workflow_plans/43_mediation_sex_enzyme_lipid.md`, fixed in writing before
any estimate was printed. Seed 20261219, 10,000 bootstrap resamples.
Every number below is read from `all_statistics.csv`, `contrast_summary.csv`,
`decision_rule.csv` and `mediation_estimates.csv` in this directory. None was typed
from memory.

---

## Inputs — checked first

Mediation needs the exposure, the mediator and the outcome **in the same animal**.
Both cohorts pass on tracked repository files; no proxy, imputation or simulated
pairing was used anywhere.

| Cohort | Animals | Exposure | Mediator | Outcome | Linkage |
|---|---|---|---|---|---|
| FCG | **43** | gonadal type, 21 Ovaries / 22 Testes (XXO 10, XYO 11, XXT 11, XYT 11) | `scaled_RNA_{1,2,3}.csv`, hepatocyte pseudobulk | `Lipid_data_file_JPC_cleaned.csv`, one row per mouse | `results/current/02_.../fcg_gonad_chromosome/samples.csv` — a tracked per-mouse table carrying `rna_sample_id`, `lipid_sample_id`, `gonad`, `chromosome` |
| GDX | **22** vehicle mice | group: `f-g-v` 5, `f-s-v` 6, `m-g-v` 5, `m-s-v` 6 | `scaled_RNA_gdxhr_{1,2,3}.csv`, hepatocyte pseudobulk | `lipidomics_gdxhr.csv` columns 47–68 | mouse ID and group recovered from both the RNA metadata and the lipid column names; they agree for all 22 |

The script asserts the linkage (`stopifnot`) before estimating anything: 43 and 22
one-to-one matches, the gonadal type in `meta_data_df.csv` identical to
`samples.csv`, the GDX group in `meta_data_df_gdxhr.csv` identical to the group
encoded in every lipid column name, and strictly positive lipid intensities in
both tables (log2-transformed). The five XYT wild-type lipid rows in the FCG table
are not used. Full list with sizes and sha256 in `input_inventory.csv`; the
per-mouse table actually used is `sample_linkage.csv`.

The `mediation` package is **not installed** in this R library. The bootstrap and
the Imai sensitivity analysis are implemented directly in the workflow; nothing was
installed system-wide.

## The pairs tested — fixed before estimation

Three filters, in this order (`pair_roster.csv`):

1. **Mediators** — the a priori 97-enzyme lipid-metabolic panel
   (`data/RNA/enzyme_panel/enzyme_panel_97_list.csv`, the Figure S11 / Table S15
   panel): 97 → **89** expressed in hepatocytes → **64** also among the published
   network's 766 genes.
2. **Outcomes** — the network's 706 lipid targets: all 706 are in the FCG lipid
   table, **458** are also measured in the GDX table, so both cohorts test the
   same species.
3. **Pairs** — of 64 × 458 = 29,312 candidates, the **867** whose published
   network coefficient is |r| ≥ 0.65, the threshold the manuscript uses to display
   an edge: **23 enzymes × 208 lipids**.

Enzymes carried through: Acnat2, Acot12, Acot3, Acot4, Acot7, Acsl3, Acsl5,
Acsm2, Acss2, Cers2, Cers5, Cers6, Cyb5a, Elovl1, Elovl3, Elovl5, Fads2, Hacd3,
Oxsm, Pla2g6, Scd1, Slc27a2, Slc27a4.

**Declared before results:** filter 3 selects on a correlation computed in the FCG
animals, so the FCG estimates are post-selection and their nominal significance is
optimistic. The GDX cohort is independent of that selection and is the out-of-sample
test. This is why the prespecified rule does not let FCG alone license a claim.

## Model and inference

Linear structural equations, no exposure × mediator interaction:

```
total     Y = a1 + c  X + z1 Z + e1
mediator  M = a2 + a  X + z2 Z + e2
outcome   Y = a3 + c' X + b M + z3 Z + e3
ACME = a b     ADE = c'     total = c = a b + c'
```

`Z` is the sex-chromosome complement, a genuine measured pre-treatment covariate in
FCG because the Four Core Genotypes design crosses it with gonad; GDX is wild type,
where gonad and chromosome are confounded, so GDX carries no covariate.

Four contrasts, the same 867 pairs in each:

| Contrast | n | X = 1 | X = 0 |
|---|---|---|---|
| `FCG` (primary) | 43 | Testes | Ovaries |
| `GDX_A` (primary replication) | 12 | sham testes `m-s-v` | sham ovaries `f-s-v` |
| `GDX_B` (secondary) | 11 | testes present `m-s-v` | castrated `m-g-v` |
| `GDX_C` (secondary) | 11 | ovariectomised `f-g-v` | ovaries present `f-s-v` |

10,000 nonparametric bootstrap resamples of mice, stratified by exposure group so
group sizes stay fixed; 95% percentile CIs; two-sided bootstrap
p = 2 min(Pr(ACME\* ≤ 0), Pr(ACME\* ≥ 0)) floored at 1/B; Benjamini–Hochberg across
the 867 pairs within each contrast. **No resample was degenerate** in any contrast
(0 of 8,670,000 pair × resample cells, four times over).

Two internal checks pass to machine precision in every contrast: the exact identity
ACME + ADE = total effect (max |gap| 2.7e-15 in FCG) and the Imai closed form
`a σ1 ρ̃ / σ2 = a b` (max |gap| 1.2e-15 in FCG).

## Sensitivity over rho

For the linear–linear model, Imai, Keele & Yamamoto (2010, *Statistical Science*
25:51–71, Theorem 2), with ρ = cor(e2, e3):

```
ACME(rho) = (a σ1 / σ2) { ρ̃ − ρ sqrt((1 − ρ̃²)/(1 − ρ²)) },     ρ̃ = cor(e1, e2)
```

so the indirect effect crosses zero exactly at **ρ\* = ρ̃**, the partial correlation
of mediator and outcome given the exposure. Reported per pair in
`mediation_estimates.csv`, with the two `medsens` R² forms
(`r2_star_product` = ρ\*², residual variance; `r2_tilde_product` = ρ\*²(1−R²_M)(1−R²_Y),
total variance). A worked curve for one pair is in `sensitivity_curve_example.csv`.

---

## Result

### FCG (n = 43), the primary cohort

| Quantity | Value |
|---|---|
| Pairs with BH q < 0.05 for the ACME | **239 of 867** |
| …of those, with ACME sign matching the total effect | **238** |
| Pairs whose 95% bootstrap CI for the ACME excludes zero | 349 of 867 |
| Pairs whose 95% bootstrap CI for the **ADE** excludes zero | **740 of 867** |
| Median \|total effect\| | 1.009 log2 units |
| Median \|ACME\| | **0.170 log2 units** |
| Median \|ADE\| | **0.785 log2 units** |
| Median proportion mediated (all pairs) | **0.163** (IQR 0.042–0.361) |
| Median proportion mediated (the 238 significant pairs) | 0.415 (IQR 0.281–0.612) |

Significant pairs by enzyme: Elovl1 46, Elovl3 37, Acot12 29, Acot4 23, Cers6 18,
Acsm2 17, Oxsm 15, Acnat2 12, Scd1 12, Cers2 11, Acot3 5, Elovl5 5, Cyb5a 3,
Hacd3 3, Pla2g6 1, Slc27a4 1.

A non-zero indirect effect is therefore demonstrable for a **minority** of the pairs
the network asserts, and where it exists it is **small beside the direct effect**:
the gonadal-sex effect on a lipid survives adjustment for the enzyme almost
everywhere (740 of 867 ADEs exclude zero).

### Sensitivity (FCG)

| Quantity | Value |
|---|---|
| Median \|ρ\*\|, all 867 pairs | **0.243** (IQR 0.120–0.377) |
| Median \|ρ\*\|, the 238 significant pairs | **0.445** (IQR 0.394–0.538) |
| Pairs with \|ρ\*\| ≥ 0.5 | 100 of 867; 77 of the 238 significant |
| Median ρ\*² (residual-variance R² product), significant pairs | 0.198 |
| Median ρ\*²(1−R²_M)(1−R²_Y) (total-variance R² product), significant pairs | 0.028 |

Worked example, the largest \|ACME\| in the data — **Elovl3 → SM(18:1;O2/24:4)**:
a = +2.604, b = −0.874, ACME = −2.276 (95% CI −5.114 to −0.759), ADE = −0.990
(95% CI −2.053 to +0.896), total = −3.265, proportion mediated 0.697, bootstrap
p = 2e-4, q = 3.2e-3, **ρ\* = −0.425**. Even this, the single strongest mediation
in the dataset, is abolished by an unobserved mediator–outcome confounder
correlating the two error terms at −0.43.

### GDX, independent replication

| Contrast | n | BH q < 0.05 | nominal p < 0.05 | nominal p < 0.05 **and** FCG sign | ACME sign agreement with FCG | median proportion mediated |
|---|---|---|---|---|---|---|
| `GDX_A` sham testes vs sham ovaries | 12 | **0** | 66 | 33 (3.8%) | **55.5%** (481/867) | 0.033 |
| `GDX_B` male gonadectomy | 11 | **0** | 58 | — | 51.2% | −0.018 |
| `GDX_C` ovariectomy | 11 | **0** | 2 | — | 46.1% | −0.00005 |

The smallest BH q anywhere in `GDX_A` is 0.347 (smallest bootstrap p 4e-4). The
only signal is a weak sign agreement: 481 of 867 ACME point estimates share the
FCG sign, exact binomial p = 0.0014 against 0.5 — better than chance, but a 55% sign
match is not replication of a mediation model. The GDX cohort is small (n = 11–12),
so this is a **null with wide intervals**, not a demonstration of absence.

### The prespecified decision rule, evaluated

| Rule | Prespecified threshold | Value | Verdict |
|---|---|---|---|
| **D1** FCG: share BH-significant with ACME sign == total-effect sign | ≥ 0.50 | **0.275** | **not supported** |
| **D2** GDX_A: share BH-significant with the FCG sign | ≥ 0.25 | **0.000** | **not replicated** |
| D2 (reported only) nominal p, FCG sign | — | 0.038 | — |
| D2 (reported only) sign concordance binomial p | two-sided vs 0.5 | 0.0014 | — |
| **D3** median \|ρ\*\| over FCG-significant pairs | robust ≥ 0.50, fragile < 0.30 | **0.445** | **mixed** |

**Claim gate: CLOSED.** The letter may not assert that gonadal sex acts on the
lipidome *through* these enzymes on the strength of this analysis.

## What this does and does not establish

* It **does** show that the gonadal-sex → enzyme → lipid pathway is estimable in
  properly paired animals, and that for a minority of the network's strongest
  edges (238 of 867) a non-zero indirect effect is present in FCG.
* It **does not** show that the enzymes carry the bulk of the effect. The median
  pair has ~16% of the gonadal-sex effect running through the enzyme, and the
  direct effect remains non-zero for 85% of pairs.
* It **does not** replicate in the gonadectomy cohort at the prespecified level.
* The single-mediator model assumes no unmeasured mediator–outcome confounding.
  With a transcriptome in which thousands of genes move together with gonadal sex,
  a competing enzyme correlated with both would be exactly such a confounder, and
  the median ρ\* of 0.44 says a moderate one suffices.
* Mediator and outcome are measured at one time in the same animal, so nothing here
  establishes temporal ordering; and hepatocyte pseudobulk expression is paired with
  whole-liver lipid measurements.

## Draft sentence for the reviewer letter

> Following the reviewer's suggestion we fitted an explicit causal mediation model
> (gonadal sex → enzyme expression → lipid abundance) in the 43 Four Core Genotypes
> animals in which transcriptome and lipidome were measured in the same liver,
> adjusting for sex-chromosome complement, with 10,000 bootstrap resamples and an
> Imai-type sensitivity analysis, and repeated it in the 22 gonadectomy-cohort
> animals (plan and decision rule fixed before any estimate; Workflow 43,
> `results/revision_controls/task09_mediation/`). Across the 867 enzyme–lipid pairs
> that the a priori lipid-metabolic enzyme panel contributes to the Figure 3 network,
> 238 show an indirect effect whose bootstrap confidence interval excludes zero, but
> the median proportion of the gonadal-sex effect carried by any single enzyme is
> 0.16, the direct effect remains non-zero for 740 of the 867 pairs, the model does
> not replicate at our prespecified level in the gonadectomy cohort (0 of 867 pairs
> significant after correction; sign agreement 55%, p = 0.0014), and the sensitivity
> analysis shows the typical indirect effect is abolished by a mediator–outcome
> error correlation of only 0.44. We therefore now describe these enzymes as
> candidate effectors whose knockdown reproduces part of the lipid signature, rather
> than as the channel through which gonadal sex acts, and we have added this analysis
> as a supplementary control.

---

### Files

| File | Contents |
|---|---|
| `input_inventory.csv` | every file read, size, sha256, role |
| `sample_linkage.csv` | 65 rows: the per-mouse exposure/mediator/outcome linkage used |
| `pair_roster.csv` | the 867 pairs and their network coefficients |
| `mediation_estimates.csv` | 3,468 rows = 867 pairs × 4 contrasts, every path, interval, p, q, ρ\*, R² product and resample count |
| `contrast_summary.csv` | per-contrast counts and medians |
| `decision_rule.csv` | D1, D2, D3 against their prespecified thresholds |
| `sensitivity_curve_example.csv` | ACME(ρ) over ρ ∈ [−0.9, 0.9] for Elovl3 → SM(18:1;O2/24:4) |
| `all_statistics.csv` | 61 rows, one per statistic reported |
| `Task9_mediation.pdf` | three panels: ACME vs total effect (FCG), the \|ρ\*\| distribution, FCG vs GDX replication |
| `sessionInfo.txt` | R and package versions |
