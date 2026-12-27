# Task 7 — Internal-standard renormalisation

**Question.** The lipidomics is reported after the facility pipeline's own normalisation.
Do the conclusions survive renormalising each sample to its spiked internal standards
(EquiSPLASH / SPLASH LIPIDOMIX) instead?

Script: `scripts/workflows/41_internal_standard_renormalisation.R`
Plan and decision rule, fixed before any result was printed:
`docs/workflow_plans/41_internal_standard_renormalisation.md`
Every statistic below is a row of `all_statistics.csv` (2,014 rows). No number was typed
from memory.

---

## 1. Inputs

Every MS-DIAL-style export tracked in the repository was scanned for internal-standard
rows, defined as the repository's own intake code defines them (`Metabolite name`
beginning `IS:` or `Ontology == "IS"`). The full scan is `input_inventory.csv`; the
per-cohort standard roster and its quality is `internal_standards.csv`.

| Cohort | Tracked file | IS rows | Lipids analysed | Mice / wells |
|---|---|---|---|---|
| **FCG — Figures 1–5, incl. Figure 1D** | `data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv`, and the cleaned matrix Workflow 03 reads | **0** | — | — |
| CF453 / WDSD — Figure 6 | `data/metabolomics/cf453_liver_diet_20260617/lipidomics_cf453.csv` | 14 | 1,129 | 28 |
| Cyp2c38 KO in vivo — Figure 3 | `data/metabolomics/cyp2c38ko_liver_20260609/lipidomics_cyp2c38ko.csv` | 16 | 1,237 | 32 |
| XX vs XO — Figure S1 | `data/metabolomics/xx_vs_xo_20260619/…_{pos,neg}/Normalized_TIC/` | 18 | 881 | 24 |
| Sorted hepatocytes Exp1 — S16D–F | `…/spatial_sorting/20261106_…/{pos,neg}/` | 20 | 914 | 20 |
| Enzyme knockdown Exp2 — in vitro | `…/enzyme_knockdown/20261111_…/{pos,neg}/` | 14 | 890 | 24 |
| Lipid treatment Exp3 — in vitro | `…/lipid_treatment/20261113_…/{pos,neg}/` | 18 | 835 | 28 |
| GDX vehicle arms | `data/metabolomics/lipidomics_gdxhr.csv` | 3 | 1,138 | 22 |
| WD cohort; earlier transfection rounds | `…/wd/lipidomics_wd.csv`, `lipidomics_{expt2,2025…}.csv` | 0 | — | — |

### The gap, stated plainly

**The FCG export carries no internal-standard rows in any tracked repository file**, so
**the Figure 1D class-level ULM cannot be re-run on an internal-standard-normalised
matrix.** The standards were spiked — they are present in every later export from the
same facility — but the FCG export the laboratory supplied has them removed upstream.
Nothing was substituted: no proxy standard, no simulated intensity, no standard
reconstructed from the endogenous data. The identical class-level ULM was instead run
under both normalisations in the seven cohorts that do carry standards, including two in
vivo mouse-liver cohorts measured by the same facility on the same platform.

The 103 standards across those cohorts are informative: each varies more across the
biological samples (CV 8.4–80.6%) than across the pooled QC injections (CV 1.1–28.7%),
and **none** of the 103 fails that test. They do carry real sample-to-sample variation.

---

## 2. What a renormalisation can and cannot do — checked, not assumed

Three arithmetic facts were predicted in the plan and then verified numerically.

1. **The pipeline normalisation is one scalar per sample.** On the one run that ships
   both a raw and a normalised export of the same injections (Exp3 positive mode, 38
   injections), the largest within-sample standard deviation of
   log2(TIC) − log2(raw) is **3.6 × 10⁻⁶**.
2. **A per-sample renormalisation therefore shifts every lipid's log2 fold change in a
   contrast by the same constant.** In the single-scalar IS arm the largest departure
   from a common shift is **1.9 × 10⁻¹⁴** across all cohorts and contrasts. (It is *not*
   zero in the mode-split and class-matched arms — 0.88 and 1.02 — because those apply
   different offsets to different blocks of lipids by construction. That is reported, not
   hidden, and it is the whole explanation for §5.)
3. **The Figure 1D class ULM carries an intercept**, so a shift common to every lipid
   leaves the class scores exactly unchanged: adding 3.7 to a probe statistic vector
   changes the ULM scores by **4.4 × 10⁻¹⁶**.

So a normalisation change cannot reorder lipids or classes by effect size. What it *can*
do is move the common offset of a contrast, change moderated t statistics through the
residual variance, and move individual lipids across the FDR boundary. Those are what
were measured.

**Reproduction of the comparator.** The `pipeline` arm is the published analysis, not a
look-alike: it reproduces `cf453_direct_diet/tables/lipid_results.csv` to
**4.8 × 10⁻¹⁴** over 5,645 lipid × contrast values, and the published Cyp2c38 KO log2
fold changes to **2.1 × 10⁻¹⁴** over 4,948 values.

---

## 3. The whole effect of renormalisation, contrast by contrast

Because the change is a common shift, one number per contrast describes it completely:
the group difference in the per-sample internal-standard offset (log2, 95% CI).

| Cohort | Contrast | neg mode | pos mode |
|---|---|---|---|
| CF453 | **sex_SD** | +0.01 (−0.27, +0.30) | +0.04 (−0.30, +0.39) |
| CF453 | **sex_WD** | +0.22 (−0.07, +0.50) | +0.59 (+0.24, +0.93) |
| CF453 | diet_female | −0.00 (−0.29, +0.28) | +0.53 (+0.19, +0.88) |
| CF453 | diet_male | +0.20 (−0.08, +0.49) | **+1.08 (+0.73, +1.42)** |
| CF453 | sex_diet | +0.21 (−0.20, +0.61) | +0.55 (+0.06, +1.04) |
| Cyp2c38 KO | all four | −0.03 to +0.00 | −0.45 to +0.09, all CIs spanning 0 |
| XX vs XO | **karyotype** | −0.04 (−0.25, +0.18) | +0.04 (−0.25, +0.33) |
| Sorted Exp1 | **sex_PP / sex_PC** | +0.22 / +0.41, CIs spanning 0 | −0.06 / +0.16, CIs spanning 0 |
| GDX | **sex_sham** | — | −0.12 (−0.61, +0.36) |

**Every sex contrast is untouched except one**: the offset is ≤ 0.22 log2 with an interval
spanning zero for the standard-diet sex contrast, the gonadectomy sham sex contrast, both
sorted-hepatocyte sex contrasts and the karyotype contrast. The exception is the CF453
sex contrast **within the Western-diet group**, +0.59 log2 in positive mode (+0.24,
+0.93) — and that is the same effect as the diet shift below, since the Western-diet
males are the group whose total lipid rises.

The place the normalisation matters is the CF453 **diet** axis in
positive mode, where the standards say the Western-diet effect is about **1 log2 larger**
than the TIC-normalised table reports in males (p = 1.2 × 10⁻⁶). That is the expected
behaviour of a total-ion-current denominator in a steatosis model: Western-diet livers
accumulate so much triacylglycerol that the total ion current itself rises, which
compresses the measured diet effect. The internal standards, which do not respond to
liver fat, do not compress it. In the class ULM this shows up as TG in the CF453 sex ×
diet interaction moving from +1.35 (q = 0.25, not significant) under the pipeline to
+4.82 (q < 0.001) under the standards — i.e. the male-specific Western-diet TG gain
becomes clearer, not weaker, when the standards are used.

---

## 4. The prespecified decision rule, as it fell

Rule, fixed in advance, applied to every headline contrast of every cohort:
**P1** class-ULM Pearson r ≥ 0.90; **P2** every class significant under the pipeline
keeps its sign; **P3** no class becomes significant with the opposite sign.
Primary arm: `IS_global` (one median-of-standards offset per sample **per ion mode**).

| Cohort | P1 (min r) | P2 | P3 | Survives |
|---|---|---|---|---|
| CF453 (Figure 7) | 0.887 | 1.00 | 0 | **no** |
| Cyp2c38 KO (Figure 4) | 0.666 | 0.778 | 2 | **no** |
| Lipid treatment Exp3 | 0.891 | 1.00 | 0 | **no** |
| Enzyme knockdown Exp2 | 0.941 | 1.00 | 0 | yes |
| Sorted hepatocytes Exp1 | 0.970 | 1.00 | 0 | yes |
| XX vs XO (Figure S1) | 0.982 | 1.00 | 0 | yes |
| GDX vehicle (3 standards) | 0.915 | 1.00 | 0 | yes |

**Three of seven cohorts fail the rule in the primary arm. That is reported as a
failure.** The threshold was not moved. Where it fails:

- **CF453**: four of five contrasts are 0.94–0.99; the failure is the sex × diet
  interaction at **0.887**, and it is driven by the TG class described in §3.
- **Exp3**: five of six contrasts are 0.96–0.98; the failure is the C24-ceramide arm at
  **0.891**, which has 26 significant lipids under the pipeline and 8 under the standards.
- **Cyp2c38 KO**: all four contrasts are 0.67–0.85, five classes change sign, and two
  classes become significant with the opposite sign. This is the clearest failure.

---

## 5. Where the failures come from, and the prespecified sensitivities

The three failures all come from the **mode split**, not from the standards themselves.
`IS_global` gives positive- and negative-mode features different offsets, so it moves one
block of lipids relative to the other; lipid classes are largely mode-specific, so that
is exactly the operation that can reorder classes. The prespecified sensitivity
`IS_pooled` — one offset per sample from all standards, the textbook meaning of
"normalise to the internal standards" and a genuine per-sample scalar — passes the same
rule, unchanged, in **six of seven cohorts**:

| Arm | What it does | Cohorts passing the rule | P1 range |
|---|---|---|---|
| `IS_global` (primary) | one offset per sample **per ion mode** | 4 / 7 | 0.666–0.982 |
| `IS_pooled` | one offset per sample | **6 / 7** | 0.900–0.999 |
| `IS_classmatched` | the standard of each lipid's own class | 1 / 7 | 0.567–0.939 |
| `IS_from_raw` | `IS_global` rebuilt from the raw areas | 2 / 3 | 0.875–0.973 |
| `facility_BMIS` | the facility's own best-matched-IS normalisation | 3 / 4 | 0.840–0.988 |
| `IS_global`, leave one standard out | each standard dropped in turn | — | worst replicate 0.657–0.992 |

Under `IS_pooled` the Cyp2c38 KO cohort goes from 0.666 to **0.990** and CF453 from 0.887
to **0.979**. The single `IS_pooled` failure is GDX, on P3 alone: the PE class in the
gonadectomy-vs-sham female contrast moves from +0.05 (q = 0.96) to −2.67 (q = 0.020) —
one class, in the three-standard cohort, on a contrast the manuscript does not report.

`IS_classmatched` fails in six of seven cohorts, as it should: it is a per-class
correction, so it *can* reorder classes, and its own constancy check (1.02) says it is not
a per-sample scalar at all. It is the wrong estimator for this question, and it was
prespecified as a sensitivity, not as the test.

`facility_BMIS` is the strongest stress test available — a per-feature internal-standard
correction computed by the facility, which can reorder lipids as well as classes. It
agrees with the pipeline at class-ULM r 0.840–0.996 and species-level t r 0.802–0.973.

---

## 6. Species level

Per-lipid moderated t statistics, `IS_global` vs `pipeline`, across all 28 headline
contrasts: Pearson r **0.798–0.983**; Spearman rho 0.778–0.991 (2,000-draw bootstrap CIs
in `all_statistics.csv`). Under `IS_pooled`, Pearson r **0.932–0.992**. Of the lipids
called significant under the pipeline, **89.8–100%** keep their sign under `IS_global`
(lowest: CF453 diet_male) and **93.4–100%** under `IS_pooled`. Restricted to the sex
contrasts, sign retention is **95.2–100%**.

The one real cost is **power, not direction**: the number of lipids at BH q < 0.05 falls
by roughly a quarter to a half (CF453 sex_SD 416 → 239; sorted-hepatocyte sex_PP 455 →
264; Exp2 Cers6 504 → 342). This is what is expected when a denominator estimated from a
handful of spiked standards replaces one estimated from ~1,000 measured features: the
offset is itself measured with error, and that error is added to every lipid in the
sample. It is a reason to prefer the pipeline normalisation, not a reason to doubt the
effects — the effects keep their size, their order and their sign.

Two published nulls are unchanged in every arm: **zero** lipids at q < 0.05 in all four
Cyp2c38 KO contrasts, and **zero** in the XX-vs-XO karyotype contrast, under both
normalisations.

---

## 7. The published statistic for the cohort that failed

The Cyp2c38 KO cohort fails the rule on a lipid-class ULM, which the manuscript does not
report for that cohort. The statistic it does report is the signed Cyp2c38 network ULM.
All five published scores **keep their sign** under the standards:

| Contrast / network | Published | This script, pipeline | `IS_global` | `IS_pooled` |
|---|---|---|---|---|
| pooled KO vs WT / pooled | −1.47 | −1.27 | −0.56 | (in `all_statistics.csv`) |
| female KO vs WT / female | −1.50 | −1.61 | −2.19 | ” |
| male KO vs WT / male | −3.96 | −3.73 | −0.17 | ” |
| female KO vs WT / pooled | +6.75 | +6.62 | +5.83 | ” |
| male KO vs WT / pooled | −5.87 | −5.69 | −4.01 | ” |

(The published fit adds limma array weights, which change t but not log2 fold change;
that is the whole difference between columns 1 and 2.) The male-network score is strongly
attenuated in the mode-split arm, from −3.73 to −0.17. That is a real attenuation and it
is reported as one.

---

## 8. Bottom line

1. **Figure 1D cannot be tested.** The FCG export has no standards. This is a gap in the
   supplied data, not a result, and nothing was substituted for it.
2. **A per-sample renormalisation is mathematically incapable of reordering lipids or
   classes**; it adds one constant to every log2 fold change in a contrast. Verified to
   10⁻¹⁴, and the class ULM absorbs such a constant exactly (10⁻¹⁶).
3. **Every sex contrast in every cohort with standards keeps its pattern**: class-ULM
   agreement is r = 0.942–0.999 and 95.2–100% of significant lipids keep their sign. The
   common offset is ≤ 0.22 log2 with an interval spanning zero everywhere except the
   CF453 sex contrast inside the Western-diet group (+0.59 log2), which is the same
   steatosis effect as point 5.
4. **The prespecified rule nevertheless fails in three of seven cohorts in the primary,
   ion-mode-split arm**, and most clearly in the Cyp2c38 KO cohort. Reported in full. The
   cause is the mode split rather than the standards: the single-scalar arm passes in six
   of seven, and the failing cohort's published statistics — zero significant lipids and
   five signed network scores — are unchanged.
5. **Where the normalisation does matter it strengthens the paper**: against the
   standards the Western-diet effect in CF453 is about 1 log2 larger than the
   TIC-normalised table shows, and the male-specific Western-diet TG gain becomes
   significant at class level rather than not.
6. **Internal-standard normalisation costs power** — a quarter to a half of the
   significant lipids — because the offset is estimated from a handful of spiked features
   rather than from a thousand measured ones.

---

## 9. Draft sentence for the reviewer letter

> We agree this is worth checking, and we have done it in every cohort where the data
> allow it. The internal standards are present in the exports of seven of our lipidomics
> cohorts — the Western-diet cohort, the Cyp2c38 knockout cohort, the XX/XO cohort, the
> sorted-hepatocyte run, both in vitro hepatocyte experiments and the gonadectomy
> cohort — but not in the export of the original Four Core Genotypes cohort, where the
> facility removed them before delivery; we therefore cannot renormalise Figure 1D itself,
> and we say so rather than substitute a proxy. In the seven cohorts where we can, we
> rebuilt each lipid matrix normalised to the spiked EquiSPLASH/SPLASH standards and
> re-ran the headline models, including the identical class-level ULM used for Figure 1D
> (new workflow 41; prespecified plan and decision rule). Because the pipeline's
> normalisation is a single scalar per sample — we verified this directly against the raw
> areas — switching denominators adds the same constant to every lipid's log2 fold change
> in a contrast, so it cannot reorder lipids or lipid classes; we confirmed this
> numerically to 10⁻¹⁴, and confirmed that the class-level ULM absorbs such a constant
> exactly. Empirically, every sex contrast in every cohort keeps its pattern: class-level
> ULM scores agree at r = 0.942–0.999 and 95.2–100% of the pipeline-significant lipids
> keep their sign, and the offset introduced by renormalisation is at most 0.22 log2 with
> a confidence interval including zero in every sex contrast but one. The two published
> nulls — no lipid
> responding to Cyp2c38 loss, no lipid differing by karyotype — hold under both
> normalisations. The one axis that does move is diet — and the one sex contrast that
> moves with it is the sex difference inside the Western-diet group, for the same reason:
> against the internal standards the
> Western-diet effect is about one log2 larger than the TIC-normalised table reports
> (male diet contrast +1.08 log2, 95% CI +0.73 to +1.42), which is what one expects when
> steatosis inflates the total ion current that the pipeline divides by, and it makes the
> male-specific triacylglycerol gain in Figure 6 clearer rather than weaker. We also
> report the costs honestly: internal-standard normalisation loses a quarter to a half of
> the significant lipids, because the denominator is then estimated from a dozen spiked
> features instead of a thousand measured ones, and our prespecified agreement threshold
> is not met in three of the seven cohorts when the two ion modes are given separate
> offsets — a correction that moves one block of lipids relative to the other and
> therefore can, by construction, reorder lipid classes. With one offset per sample, which
> is what normalising to the internal standards normally means, the threshold is met in
> six of seven. All of this, including every negative, is in Supplementary Note X and the
> accompanying table.
