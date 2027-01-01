# Workflow 60 — the FCG plasma steroid gradient, and the bound on it

## What it answers

Reviewer point 1.7 asks "How much of such differences is due to developmental effects of
gonads vs activational effects of hormones?" — a question about size, not direction.

Workflow 59 answers the activational half by *removing* a hormone, but it cannot answer
"how much": every animal in the gonadectomy cohort sits at one of a few designed hormone
levels, and the gradient it shows is pump-delivered over 8–10 fold, which is
pharmacological. The Four Core Genotypes cohort is the complement. Nothing was
administered, so its spread of plasma testosterone is natural between-animal variation —
about a hundredfold *within* gonadal males. If circulating titre graded the hepatic sex
programme, it would show here.

It does not. A null is worth nothing without the effect size it excludes, so **the
deliverable of this workflow is an upper bound, not a p value.**

## Inputs

| path | what |
| --- | --- |
| `data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv` | FCG testosterone, estradiol, progesterone (Workflow 58) |
| `data/cohorts/fcg/sci_metadata.csv` | mouse label → sequencing name, gonadal and allosome type |
| `data/RNA/cell_type_counts/fcg_cell_types` | hepatocyte pseudobulk counts and profiles |
| `results/current/02_.../TableS3_FCG_sciRNAseq_as_run.csv` | the Testes-vs-Ovaries hepatocyte t, the score weights |

FCG testosterone and estradiol are **calibrated** (ng/mL), unlike the GDXHR run's area
ratios. Testosterone is detected in all 43 analysed animals, so the primary result is a
complete-case analysis and needs no Tobit model; estradiol loses two animals and every
estradiol row records it.

## Which mice

The repository's 43-mouse rule, enforced by `gb_assert_cohort()`: Four Core Genotypes
animals only, in the documented sizes XXO 10, XXT 11, XYO 11, XYT 11. The six `XYM (WT)`
wild-type males of the steroid workbooks carry labels (`M1`–`M6`) that no FCG metadata row
has, so the join itself applies the rule.

## The score

Identical in construction to Workflow 59, so the two cohorts are measured on one ruler:
the top 250 genes up minus the top 250 down by the Testes-vs-Ovaries hepatocyte t, on row
z-scored logCPM (`filterByExpr` → `calcNormFactors` → `cpm(log = TRUE)`). Scaled so that 0
is the gonadal-female mean and 1 the gonadal-male mean, so every slope reads as *fraction
of the ovaries-to-testes difference per doubling of hormone*.

## The circularity, and why it is corrected

The score axis is the Testes-vs-Ovaries contrast computed **on these same 43 animals**, and
the span every bound is divided by is the ovaries-to-testes distance in those animals.
Choosing the genes that best separate the gonads and then measuring the gonad separation in
the same mice inflates that span — and an inflated span makes a fixed slope a *smaller*
fraction of it, so the bound looks tighter than it is. The error runs in the direction that
flatters the claim, which is why it is corrected rather than noted.

`gb_crossfit()` measures it. Each of 200 stratified split-halves recomputes the weights by
limma on the training mice and computes the score, the span and the slope only on the
held-out mice. **A halved sample widens an interval whether or not anything is circular**,
so each split also fits the *same held-out animals* with the published TableS3 weights.
The two differ only in the weights, so their ratio isolates the circularity:

- cross-fitted bound, 20 held-out mice: **4.78 %** of span per doubling
- in-sample bound, the same 20 mice: **3.88 %**
- **inflation ratio 1.22** (90th percentile 1.61)

Most of the apparent widening was the halved sample; the circularity itself is worth about
22 %.

## The result

| model | n | slope per doubling | 95 % CI | p |
| --- | --- | --- | --- | --- |
| all 43, ~gonad + testosterone | 43 | +0.0061 | −0.0128, +0.0250 | 0.52 |
| gonadal males, testosterone | 22 | +0.0049 | −0.0145, +0.0242 | 0.61 |
| gonadal females, testosterone | 21 | +0.036 | −0.067, +0.139 | 0.47 |
| all 43, ~gonad + estradiol | 41 | −0.0064 | −0.0544, +0.0416 | 0.79 |

**The headline, in `fcg_headline_bound.csv` — quote the `corrected` column:**

| | raw | × 1.22 | corrected |
| --- | --- | --- | --- |
| % of span per doubling | 2.50 | | **3.05** |
| % of span over the 6.66 doublings observed | 16.6 | | **20.3** |

So: within a fixed gonadal state, the data exclude any graded testosterone effect larger
than about **3 % of the ovaries-to-testes span per doubling, about 20 % over the whole
observed range** — about **a fifth** of the ovaries-to-testes difference.

**This supersedes the "2.4 % / 15.7 % / about one sixth" figures** that circulated from a
working report on 1 January 2027. They were the uncorrected bound, and they are too tight.

## Outputs — `results/current/60_fcg_steroid_gradient/`

| file | what |
| --- | --- |
| `fcg_steroid_scores.csv` | per animal: group, gonad, allosome, hormones, raw and span-scaled score |
| `fcg_gradient_models.csv` | every model, with a `circular` flag on the unadjusted ones |
| `fcg_gradient_bounds.csv` | bounds per model, per doubling and over the observed range |
| `fcg_crossfit_bound.csv` | the split-half cross-fit and the inflation ratio |
| `fcg_headline_bound.csv` | **the row a Doc quotes** |

## Vulnerabilities

- **The unadjusted models are circular and are flagged as such.** Without the gonad term
  the slope merely rediscovers that males have more testosterone *and* a male liver. Those
  rows exist so the contrast with the conditional model is visible; never quote one.
- **The range a bound is projected over is the within-gonad range**, not the pooled one,
  because the conditional model cannot see the between-gonad gap it has already removed.
  Using the pooled range would borrow that separation back and overstate the bound.
- **The female strata are weak** (n ≈ 20, bound ≈ 14 % per doubling). The useful bound is
  the conditional one and the gonadal-male one; do not quote the female strata as nulls.
- **A single terminal bleed is a poor estimate of androgen exposure**, because testosterone
  is pulsatile — plasma testosterone in intact sham males spans a hundredfold within one
  arm. The bound is on the relationship with *measured titre at sacrifice*, which is a
  noisy proxy for exposure; classical measurement error biases the slope toward zero, so
  the bound is on the observed association and not on the underlying biology.
- **It bounds a graded effect, not an organisational one.** Nothing here speaks to hormone
  action before or during puberty.

## Change protocol

`GB_EXPECTED` holds the numbers a Doc quotes and `gb_check()` stops the workflow if one
moves by more than 15 %. If it fires, the reviewer response has to change too — find out
why before editing either.
