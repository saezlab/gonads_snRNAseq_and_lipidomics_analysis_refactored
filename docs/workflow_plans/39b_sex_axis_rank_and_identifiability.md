# Workflow 39b — the sex axis: its rank, and what the network identifies on top of it

Revision control, Task 5b. A labelled post-hoc extension of Task 5
([39](39_within_sex_gene_lipid_correlations.md)), added on 19 December 2026.

## Why it exists

Task 5 recomputed every Figure 3 edge inside each gonad type, found that 1.1% of
the displayed edges survive in both sexes, and its prespecified rule returned the
verdict "shared sex bias". That label answers a narrower question than it
sounds like it does, because two readings survive the same four coefficients:

- **Shared bias.** Gonadal sex raises gene G and, separately, raises lipid L.
  They have nothing to do with each other and the pooled edge is an artefact of
  contrasting two groups.
- **Co-regulation.** Gonadal sex raises G, and G raises L. The pooled edge is
  real and causal, mediated by sex. It vanishes within a gonad because sex is
  where G's variance lives.

No correlation can separate these: both predict exactly what Task 5 observed.
This workflow therefore stops asking whether the edges survive stratification
and asks the two questions that have answers — how much information the pooled
network carries beyond two per-feature sex-bias vectors, and how much
within-gonad variation there was to detect coupling with in the first place.

Task 5's decision rule was fixed before its numbers were seen and is not
revisited here. This workflow adds measurements; it does not re-adjudicate.

## Correction of record

Task 5 reported a repository gap: that the Figure 5 zonal networks were built
from `data/RNA/scaled_RNA_zonation.csv`, which is absent, and so are not exactly
recomputable from the public repository. **That was wrong on three counts, and
this workflow withdraws it.**

1. The absent path is a template string inside
   `scripts/core/engines/05_zonation_analysis_legacy.R` (line 83).
   `zmu_runtime05` in `scripts/core/zonation_update_fcg.R` rewrites it to the
   run's input directory before sourcing the engine, so it is never read as
   written.
2. The matrix is tracked, at
   `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`, and is registered as
   `current_fcg_zonation_csv`. Workflow 05's default input regenerates it from
   the tracked pseudobulk transport in any case.
3. Recomputing from that tracked matrix returns all 21,318 published
   `cormat_ova_central_full` weights **exactly** — maximum absolute difference
   1.17e-15, median 1.4e-16, r = 1.000000.

The r = 0.981 Task 5 reported is the agreement of a substitute matrix (zone
pseudobulk counts, a different normalisation), and measures that substitute
rather than the repository.

## The rank of a two-group contrast

With two gonad groups the between-group cross-product matrix is exactly rank
one. Writing `n1`, `n2`, `N` for the group sizes, `D` for a feature's
between-group mean difference, `S` for its total sum of squares, and

    lambda = (n1 n2 / N) D^2 / S

for the share of that feature's variance lying between gonads, the correlation
an edge would have if its two features shared nothing but their response to
gonadal sex is

    r_axis = sign(Dx Dy) sqrt(lambda_x lambda_y),

and the split `r_pooled = r_axis + r_within` is exact. `r_axis` is a function of
two per-feature numbers. It carries no pairwise information whatever: it cannot
distinguish one female-biased lipid from another. Whatever the published network
identifies about *which* gene goes with *which* lipid has to live in `r_within`.

This is the same decomposition Task 5 reported as a covariance share, rewritten
on the correlation scale so that it can be compared with the published 0.65
threshold directly.

## What is computed

1. **(0)** The correction of record above.
2. **(i) How much the axis explains.** Over all tracked edges and over the
   displayed edges: the R-squared of `r_pooled` on `r_axis`, the median
   `|r_within|`, the median share `|r_axis| / |r_pooled|`, and the fraction of
   edges whose sign the axis alone already gives.
3. **(i) Whether the axis alone can draw the figure.** Rank every edge by
   `|r_axis|`, take as many as the published network displays, and report the
   overlap with the displayed set against the overlap expected by chance.
4. **(ii) Whether there was anything to detect.** `lambda` and the within-gonad
   standard deviation for every gene and lipid, and for the knocked-down arms
   the ratio of the between-sex difference to the within-sex standard deviation.
   A gene whose within-gonad variation is far smaller than the perturbation that
   validated it was never testable within sex, and its within-sex null is
   uninformative rather than negative.
5. **(5) The second FCG axis.** The design varies sex chromosome complement
   independently of gonad, so the four groups give a between-group structure of
   rank up to three. The chromosomal (XX vs XY) axis is computed inside each
   gonad type and added to the gonadal axis to see whether it buys any
   identifiability. Edges whose within-gonad correlation is at least 0.4 with
   the same sign in **both** gonad types are listed separately: those carry
   support that the gonadal contrast cannot manufacture.

## Decision rule

None, and deliberately so. Task 5 carried the prespecified rule for this
question and has already returned its verdict. This workflow reports
measurements and a recommended reading; it sets no threshold and overturns no
earlier one.

## Inputs

All tracked. The Figure 3 roster, the two matrices Workflow 04 correlated, the
RNA metadata, the FCG group table at
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/fcg_gonad_chromosome/samples.csv`
(gonad and sex chromosome complement per mouse), the published zonal network,
and the tracked zone matrix. Workflow 37's statistics are read when present and
skipped when not.

## Outputs

Written to `results/revision_controls/task05b_sex_axis_rank`. Per-edge
decomposition (gzipped), per-feature variance shares, the axis-explained and
topology-recovery summaries, the chromosomal axis, the list of edges consistent
in both gonads, one tidy statistics table, and a two-panel PDF.

## Limits

- `r_axis` is exact arithmetic, not a model. It is what the edge's coefficient
  would be with zero within-gonad cross-product, nothing more.
- The chromosomal axis is estimated from 10 or 11 mice per cell. A null there is
  weak evidence; it is reported as a measurement, not as an absence.
- Nothing here establishes causality for any edge. The perturbation experiments
  do that work, and this workflow's contribution is to say which edges the
  correlation structure could have identified on its own.
