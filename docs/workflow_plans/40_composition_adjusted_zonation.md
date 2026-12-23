# Workflow 40 — composition-adjusted and continuous zonation

Revision control, Task 6.

## The question

The zonation-resolved analysis assigns every hepatocyte nucleus to a pericentral
or periportal pool and pseudobulks within each pool. If the two gonad types
differ in how many nuclei fall on each side of that cut, `Pericentral_Ovaries`
and `Pericentral_Testes` average over different stretches of one continuous
gradient, and a sex-by-zone interaction can arise with no sex difference in any
gene's zonal behaviour.

The premise holds: pericentral fraction is 0.539 in ovaries against 0.497 in
testes (Welch t = 3.007, p = 0.0048). So the concern is worth testing rather
than asserting away.

## Reproduce first

The published t table is refitted from the tracked zone matrix with the
published model (limma, `~ 0 + condition`, `duplicateCorrelation` blocked on
mouse) and must return all 20,123 genes across 7 contrasts to within 1e-8 or the
run stops; the verified run reached 1.07e-13. The published selection rule
applied to that refit returns **exactly the 173 Table S13 genes**, so the chain
from the tracked matrix to Table S13 reproduces and anything that moves
afterwards is the covariate.

## What is computed

1. **(a)** The per-animal pericentral fraction enters the same design as a
   mouse-level covariate, and the published selection rule is applied unchanged
   to the adjusted t table. All five composition scores in the tracked per-mouse
   table are run.
2. **(b)** The gene-lipid step is rerun with the correlation replaced by a
   partial correlation on the same covariate, and Figure 5C's class proportions
   are rebuilt from the adjusted assignments. The lipid gonad bias is not
   recomputed: a bulk lipid measurement carries no nuclear composition.
3. **(c)** The continuous zonation score of the tracked per-nucleus table is used
   to ask where the binary cut falls on the gradient in each gonad.

## Decision rule, fixed before any result

The published sex-by-zone calls are robust to composition if **both** at least
70% of the 173 published genes are reselected at the published threshold **and**
the Figure 5C class proportions rank-correlate with the published ones at
Spearman rho >= 0.80. One of the two gives "mixed".

The verified run returns 99.4% and rho = 0.676, so: **mixed**.

## An honest limit on part (a)

The covariate is constant within a mouse, so it is very nearly orthogonal to a
within-mouse zonation contrast; the interaction t correlates at r = 0.9999
before and after adjustment. A mouse-level covariate cannot absorb a within-mouse
contrast. Part (a) passing therefore means that this adjustment does not disturb
the gene calls, not that the gene calls have been shown robust to composition in
general. Part (c) is the part of the analysis that addresses the concern
directly, and it finds the cut in the same place in both sexes.

## Skipped, and recorded as a gap

The per-gene sex-by-position spline the task also asks for is **not run**. It
needs per-nucleus expression, and the tracked pseudobulk transport
(`data/RNA/pseudobulk_csv/current_fcg_zonation/manifest.json`) declares
`individual_nuclei: false`; the only per-nucleus file in the repository carries
scores, not counts. Per the revision-control ground rules the part is skipped
rather than approximated from the binary pseudobulks.

**This is a genuine repository gap.** A reader can verify the zonation
assignment and the pseudobulk that follows from it, but cannot re-bin the nuclei
on a finer or continuous grid. It limits re-analysis, not the reproduction of
any published number.

## Inputs

All tracked: the zone matrix and its metadata, the published t table, Table S13,
the optimal-threshold metrics, the published lipid category matrix and Figure 5C
proportions, the per-mouse composition table, the per-nucleus zonation scores and
the cleaned lipid table.

## Outputs

Written to `results/revision_controls/task06_composition_adjusted_zonation`: the
reproduction check, the adjusted t table, the gene selection and membership
changes, the composition sensitivity, the per-lipid assignments and Figure 5C
proportions, the continuous cut point, one tidy statistics table and a
three-panel PDF.
