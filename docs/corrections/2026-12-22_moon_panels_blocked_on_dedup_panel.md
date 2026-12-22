# Aurelien's panel renderer will not build Figures S14B, S15A and Table S17 from the deduplicated fit

**Found** 22 December 2026, rendering the manuscript MOON panels from the refit.
**Status** open; needs James's decision. Nothing was modified to work around it.

## What happens

With `MOON_MS_FIT_ROOT` pointed at `results/causal_modelling/factor1_current`, in the MOON conda
environment the saved extraction was made with:

```
4 layers: 6867 scores; 12142 adjacent edges; 165 valid threshold pairs
Error in moon_ms_replay_depth(...) :
  isTRUE(routes[[j]][["signed_route_retained"]]) is not TRUE
```

The renderer is not failing on a path or a package. It is asserting its own validity condition
and the condition is false.

## Why

`moon_ms_replay_depth()` (scripts/moon/lib/manuscript_panel_data.R, line 137) requires
`signed_route_retained`, which line 55 defines as

```r
retained <- middle && all(moon_ms_pa_ids %in% tails$target[tails$interaction == 1])
```

that is, **all three** PA species of `moon_ms_pa` must sit downstream of Pld1:
PA(16:0_18:2), PA(16:1_18:2), PA(18:1_18:2).

In the refit's network only two are present at the published cutoff. `network_ATT.csv` at both
depths carries PA(16:1_18:2) (0.497) and PA(18:1_18:2) (0.588); PA(16:0_18:2) is absent. The
published fit carries all three.

## What this is not

It is not the deduplication discarding the lipid. Workflow 49's ledger for the FCG experiment
records `PA 16:0_18:2` as **kept** (neg, feature 2463, [M-H]-, RT 7.661, C37H69O8P), and the
parenthesised name is present in `fcg_liver_csb126_matrix.csv`, the matrix MOON reads. The
species is measured, mapped and available; it falls out of the extraction at primary 0.75, and
returns at 0.50/0.50, 0.50/0.40 and 0.25/0.25 at both depths.

## The decision

James asked that Aurelien's analysis approach be preserved, and Aurelien's own code refuses to
present this network as the figure. Every way forward changes one of his choices:

1. **Accept that the panels cannot be regenerated on the deduplicated panel at his cutoff**, and
   report that in the paper. Changes nothing of his; costs the figures.
2. **Lower the primary cutoff to 0.50**, where all three PA species return. Changes his cutoff,
   and the cutoff would have been chosen to satisfy the route.
3. **Relax the route definition to two of three PA species.** Changes his definition of the
   signed route, which is the claim the panels exist to support.

Do not pick by editing the assertion. The assertion is the finding.
