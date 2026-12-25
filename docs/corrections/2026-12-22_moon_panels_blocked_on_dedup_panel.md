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

## Addendum, 22 December 2026: how it was resolved

The header above still reads "open; needs James's decision", and the index row already read
"fixed". Both were true of different things, so this records which.

**The decision was option 1, in a form that keeps the renderer usable.** None of Aurelien's
choices changed: primary 0.75, secondary 0.75, 4 and 6 layers, currency policy v2, six pruning
steps, and the signed route defined as all three PA species downstream of Pld1. The assertion
was not edited away. It is now a *reported* quantity for any fit other than the published one
and remains an assertion for the published fit, which is what commits `638c7b9` and `9671cbc`
did. `MOON_MS_FIT_ROOT` selects between the two behaviours.

So the deduplicated fit renders, and what it renders says that the three-PA route is not
retained at 0.75/0.75: two of three PA species, 16 edges and 16 nodes at both depths, against
138/94 and 177/117 published. The figure reports the shortfall instead of being blocked by it.

What remains open is not this defect but what the paper says: the S14/S15 legends and the
Results text still describe the three-PA route, and the promoted panels under
`results/figure_panels` and `results/current` are still the pre-deduplication ones. Those are
tracked in `../TASKS.md` under **moon-rerun**, not here.

The route condition itself was never relaxed and the cutoff was never lowered. PA(16:0_18:2)
returns at primary 0.50; that is a sensitivity statement in Table S17, not the selected fit.

## Addendum, 24 December 2026: the column was renamed, not redefined

The error message and the code references above name `signed_route_retained`.
That column is called `route_retained_all_three_PA` from 24 December 2026, in
Table S17 and in `scripts/moon/lib/manuscript_panel_data.R`, because two readers
in one night read `FALSE` on the two selected rows as "the MOON route the paper
reports is not retained". It means "not to all three PA species": the route runs
Nr2f1/Nr4a2 → Rxra → Pld1 → PA(16:1_18:2) and PA(18:1_18:2), and only
PA(16:0_18:2) is missing at 0.75/0.75. Nothing above is withdrawn and no
definition, cutoff or number changed: a re-render gives a Table S17 whose body
is byte-identical and whose header differs in that one token, Figure S14B is
pixel-identical, and Figure S15A differs only in its caption line, which now
reads "Dots mark a signed route to all three PA species."
