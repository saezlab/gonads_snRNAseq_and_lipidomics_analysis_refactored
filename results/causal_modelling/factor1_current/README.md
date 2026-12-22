# Factor 1 MOON refit on the deduplicated lipid panel (sensitivity analysis)

Figure S14B, Figure S15A and Table S17 show the fits in
`factor1_tf_to_lipid_expanded_species/` and `factor1_lipid_to_tf/`, made on the
1,254-lipid MOFA model. This folder repeats the TF-to-lipid fit on the
1,069-lipid model, with the same network, policies and cutoffs. It does not
replace the published fits.

Inputs come from `scripts/moon/ancillary/build_current_factor1_inputs.R`, which
reuses the audited lipid-to-node assignments and adds none. Runs:
`scripts/runners/moon_current_20261222.sh`.

| | Published | Refit |
| --- | --- | --- |
| Lipid observations mapped, expanded network | 423 | 399 |
| Edges at 0.75/0.75, 4 layers | 138 | 16 |
| Edges at 0.75/0.75, 6 layers | 177 | 16 |
| Nr2f1 and Nr4a2 to Rxra to Pld1, 0.75/0.75 | yes | yes, both depths |
| Pld1 to PA lipids, 0.75/0.75 | 3 | 2: PA(16:1_18:2), PA(18:1_18:2) |
| Pla2g4a to LPC lipids | yes | no, at any cutoff tried (down to 0.25/0.25) |

PA(16:0_18:2) scores 0.491, below the primary cutoff. It is in the network at
0.50/0.50, 0.50/0.40 and 0.25/0.25, at both depths.

## Why the network is smaller

Swapping one input at a time shows that the cause is the 24 observations no
longer mapped. New lipid weights, RNA or TF activities alone leave 134 to 140
edges; dropping the 24 observations alone leaves 20.

This is not specific to duplicates. Dropping 24 of the 423 observations at
random, 30 times, left a median of 20 edges (range 0 to 134). All three PA lipids
stayed in 18 of 30 runs and the LPC branch in 10 of 30. The size of the network at
0.75/0.75 and its LPC branch therefore depend on individual observations.

## Exact zeros

A gene whose inputs cancel scores exactly 0 on this cluster and about 1e-16 on
the computer that made the published fits, and the RNA coherence filter reads
the sign. `tie_tolerance` sets scores below it to zero, and it is off by default.

**This refit did not use it.** Its config, `factor1_current_expanded_species.json`,
sets no `tie_tolerance`, so scoring defaulted to 0 and matched Aurelien's method
exactly; both `completed_manifest.json` files record no value. The option is set
only in `factor1_current_tf_to_lipid.json`, the lipid-to-TF direction, to reproduce
the published fits on this cluster. Every method choice here is Aurelien's: primary
0.75, secondary 0.75, 4 and 6 layers, currency policy v2 `no_generic_substrate`,
layer-consistent extraction, 6 pruning steps. Only the lipid panel changed.
