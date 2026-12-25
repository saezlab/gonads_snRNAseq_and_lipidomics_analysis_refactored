# LPS(18:0) downstream-node statistics

Written by [`scripts/reports/lps18_downstream_nodes.R`](../../../../scripts/reports/lps18_downstream_nodes.R)
on 25 December 2026, because the manuscript gives statistics for the nodes downstream of
LPS(18:0) and nothing in the repository named them as such. The numbers themselves are not
new: they are read out of the tracked MOON relaxed lipid-to-TF run,
`results/causal_modelling/factor1_lipid_to_tf_relaxed/network_ATT.csv` and
`network_SIF.csv`, where the lipid appears only as the ChEBI identifier
`Metab__CHEBI:85403_unknown`.

| File | Contents |
| --- | --- |
| `LPS18_downstream_node_statistics.csv` | One row per downstream node: MOON score, score layer, steps downstream of LPS(18:0), the node that regulates it, and the sign of that edge. |
| `LPS18_run_statistics.csv` | The run-level numbers: LPS(18:0)'s own score and layer, the node and edge counts, the extraction funnel, and the mapping policy. |

## The route

```
LPS(18:0)  ->  Gpr34  ->  Gnai1  ->  Src  ->  Ar
                                          ->  Esr1
```

All five edges are activations and all five are sign-consistent. Each descends exactly one
score layer; the script asserts this before writing anything.

| Node | Steps downstream | MOON score | Score layer | Role |
| --- | --- | --- | --- | --- |
| LPS(18:0) | — | −0.534151 | 4 | upstream input |
| Gpr34 | 1 | −0.682625 | 3 | inferred intermediate |
| Gnai1 | 2 | −0.645869 | 2 | inferred intermediate |
| Src | 3 | −1.066822 | 1 | inferred intermediate |
| Ar | 4 | −3.929235 | 0 | supplied TF observation |
| Esr1 | 4 | −7.088749 | 0 | supplied TF observation |

## Four things that must travel with these numbers

**The direction is backwards from the TFs.** `cosmosR::moon()` propagates recursive ULM
scores from the terminal TF observations with `upstream_input = NULL`, so `level` is
distance from the level-0 TFs, not from the lipid. LPS(18:0) at level 4 is four steps
*upstream* of Ar and Esr1; the downstream nodes are levels 3 to 0.

**There are no p-values.** This pipeline emits no p-value, q-value, FDR or permutation
statistic for any node, by design. A sentence that attaches one to a node of this route has
no source in the repository.

**It is an exploratory sensitivity, not a result.** LPS(18:0) is not in the scored core
PKN. Its single edge to Gpr34 lives only in the exploratory PKN, from one GtoPdb record
(`GtoPdb:interaction_record:12142`, PMID 16460680), recovered at the fixed 0.5/0.5
thresholds. Ar and Esr1 are *supplied* observations, so recovering them is not independent
validation — the run's own configuration says so in as many words.

**LPS(18:0) was detected.** The facility found it manually in negative mode as the
tentative annotation `LPS 18:0*`. What is unconfirmed is its *uptake* in the CSB335
treatment experiment (1.26-fold, q = 0.66, Figure S14C), which is not the same as the lipid
being absent. Nothing in this directory depends on the uptake result either way.

## One number not to confuse with these

`results/causal_modelling/factor1_current/layers4/moon_scores.csv` carries a node called
`Metab__MeasuredLipid:LPS(18:0)_unknown` with score **−0.0840** at level 0. That is the
measured-lipid input node of the opposite, TF-to-lipid fit. It is a different node, in a
different direction, and it has no downstream nodes at all.
