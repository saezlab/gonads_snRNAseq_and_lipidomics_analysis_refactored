# Factor 1 MOON · Figures S14B and S15A and Table S17

The Results section **Gonadal sex-biased gene-lipid associations in hepatocytes**
focuses on the selected four-layer Factor 1 network at 0.75/0.75, linked to
[Figure S14B](../../results/current_panels.md#figs13b). The cutoff and depth
comparison supports [Methods](#methods-sensitivity-for-s12a-and-table-s17)
through [Figure S15A](../../results/current_panels.md#figs14a) and
[Table S17](../../results/current_panels.md#tables17). This is the repository
entry for James's `figure_s12.R` (S14B) and `figure_s13.R` (S15A).

## Upstream handoff

Use the frozen [expanded TF-to-lipid fits](moon_factor1_tf_to_lipid_expanded_species.md)
in `results/causal_modelling/factor1_tf_to_lipid_expanded_species/`.
`currency_v2_expanded_layers4/` and `currency_v2_expanded_layers6/` each
supply their completion manifest, `run_state.rds` and `analysis_inputs.rds`.
The matching `_lower_thresholds/` directories supply the extraction summaries,
threshold grids, selected raw ATT/SIF and `expanded_network_audit/` labelled ATT/SIF.

[Workflow 04](04_mofa_integration.md) supplies the upstream Factor 1 basis.
The saved models orient Factor 1 testes-positive before deriving the TF
footprints, signed RNA coherence evidence and lipid feature weights.
The replays use the original ID projection of the converged, sign-coherent
expanded mouse prior after V2 currency-substrate filtering. Pruning was six
steps in both searches. The saved inputs and compression map retain the
fitting assumptions. The present entry uses only adjacent-level edges to
extract networks from the existing scores. It performs no new scoring.

[Workflow 03](03_fcg_lipidomic_analysis.md) supplies the signed FCG gonadal
t-statistics from `TableS1_FCG_lipids_as_run.csv` for the S14B lipid colours.
The signed MOON scores supply the gene and TF colours. The workflow checks
the sign of each displayed lipid's t-statistic against its saved Factor 1 weight.

## S14B · Route and perturbation evidence

- Compare the four- and six-layer networks at the saved 0.75/0.75 cutoffs.
  The main path uses Nr2f1 or Nr4a2, Rxra, Pld1 and the three measured PA
  species. The Hoxa10–Ednra/Ptger3–Gnai1–Pld2 alternative appears at six layers.
  The local Mapk1–Pla2g4a–LPC segment appears in both fits.
- Collapse fitting-layer-1 catalyst reaction instances for display. Retain
  reaction IDs and both signed legs in the source data and use their sign
  product for the displayed edge. The ChEBI ID 73858 is displayed as
  `LPC(18:0/0:0)`, per the supplied panel and chemical-alias audit.
- Apply the [KO source audit](../cosmos_factor1_ko_validation_targets.md) in
  the display. Omit Cebpa→Pld1 and Gata6→Mapk1. The Cebpb→Pld1 literature
  extension has no fitted MOON score or level. Its position is for layout.
  The audit and raw source files retain the original signed network.
- Mark the Rxra and Cebpb transcript outcomes as unsupported according to the
  December draft's Figure S16B description. The drawing uses qualitative
  annotations. These labels support experimental interpretation of hypotheses.
- The CSB336 enzyme lipid readouts have arrived and are no longer pending. Each
  enzyme-to-lipid edge carries its own result from
  `csb336_prespecified_readouts.csv` through `moon_ms_attach_knockdown()`,
  including where the result does not support the edge.
- **An experiment never puts an edge on the panel.** Within the reviewed route
  set, an edge is drawn only where this fit scores it; CSB336 readouts annotate
  those edges and nothing more. The arms were designed from the published
  network, so drawing an edge because it was tested would let the earlier fit
  choose what a later fit displays (James, 22 December 2026). See the addendum
  to [the display-set correction](../corrections/2026-12-22_moon_display_set_and_lpc_duplicate.md).

## Methods sensitivity for S15A and Table S17

Replay all 165 valid primary ≥ secondary combinations at each depth and
compare edge, node, TF and measured-lipid counts to the saved grids.
At 0.75/0.75 also compare signed edge identities, score, level and node type
to the frozen selected networks. Four layers give 138 edges and 94 nodes,
and six layers give 177 edges and 117 nodes. Both retain 13 observations.
The guarded extractor requires directed seed-to-observation connectivity and
sign consistency. It applies strict `>` to absolute inferred scores.
Measured observations are exempt from both thresholds as scoring criteria.

The Table S17 Jaccard denominator is the union of nodes with the
four-layer 0.75/0.75 reference. Empty networks have blank Jaccard.
The displayed range is primary ≤ 1.25 and secondary ≤ 1.0. The table retains
all valid pairs, including 286 empty networks. Dots require a positive directed
path from Nr2f1 or Nr4a2 via Rxra and Pld1 to all three PA observations.
The table retains both James's node-presence flag and the signed path check,
which agree for all 330 pairs. Both selected networks retain the route.

There are 16 route-retaining combinations per depth. Across these
combinations, excluding the four-layer reference itself, Jaccard ranges
from 0.137 to 0.989. Four layers at 0.75/0.55 give 0.989, and the
selected six-layer network gives 0.803. The draft's 0.80–0.99 range
needs a named set of comparisons if used in Methods. Route retention
at low Jaccard is evidence that this route persists even when the rest of
the extracted network changes.

## The deduplicated refit, and which fit a render uses

`MOON_MS_FIT_ROOT` selects the fit. Unset, the renderer reads the frozen
expanded fits, asserts the signed route and the reviewed display set, and
reproduces the published panels byte-for-byte. Set, it reads that root and
*reports* both quantities instead of asserting them, so a fit made from other
measurements can render and say what it found rather than being required to
reach the published conclusion first.

`results/causal_modelling/factor1_current/` is the sensitivity refit on the
1,069-lipid deduplicated panel, with Aurelien's method and cutoffs unchanged.
It does not replace the published fits. At 0.75/0.75 it gives 16 edges and 16
nodes at both depths, against 138/94 and 177/117 published, and retains two of
the three PA species: the signed three-PA route is **not** retained.
PA(16:0_18:2) scores 0.491 and returns at primary 0.50. That folder's
`README.md` carries the input-swap and random-dropout analysis showing the
cause is the 24 observations no longer mapped, not duplication as such.

Panels from the refit are **not promoted**. `results/figure_panels` and
`results/current` still hold the pre-deduplication S14B, S15A and Table S17,
and the manuscript legends and Results text still describe the three-PA route.
Promotion, the assembled Figure S14 rebuild, the S14A Cytoscape relayout and
the text changes are tracked in `../TASKS.md` under **moon-rerun**.

## Execution, provenance and outputs

```sh
Rscript scripts/moon/ancillary/render_factor1_manuscript_panels.R --output=results/runs/revised_moon_panels
Rscript scripts/moon/ancillary/render_factor1_manuscript_panels.R --validate-only
```

Use the `cosmosR` 1.21.2 build recorded in the fit manifests (Git commit
`b2ed195738479c4ad204cace37fd11ae2fd02bb8`) for the guarded extractor,
together with igraph, ggplot2, scales, digest, jsonlite, svglite and ragg.
Validation re-extracts the grid and verifies the selected networks and diagram
sources in memory. The render publishes to a fresh destination.

- Section 03's `panels/FigureS14B.pdf` and
  `panels/FigureS15A.pdf`.
- `source_data/FigureS14B_{nodes,edges,fitted_paths,source_audit,knockdown_designs}.csv`.
- `supplementary_tables/TableS17.csv` and `TableS17_node_membership.csv`.
- `run_manifest.json`, `input_sha256.csv` and `sessionInfo.txt` at the run root.

The cutoffs and selected route are exploratory. They document sensitivity of
a prior-constrained inference, with biological interpretation qualified by
the experimental readouts.
