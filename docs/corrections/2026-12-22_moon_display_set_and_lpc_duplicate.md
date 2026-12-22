# Figure S14B: the display set presumed a fit, and one lipid node was drawn twice

Date: 2026-12-22
Branch: james/revision-20261219

## What was wrong

Two defects in the revised Figure S14B/S15A renderer, both exposed when the panel was
rebuilt on the deduplicated lipid table (Workflows 49 and 50).

1. `moon_ms_display_edges` asserted that the fitted network *equals* a hardcoded set of
   three curated routes, and `moon_ms_display_nodes` asserted the matching node layout.
   A fit made from different measurements could therefore not render at all: it was
   required to reach the published conclusion before it was allowed to report one.

2. `moon_ms_lpc` named both `LPC(18:0)` and `LPC(18:0/0:0)` and drew them as separate
   nodes. `Metab__CHEBI:73858_unknown` is 1-stearoyl-sn-glycero-3-phosphocholine, which is
   the same compound the measured `LPC(18:0)` node carries, so the published panel shows
   one compound twice. The `/0:0` spelling is absent from the current 1,069-row Table S1,
   so the lipid colour lookup also returned NA and halted the render. CSB336 records the
   same species as `measured = FALSE`, confirming it as a duplicate rather than a
   second measurement.

## What changed

The reviewed route set now *bounds* the display instead of defining it. An edge is drawn
when this fit scores it, or when CSB336 silenced that enzyme and measured that lipid;
nothing outside the source review is ever added. For the published fit the fitted set and
the reviewed set still coincide and that identity is still asserted, so the published
panels render pixel-identically. For any other fit the shortfall is reported, not presumed.

The CHEBI node now takes the measured compound's gonadal contrast rather than looking up a
label that no longer exists.

Edges carried by the experiment alone are drawn dashed and labelled, including where the
readout does not support them: Pla2g4a knockdown did not lower LPC(18:0) (log2FC +0.12,
adj.P 0.42, opposite to the predicted direction). The per-edge `knockdown_readout` field
previously read "lipid outcome pending"; the outcomes have arrived, so it now carries the
CSB336 result.

## Effect on the figure

On the deduplicated panel at Aurelien's 0.75/0.75 cutoff, Figure S14B shows the fitted
Nr2f1/Nr4a2 to Rxra to Pld1 to PA route, the Cebpb literature extension, and Pld2,
Pla2g4a, PA(16:0_18:2) and LPC(18:0) as tested-but-not-retained. The untested
Hoxa10-Ednra/Ptger3-Gnai1 chain and Mapk1 are not drawn: no siRNA arm exists for any of
them and this fit does not score them. Table S17 records the full threshold grid, in which
all three PA species return at primary 0.50.

## Addendum, 22 December 2026: an experiment no longer puts an edge on the panel

The rule recorded above under "What changed" — that an edge is drawn when this fit scores it
**or** when CSB336 silenced that enzyme and measured that lipid — has been reversed. James, 22
December 2026:

> Whether CSB336 tested an edge must not decide whether it is drawn in Figure S14B. That is
> circular.

The CSB336 arms were chosen from the published, pre-deduplication network. Letting a knockdown
carry an edge onto the panel therefore lets the earlier fit decide what the new fit displays,
by way of the experiment that earlier fit designed. The reviewed route set still bounds the
display and nothing outside it is ever added, but within that set the fit alone now decides.
CSB336 readouts annotate the edges the fit scores, including where a readout does not support
one.

What this removes: the `tested_not_fitted` evidence category, the dashed styling for it, its
legend entry and its caption line. `moon_ms_attach_knockdown()` and the per-edge
`knockdown_readout` field are unchanged.

Effect on the deduplicated panel at 0.75/0.75. Figure S14B now shows the fitted
Nr2f1/Nr4a2 → Rxra → Pld1 → PA(16:1_18:2) and PA(18:1_18:2) route plus the unscored Cebpb →
Pld1 literature extension. Pld2, Pla2g4a, PA(16:0_18:2) and LPC(18:0) are no longer drawn: the
paragraph above describing them as "tested-but-not-retained" no longer holds. Neither drawn
PA edge is supported by CSB336 — PA(18:1_18:2) after Pld1 knockdown is log2FC −0.23, adj.P 0.18,
and PA(16:1_18:2) has no measured readout — so the panel's two enzyme-to-lipid edges now rest
on the fit alone.

The published fit is unaffected: its fitted set and reviewed set still coincide, the identity is
still asserted, and `FigureS14B.pdf` and `FigureS15A.pdf` render byte-identically to before.

Open, and deliberately not decided here: the reviewed set hardcoded in
`moon_ms_display_edges()` is itself a subset of the published network, so it still hides edges
this fit scores — Enpp2 → the same two PA species, through its own catalyst instances. At 16
edges the whole fitted network could be drawn instead. The Enpp2 catalyst assignment is
excluded by the KO source audit as unverified autotaxin chemistry, which bears on that choice.
Whether Cebpb → Pld1 stays as an unscored extension is also open. Both are James's calls and
can be revisited with Aurelien.
