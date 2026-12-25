# Figure S14B, Figure S15A and the MOON route sentence, on the deduplicated fit

Drafted 22 December 2026, after `48f5a5f` rebuilt Figure S14B from the refit on the deduplicated
1,069-lipid panel and made it draw the whole fitted network. Nothing here has been put into the
manuscript Doc. James reads these drafts first; the Doc then takes them as tracked suggestions.

Every number below comes from the promoted files, and the file it comes from is named. Nothing is
estimated.

- Network and node attributes: `results/causal_modelling/factor1_current/layers{4,6}_thresholds/`
- Panel data: `results/current/03_gonadal_sex_biased_regulatory_circuitry/cosmos_manuscript_panels/`
- Grid: `results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS17.csv`
- Knockdown readouts: `.../in_vitro_validation/tf_knockdown_csb336/csb336_prespecified_readouts.csv`
- Fit comparison: `results/causal_modelling/factor1_current/README.md`

## What the fit now says, in one place

| | Published fit (1,254 lipids) | This fit (1,069 lipids) |
| --- | --- | --- |
| Lipid observations mapped | 423 | 399 |
| Edges at 0.75/0.75, 4 layers | 138 | 16 |
| Edges at 0.75/0.75, 6 layers | 177 | 16 |
| Node Jaccard, 4 vs 6 layers | — | 1 (the two depths are the same network) |
| Upstream TFs / observed lipids | — | 5 / 2 |
| PA species on the signed route | 3 | 2: PA(16:1_18:2), PA(18:1_18:2) |
| Pla2g4a to LPC | yes | no, at every cutoff tried down to 0.25/0.25 |
| Grid pairs retaining the signed route | — | 18 of 330 |

PA(16:0_18:2) scores 0.491, below the 0.75 primary cutoff. It returns at 0.50/0.50, 0.50/0.40 and
0.25/0.25, at both depths. Method, cutoffs, currency policy and pruning are Aurelien's, unchanged;
only the lipid panel differs.

Drawn, after collapsing the four enzyme reaction instances into catalyst-to-lipid edges: 13 edges
over 13 nodes, in four columns.

```
Layer 4   Klf10 -| Mycn,  Tbx2 -| Mycn,  Rora -| Cebpa,  Nr2f1 -> Rxra,  Nr4a2 -> Rxra
Layer 3   Mycn -> Enpp2,  Cebpa -> Pld1,  Rxra -> Pld1,  Cebpb -> Pld1 (unscored extension)
Layer 2   Pld1 -> PA(16:1_18:2),  Pld1 -> PA(18:1_18:2)
          Enpp2 -> PA(16:1_18:2), Enpp2 -> PA(18:1_18:2)
```

## 1. Figure S14B legend — replacement

**Currently reads:**

> B. Signed, directed transcription factor-to-lipid network inferred from MOFA Factor 1 using
> COSMOS+ (Dugourd et al. 2024). Edges tested by knockdown are marked, and those not supported
> experimentally are indicated. Upstream nodes, transcription factors with |Factor 1 activity| > 2;
> Rxra and Pld1 scores are inferred by MOON.

**Proposed:**

> B. Signed, directed transcription factor-to-lipid network inferred from MOFA Factor 1 using
> COSMOS+ (Dugourd et al. 2024), shown in full: every edge the fit retains at primary and secondary
> MOON score cutoffs of 0.75 is drawn, and none is selected by hand. The network is the same at four
> and six scoring layers (16 edges, 16 nodes; node Jaccard 1). Columns, scoring layer. Upstream
> nodes, transcription factors with |Factor 1 activity| > 2 (gray outline); intermediate node scores
> are inferred by MOON. Node colour, signed MOON score for genes and measured gonadal contrast for
> lipids (blue, testes-associated; red, ovaries-associated; gray, unscored). Enzyme reaction
> instances are collapsed into the catalyst-to-lipid edge they mediate, with the reaction identifier
> and both signed legs retained in the source data. Orange, a lipid measured after knockdown of that
> enzyme in CSB336; orange outline, a gene targeted by one of the five prespecified designs.
> Cebpb→Pld1 (gray node, dashed) is a literature-supported extension carrying no MOON score, drawn
> because Cebpb, not Cebpa, is the factor the audited promoter study supports; the fitted Cebpa→Pld1
> edge is shown in purple to mark that its prior citation is disputed. Crossed dashed edges,
> transcriptional steps the knockdowns did not support (Figure S16B).

*Why each change.* "Shown in full" and the "none selected by hand" clause are the substantive
addition: the previous panel drew a reviewed subset, so a reader could not tell the figure from the
fit. The Enpp2 arm and Rora→Cebpa were invisible before. The Cebpa/Cebpb sentence is new and is the
part most worth your eye — see the open question below.

## 2. Figure S15A legend — no change needed

> A. Stability of the COSMOS+ network across MOON score cutoffs and network depth (four or six
> layers), shown as node Jaccard similarity to the reference network.

Still accurate. The panel is rebuilt from this fit but the legend makes no claim that moved.
Optionally add, if you want the depth result stated rather than only plotted:

> At the selected cutoffs the four- and six-layer networks are identical.

## 3. The route sentence in Results — replacement

In the paragraph beginning *"Because correlation cannot establish direction…"*.

**Currently reads:**

> In the TF→lipid direction, the best-supported route ran from Nr2f1 and Nr4a2, two transcription
> factors with high inferred Factor 1 activity, through their heterodimer partner Rxra to Pld1 and
> the phosphatidic acids PA(16:0_18:2), PA(16:1_18:2) and PA(18:1_18:2) (Figure S14B). This route
> was stable across network depths at the primary MOON score cutoff (Figure S15A; Table S17).

**Proposed:**

> In the TF→lipid direction, the fitted network was small and contained two routes to the same
> lipids (Figure S14B). The first ran from Nr2f1 and Nr4a2, two transcription factors with high
> inferred Factor 1 activity, through their heterodimer partner Rxra to Pld1 and the phosphatidic
> acids PA(16:1_18:2) and PA(18:1_18:2); the second ran from Klf10 and Tbx2 through Mycn to Enpp2
> and the same two species. The network was identical at four and six scoring layers (Figure S15A;
> Table S17). A third phosphatidic acid, PA(16:0_18:2), scored just below the primary cutoff (0.491
> against 0.75) and entered the network at lower cutoffs, and the Pla2g4a route to
> lysophosphatidylcholine was not retained at any cutoff we examined.

*Why.* Three changes of substance: two of the three phosphatidic acids rather than three; a second
route that the published display could not show; and the two routes the earlier fit carried but this
one does not, stated rather than left out. The "stable across network depths" claim is strengthened,
not weakened — the two depths now give the same network.

## 4. Elsewhere in the same paragraph — smaller edits

- *"the enzyme designs behaved as specified"* — still true of the experiment, but Pld1→PA(16:1_18:2)
  is now on the panel and CSB336 has no row for that species at all (`measured = FALSE`, no arm). If
  you want the panel and the text to agree, add: "PA(16:1_18:2) was not annotated in the
  negative-mode delivery and so has no knockdown readout."
- *"Cebpb was tested in place of the fitted Cebpa-Pld1 edge, as a literature-supported extension"* —
  keep, and it now matches the panel exactly, because Cebpa→Pld1 is drawn rather than hidden. The
  parenthesis is the only place the reader is told why two genes point at Pld1.
- **Pld2 and Pla2g4a** are named as knockdown arms throughout. That stays correct: they were tested.
  What must not survive is any sentence implying the fit places them on a route to a lipid. The
  Methods paragraph at index 171958 and the KO-audit paragraph at 176372 both need a read for that.

## 5. Two things I could not settle, which are yours

**a. Cebpa and Cebpb both point at Pld1 now.** The fit scores Cebpa→Pld1; the source audit says the
promoter study behind that prior edge supports CEBPB, not CEBPA. While the panel drew a reviewed
subset, the edge could simply be omitted. Now that the panel is the fit, omitting it would mean
showing a "full fitted network" that has been edited, so it is drawn and marked disputed. The result
is two arrows into Pld1 from two different genes. The alternative is to keep the fit-draws-itself
rule but carve out source-disputed edges, which re-opens exactly the hand-selection the rule removes.
I have taken the first reading; say if you want the second.

**b. Neither drawn PA edge is supported by CSB336.** Of the two species on the panel:

| species | on panel | CSB336 |
| --- | --- | --- |
| PA(16:1_18:2) | yes | **never measured** (`measured = FALSE`, no arm) |
| PA(18:1_18:2) | yes | Pld1 arm −0.23, adj.P 0.18 (ns); Pld1+Pld2 arm −0.43, adj.P 0.020 |
| PA(16:0_18:2) | **no** (scores 0.491) | Pld1 arm −0.31, adj.P 0.041, as predicted |

So the species the Pld1 knockdown did support is the one this fit drops, and the two it draws are
one unmeasured and one not significant in the Pld1 arm. That is not a reason to change the figure —
the fit is the fit — but the Results text should not leave an impression the readouts do not carry.

## 6. One possible inconsistency in the current text, for you to check

The Results paragraph states: *"of the three prespecified species, PA(18:1_18:2) is annotated in the
delivery and the other two are not."* The readouts table disagrees for one of them:
`PA(16:0_18:2)` is `measured = TRUE` with values in all five arms (Rxra −0.90, adj.P 2.4 × 10⁻⁶;
Pla2g4a −0.67, 9.4 × 10⁻⁵; Pld1 −0.31, 0.041; Cebpb −0.26, 0.094; Pld1+Pld2 −0.18, 0.25). Only
`PA(16:1_18:2)` is unmeasured. Either the sentence predates `95c83b0` (when both ion modes were
ingested and fitted) or "annotated in the delivery" means something narrower than the table's
`measured` column. I have not changed it, because I cannot tell which.

Smaller, same paragraph: the text gives the Rxra-arm PA(18:1_18:2) result as FDR 6.1 × 10⁻⁵; the
readouts table gives 7.35 × 10⁻⁵ for the same arm and species. The log2 fold change (−0.76) matches.
Worth one check of which table the sentence was written from.
