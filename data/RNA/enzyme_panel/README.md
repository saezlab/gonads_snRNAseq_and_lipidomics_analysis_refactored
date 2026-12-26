# Lipid-structure enzyme panels

Two panels live here. [Workflow 26](../../../docs/workflow_plans/26_enzyme_panel.md) scores
whichever one `--panel` selects, and checks the published values of the original panel on every
run whichever is scored.

| File | Rows | Role |
| --- | --- | --- |
| `enzyme_panel_97_list.csv` | 97 | The a priori panel of chain-length and saturation enzymes that the manuscript and the reviewer letter report, with the as-run t, FDR and calls of the November 2026 analysis kept for comparison. Default of `--panel=original`. |
| `enzyme_panel_expanded_list.csv` | 366 | The expanded lipid-structure panel, built by [`build_enzyme_panel_expanded.R`](../../../scripts/maintenance/build_enzyme_panel_expanded.R) from Gene Ontology. Selected with `--panel=expanded`. |
| `enzyme_panel_expanded_go_terms.csv` | 37 process terms, 79 activity terms | The terms the rule reads, the Figure 1 feature each process term serves, the group it assigns and the size of each term in the release used. |

## What the expanded panel is

It was defined in December 2026, after the results of the original panel were known, to cover
lipid-structure genes the 97 leave out — among them *Sgms1*, one of the five knockdown arms of
Figure 3, which the original panel does not contain. It is therefore **not a prespecified list**,
and nothing in the repository, the tables or the manuscript may describe it as one. The
`in_original_97` column separates the two halves, so any statistic can be read for the original
panel, for the 269 genes added here, or for the union, and `enzyme_panel_statistics.csv` reports
all three.

## What the panel has to cover

The scope is set by Figure 1: an enzyme belongs in the panel if it could feasibly have contributed
to the structural lipid differences that figure reports. Those are the class abundances of
Figure 1D and the acyl-chain length and saturation of Figure 1E–1H, so the panel has to reach
beyond chain length and saturation to the head group and backbone a chain is esterified to, to
storage and mobilisation, and to the reacylation that sets within-class composition. Each listed
process term carries, in `enzyme_panel_expanded_go_terms.csv`, the Figure 1 feature it serves.

## The inclusion rule

A gene is in the expanded panel if either

1. it is one of the 97 genes of the original panel, which are kept unconditionally and keep their
   published group; or
2. it is annotated, in the mouse-native Gene Ontology sets of MSigDB collection M5 (read through
   `msigdbr`; the release is recorded in the `annotation_release` column of both files), to at
   least one of the listed **biological-process** terms — each naming a step that fixes the
   structure of a cellular lipid: the acyl chain's length or saturation, its activation as a CoA
   thioester, the backbone and head group it is esterified to, its storage as a glyceride, or its
   exchange by deacylation and reacylation — and, where that term is a broad parent of more than
   25 annotated mouse genes, it also carries at least one **molecular-function** annotation naming
   a lipid- or acyl-substrate catalytic or lipid-transport activity. The molecular-function screen
   keeps the tricarboxylic-acid, AMP-kinase and glutathione-transferase genes that the broad
   parents also carry out of a panel of lipid enzymes; the narrower terms are specific enough to
   stand without it.

A gene takes the group of the **smallest** listed process term it belongs to, ties broken by the
lower GO identifier, so a specific step always decides over a parent. The molecular-function screen
is a rule over term names, not a typed list: a term qualifies when its name carries a lipid or acyl
substrate word and an enzyme-class word, is not a binding, regulator, receptor or protein-acylation
term, and covers at most 60 mouse genes. Three further activity classes are named in the script
because the elongation-cycle reductases, the sphingolipid and plasmanyl desaturases and the
acetyl-CoA carboxylases carry no term that names their lipid substrate.

Every row has a group; the `selection` column says which of the three routes admitted it
(`original panel`, `GO specific term`, `GO parent term with lipid enzyme activity`).

## Groups

The expanded panel adds three groups to the five of the original panel:

| Group | Original | Added | Total |
| --- | --- | --- | --- |
| De novo synthesis | 5 | 5 | 10 |
| Elongation cycle | 14 | 9 | 23 |
| Desaturation | 10 | 6 | 16 |
| Sphingoid base and N-acyl length | 12 | 42 | 54 |
| Acyl-CoA pool | 56 | 12 | 68 |
| Head group and backbone | 0 | 120 | 120 |
| Storage and mobilisation | 0 | 39 | 39 |
| Phospholipid remodelling | 0 | 36 | 36 |
| **Total** | **97** | **269** | **366** |

All five knockdown arms of Figure 3 are in the expanded panel: *Sgms1* (head group and backbone),
*Cers6* (sphingoid base and N-acyl length), *Elovl3* and *Elovl6* (elongation cycle) and *Scd1*
(desaturation). The rule readmits 80 of the 97 on its own evidence; the remaining 17 (*Aacs*,
*Acot13*, *Acsf2*, *Acss3*, *Cbr4*, *Cln5*, *Cyb5a*, *Desi1*, *Desi2*, *Hibch*, *Mblac2*, *Oxsm*,
*Ppt1*, *Ppt2*, *Slc27a6*, *Them4*, *Them7*) are carried by rule 1 alone. For 26 of the 80 the
rule's own group differs from the published one; the published group is what the table reports, so
the expanded panel's groups mix two conventions and are not a single consistent classification.

## Rebuilding

```sh
Rscript scripts/maintenance/build_enzyme_panel_expanded.R          # rewrite the two files
Rscript scripts/maintenance/build_enzyme_panel_expanded.R --check  # compare without writing
```

The builder reads nothing but `enzyme_panel_97_list.csv` and the installed MSigDB data, and stops
if a listed term is missing from the release or if a gene of the original 97 is lost.
