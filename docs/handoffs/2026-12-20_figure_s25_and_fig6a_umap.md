# Figure S25, and the real CF453 UMAP in Figure 6A (20 December 2026)

Branch `james/revision-20261219`, commits `4706c99` and `d910330`, sitting on `e8cdc97`.

## Why

Two gaps. The CF453 western-diet cohort — the one Figure 6 rests on — had **no supplementary figure
showing its cell-type annotation**: 345,861 nuclei from 28 mice, reprocessed on 16 December, with
nothing in the supplement a reviewer could use to judge the labels. And Figure 6A's study-design
cartoon carried a **hand-drawn UMAP icon**, `data/cohorts/cf453/artwork/umap_icon.png`, which is a
picture of an embedding rather than the embedding.

## Figure S25 (`scripts/figures/figure_s25.R`, new)

Five panels, from the reprocessing outputs already tracked in `data/cohorts/cf453/reprocessed/`:

| Panel | Shows |
|---|---|
| **A** | The UMAP, coloured by cell type |
| **B** | Marker expression per cell type (the dot matrix) |
| **C** | Cell-type composition by sex × diet group |
| **D** | Agreement with the published scANVI labels, as a confusion matrix |
| **E** | Nuclei per mouse |

### The embedding-structure diagnostic in S25A

The hepatocytes in S25A form two clean lobes, each split into petal-like lobules. That shape invites
a reviewer to ask whether it is batch structure and whether the data need integrating. The panel now
**answers the question with a computed statistic instead of leaving it to the eye**, and the numbers
are written to
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/tables/umap_embedding_structure.csv`:

- A 2-means partition of the 272,037 hepatocyte nuclei's coordinates recovers **sex at 99.8%**. The
  same partition recovers **sequencing run at 50.6%** and **diet at 50.2%** — that is, chance.
- Within each mouse, the first principal component of the embedding correlates with `nFeature_RNA`
  at **median |r| = 0.73**. The petals are per-mouse clouds stretched along sequencing depth.

So the structure is sex and depth, not batch. **No Harmony integration was run, deliberately.** The
reasons, for the record: these unintegrated labels already agree with the published *integrated*
scANVI labels for 99.8% of 286,075 matched nuclei (that is panel D); integrating on sample or run
would flatten the sex separation, which is the paper's subject; and nothing downstream of Figure 6
uses the embedding — the pseudobulks are per mouse per cell type and the zonation scores come from
marker sets. The embedding is a display, and it is now described accurately rather than silently.

### Layout fixes found by looking at the proof

Panel D's subtitle was clipped, its diagonal counts were wider than their tiles, and panel C's four
group labels ran together on one line. Fixed by wrapping the subtitle, angling D's x labels 45°,
abbreviating **only** the five counts at or above 10,000 to thousands so every disagreement stays
exact, and setting two-line group labels (`F / SD`, `F / WD`, `M / SD`, `M / WD`).

### A stale path that had been silently doing nothing

`scripts/figures/assemble/assemble_supp_figures.py` still pointed at `fcgl_paper/supp_figures`, which
moved under `fcgl_paper/misc/data/` on 12 December. Every `figure_sN.R`'s trailing assembly call had
therefore been printing an empty panel list and writing nothing. Fixed, and Figure 25 added to `FIGS`.
It now reports `S25: 159 x 244 mm, 5 panels, 0 placeholders`. Checked that it writes only
`FigureS25.pdf` and does not touch the 2 December files beside it.

## Figure 6A (`scripts/reports/cf453_study_design_panel.R`)

`sdp_umap_raster()` replaces the icon with the cohort's own embedding, read from
`data/cohorts/cf453/reprocessed/umap_coordinates.csv.gz` and `nuclei.csv.gz`, rasterised at 300 dpi
and placed in the cartoon. It falls back to the icon if either file is missing, so the script still
runs in a clone without them.

- **Hepatocytes are coloured by sex** — `#e54141` female, `#4173d8` male, the gonadal palette's own
  Ovaries and Testes colours, so 6A agrees with every other panel in the paper. Everything else is
  one grey, `#B3B3B3`.
- **Cluster 7 is greyed out.** It is the far-right hepatocyte island, 2,847 nuclei, and the one
  hepatocyte cluster carrying low-level immune and endothelial markers (S25B: Ptprc 0.08, Adgre1
  0.07, Clec4g 0.16, Reln 0.17). It is excluded **by cluster id**, not by a coordinate box, so the
  rule cannot drift if the embedding is ever recomputed. This is why `umap_coordinates.csv.gz`
  carries a `cluster` column.
- Points are drawn in one shuffled order at alpha 0.35, so neither sex sits on top of the other.
- `d910330` also **doubles the arrow length** in the cartoon: the arms, the instrument, the UMAP
  raster and the assay labels all move down by 4.5 mm and the panel grows from 70.5 to 75 mm. The
  panel's y-range equals its height in millimetres exactly, so nothing else rescales.

## Provenance of the new embedding file

`umap_coordinates.csv.gz` comes from a **full re-run of the CF453 reprocessing** from `imported.rds`
on the cluster, not from a side computation. That re-run reproduced every tracked output of the
16 December run **byte for byte**: `cluster_filter.csv`, `cluster_annotation.csv`,
`zonation_score_per_nucleus.csv.gz` (sha256 `16dd0ce7…` on both sides) and all 345,861 labels, groups
and counts in `nuclei.csv.gz`. The coordinates therefore belong to the same run as the tracked
labels.

## Documentation and the manuscript

- `docs/manuscript_index.json`: five `FigS25A`–`E` entries, and Fig6A's assets now name the two
  reprocessing CSVs instead of `umap_icon.png`.
- The **full Figure S25 legend (A–E)** is in the manuscript Google Doc as a tracked suggestion,
  inserted after the S24E legend.
- `results/figure_panels/Figure6/Figure6A.pdf` was regenerated and pushed to Dropbox; the rclone hash
  matches the repository copy. The Dropbox version it replaced was the old icon panel, a known
  repository output, so no hand-made file was overwritten.

**Figure 6A is assembled by hand in Illustrator**, so the new 6A has to be placed there; the repository
render is the source, not the final artwork.
