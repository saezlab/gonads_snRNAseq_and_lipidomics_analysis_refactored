# Figure 6 validated-gene rewiring check

Written by the validated-gene section of `scripts/figures/figure_6.R` from the
complete Workflow 16 edge table, which is tracked as
`../cf453_rewiring/source_data/cf453_rewiring_edges.csv` (the same table as
`cf453_rewiring/tables/edges.csv`, which stays ignored at that path).
Imported on 12 December 2026 from `fcgl_paper/fig6_validated_genes/`;
provenance in `docs/provenance/offrepo_data_import_20261212.csv`. Rerun on the
reprocessed CF453 hepatocytes on 16 December 2026, and again on 23 December 2026
on the deduplicated CF453 lipidome (Workflow 49): the correlation matrix is now
966 lipids wide, not 1,129, so every row of `rewiring_summary.csv` moved. The
sizes and checksums recorded for these four files in
`docs/provenance/offrepo_data_import_20261212.csv` describe the 12 December
import, not the current bytes.

`rewiring_summary.csv` summarises, `validated_gene_edges.csv` lists the edges of
the knockdown-validated genes, `anchor_reproduction.csv` reproduces the anchor
gene shifts and `background_rewiring_per_gene.csv.gz` gives the per-gene
background.
