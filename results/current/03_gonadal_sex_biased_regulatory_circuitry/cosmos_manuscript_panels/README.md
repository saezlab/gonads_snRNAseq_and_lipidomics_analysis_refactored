# COSMOS+ manuscript panels: Figure S12B source data and Table S17

`scripts/moon/ancillary/render_factor1_manuscript_panels.R`, run on
13 December 2026 with cosmosR 1.21.2 at the commit recorded in the fit
manifests (b2ed195). It re-extracts all 330 valid cutoff pairs (165 at 4 and
165 at 6 layers) from the saved fits, verifies every saved grid count and both
selected networks (4 layers: 138 edges, 94 nodes, 8 TFs, 13 lipids; 6 layers:
177 / 117 / 9 / 13), and writes:

- `../supplementary_tables/TableS17.csv`: every pair with network size, signed
  Nr2f1/Nr4a2 → Rxra → Pld1 → PA route status (retained in 32 pairs) and node
  Jaccard against the selected 4-layer network (0.80 for the selected 6-layer
  network).
- `../supplementary_tables/TableS17_node_membership.csv`: the nodes of every pair.
- `FigureS12B_*.csv`: nodes, edges, fitted paths, source audit and knockdown
  designs of Figure S12B.
- `input_sha256.csv`: inputs.

The S12B and S13A panels from this run match the canonical panels (S12B SVG
byte-identical; the PNGs differ only in rendering).
