# Candidate panels

Panels rendered for a figure the manuscript does not yet carry. They have no manuscript
reference, so `docs/manuscript_index.json` does not index them and
`panel_manifest.csv` does not record them; `check_canonical_panels` skips this folder for
exactly that reason.

A candidate is either taken up — given a reference in the index, moved into `FigureN/` and
recorded in the manifest — or dropped, with the reason written up under
`fcgl_paper/misc/records/`.

| File | Offered for | Produced by |
|---|---|---|
| `ncb_young_multiome_validation.pdf` | A supplementary panel showing that sex-biased zonation reproduces in the Sarker 2026 young multiome cohort (task 2026-12-21 #19, commit `dd9ec56`). Undecided. | `scripts/reports/ncb_young_multiome_panel.R` |
| `ncb_tf_activity_validation.pdf` | A supplementary panel for the inferred transcription-factor layers: the same inference run on the Sarker 2026 cohort's own sex contrast agrees with ours in hepatocytes and in each zone (A-C), and their untouched ATAC half reproduces the published sex-specific liver DHS (D). Offered for Figure S14, after the network panels. Undecided. | `scripts/reports/ncb_tf_activity_validation_panel.R` |
| `fig3dg_sets.pdf` | One of four alternative arrangements offered for Figure 3's knockdown block, panels D to G, on 27 December 2026; the `armrows` arrangement was taken up and is now Figure 3E. Each arm against each prespecified lipid set and a pooled column of everything else: five rows by five columns of species, with the set's median solid and the reference median its rank-sum test used dashed. 576 x 206 pt. Not taken up. | `scripts/reports/figure3_knockdown_block_sets.R` |
| `fig3dg_matrix.pdf` | The same five arms as one table: markers over the eighteen lipid classes and the four sets, area the size of the median knockdown t, filled where it fell. 576 x 196 pt. Not taken up. | `scripts/reports/figure3_knockdown_block_matrix.R` |
| `fig3dg_forest.pdf` | The location shift of each set against its own reference with a 95% interval, five arms per set. 236 x 212 pt, the smallest of the four. Not taken up. | `scripts/reports/figure3_knockdown_block_forest.R` |
| `fig3dg_*_block.pdf` | For each of the three candidates not taken up, the whole D-to-G block drawn at 576 pt wide with its panel letters, so that the arrangement can be judged against the 576 x 381 pt the block occupied before 27 December 2026. Previews, not panels: the schematic is Figure 3D's own producer and the efficiency and chain-length panels are rebuilt from the same tables Figure 3E now reads. | `fkb_block()` of `scripts/reports/figure3_knockdown_block_common.R`, called by each candidate script |
