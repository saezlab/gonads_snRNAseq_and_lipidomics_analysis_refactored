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
| `cf453_chain_axis_by_diet.pdf` | The N-acyl chain axis of CF453 on each diet, drawn on Figure 7's 170 x 130 pt panel page. Offered for the Figure 7I slot, to carry Figure 3's chain-length result into the diet cohort. Undecided. | `sbd_panel_s25f()` of `scripts/reports/cf453_sex_bias_by_diet.R`, saved with `manuscript_panel_graphics(..., msp_page_mm(170), msp_page_mm(130))` |
| `cf453_chain_axis_by_diet_no_key.pdf` | The same panel without the SD/WD shape key, which Figure 7G already carries two rows above; the plot rectangle is 100.4 pt tall instead of 90.5 pt. Undecided. | As above, with `ggplot2::guides(shape = "none")` |
| `cf453_Cers6_by_sex_and_diet.pdf` | `Cers6` expression by gonadal sex and diet in CF453, in the box format of Figures 7B, 7C and 7E, on Figure 7's 170 x 130 pt panel page. Offered for the Figure 7I slot. Undecided. | `sbd_panel_s25g()` of `scripts/reports/cf453_sex_bias_by_diet.R`, saved at the same page size |
| `fig3dg_sets.pdf` | Four alternative arrangements of Figure 3's knockdown block, panels D to G. Each arm against each prespecified lipid set and a pooled column of everything else: five rows by five columns of species, with the set's median solid and the reference median its rank-sum test used dashed. 576 x 206 pt, in Figure 3G's slot. Undecided. | `scripts/reports/figure3_knockdown_block_sets.R` |
| `fig3dg_matrix.pdf` | The same five arms as one table: markers over the eighteen lipid classes and the four sets, area the size of the median knockdown t, filled where it fell. 576 x 196 pt, in Figure 3G's slot. Undecided. | `scripts/reports/figure3_knockdown_block_matrix.R` |
| `fig3dg_forest.pdf` | The location shift of each set against its own reference with a 95% interval, five arms per set. 236 x 212 pt, a third of Figure 3G's area. Undecided. | `scripts/reports/figure3_knockdown_block_forest.R` |
| `fig3dg_armrows.pdf` | Panels E, F and G merged into one grid: a row per arm, read left to right as target depletion, chain-length effect, set effect. 452 x 296 pt, with the design schematic beside it the whole block is one row. Undecided. | `scripts/reports/figure3_knockdown_block_armrows.R` |
| `fig3dg_*_block.pdf` | For each of the four candidates, the whole D-to-G block drawn at 576 pt wide with its panel letters, so that the arrangement can be judged against the 576 x 381 pt the live block occupies. Previews, not panels: the schematic is Figure 3D's own producer and the efficiency and chain-length panels are rebuilt from the same tables as Figures 3E and 3F. | `fkb_block()` of `scripts/reports/figure3_knockdown_block_common.R`, called by each candidate script |
