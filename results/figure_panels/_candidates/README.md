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
| `enzyme_panel_zonation.pdf` | The 89 hepatocyte-expressed enzymes of Figure 3's a priori chain-length panel, placed on Figure 6A's axes: 28 are zonated, all but one on the identity line, and the exception, `Elovl3`, is the single enzyme of the panel that Figure 6 selects. `Cers6` is periportal in both gonadal sexes. Offered for a new bottom row of Figure 6, beside Figures S22F and S22G, on a 175 x 155 pt page at 100%. Undecided. | `scripts/reports/enzyme_panel_zonation_candidate.R` |
