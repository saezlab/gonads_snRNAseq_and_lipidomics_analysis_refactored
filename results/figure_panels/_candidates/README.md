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
