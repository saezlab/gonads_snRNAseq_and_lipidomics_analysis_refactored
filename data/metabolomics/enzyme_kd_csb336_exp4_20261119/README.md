# Transcription-factor and phospholipase knockdown lipidomics in primary hepatocytes (CSB336)

Input of `scripts/reports/csb336_lipidomics_fit.R` (Figure S10D) and of the stated
directional test in `scripts/reports/csb336_directional_readouts.R`. The first knockdown
round, CSB334 of 11 November 2026, is in
[`../enzyme_kd_csb334_exp2_20261111/`](../enzyme_kd_csb334_exp2_20261111/README.md).

The facility delivery is under `raw/<mode>/`; the analysis-ready tables built from it are
beside this file.

**Design.** Twenty-four wells, six arms in four consecutive blocks of six (wells 1-6, 7-12,
13-18, 19-24): Control, Cebpb, Pla2g4a, Pld1, Pld1+Pld2 (double) and Rxra. Arm membership is
read from the delivered column names and recorded in `raw/samples_csb336.csv`; the well number
gives the replicate block, as in CSB334.

**Delivery.** A tar from the lipidomics core facility (233,620,992 bytes, SHA-256
`038aee4939844302c8841b339460d0b040831430f611cfbd3359f282fa732540`) with one zip per ion mode:
757 positive-mode and 538 negative-mode features, the same 24 wells in both, and 9 QC
injections in positive mode against 7 in negative. As for CSB334, only the three curated
tables per mode are tracked here, under `raw/<mode>/` (TIC- and BMIS-normalised and raw); the per-contrast figures
in the delivery are not, being derivable. CRLF line endings were converted to LF on import.

The two modes are merged and deduplicated by
[Workflow 49](../../../docs/workflow_plans/49_lipid_feature_dedup.md), which keeps one row per compound, from the ion
with the higher pooled-QC mean: 1,295 delivered features become 851, and the 48 of excluded classes leave 803 lipids
in the fit. The `ion_mode` column of the results names the mode each value came from.
