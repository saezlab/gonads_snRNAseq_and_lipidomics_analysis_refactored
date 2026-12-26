# Transcription-factor and phospholipase knockdown lipidomics in primary hepatocytes (CSB336)

Input of `scripts/reports/csb336_lipidomics_fit.R` (Figure S17B) and of the prespecified
directional test in `scripts/reports/csb336_prespecified_readouts.R`. The first knockdown
round, CSB334 of 11 November 2026, is in
[`../enzyme_kd_csb334_exp2_20261111/`](../enzyme_kd_csb334_exp2_20261111/README.md).

The facility delivery is under `raw/<mode>/`; the analysis-ready tables built from it are
beside this file.

**Design.** Twenty-four wells, six arms in four consecutive blocks of six (wells 1-6, 7-12,
13-18, 19-24): Control, Cebpb, Pla2g4a, Pld1, Pld1+Pld2 (double) and Rxra. Arm membership is
read from the delivered column names and recorded in `raw/samples_csb336.csv`; the well number
gives the replicate block, as in CSB334.

**Delivery, in two parts.** The first tar, received the morning of 21 December 2026
(136,402,432 bytes, SHA-256
`6d3d807cd22300e5a7d61ea9109eae61a41b97af09a13ebd894b457cec2c8a23`), held positive mode
alone. A **revised tar replaced it the same evening** (233,620,992 bytes, SHA-256
`038aee4939844302c8841b339460d0b040831430f611cfbd3359f282fa732540`), adding the negative
half as a second zip beside the first.

**The revised tar's positive zip is byte-identical to the one already tracked** - all three
curated tables match to the byte - so nothing positive-mode was reprocessed and no
positive-mode result changed when the negative half was ingested. That was checked, not
assumed.

757 positive-mode and 538 negative-mode features, the same 24 wells in both, and 9 QC
injections in positive mode against 7 in negative. As for CSB334, only the three curated
tables per mode are tracked here, under `raw/<mode>/` (TIC- and BMIS-normalised and raw); the per-contrast figures
in the delivery are not, being derivable. CRLF line endings were converted to LF on import.

**The two modes are merged and deduplicated, as for every other lipidomics data set here**
(James, 21 December 2026; the first fit, earlier that day, kept them apart).
[Workflow 49](../../../docs/workflow_plans/49_lipid_feature_dedup.md) keeps one row per compound,
from the ion with the higher pooled-QC mean, and turns the 1,295 delivered features into 851;
the 48 of excluded classes then leave 803 lipids in the fit (851 and 803 since 24 December
2026, when Workflow 49 stopped merging BMP into the PG of the same formula and stopped
letting isomeric pairs set the cross-mode shift; 847 and 799 before). The `ion_mode` column of the
results names the mode each value came from. Negative mode is where the acidic phospholipids
live - PA, PI, PS, PG - and cardiolipin; positive mode carries the neutral lipids, TG and DG
above all.

**Status.** Both modes ingested, merged and fitted (21 December 2026);
`scripts/reports/csb336_lipidomics_fit.R` was renamed from `csb336_positive_mode_fit.R` at
that point.
