# Enzyme-knockdown lipidomics in primary hepatocytes (CSB334)

Input of [Workflow 07](../../../docs/workflow_plans/07_validation_experiments.md#enzyme-knockdown-lipidomics-figure-s11cd)
`--enzyme-kd-only` (Figure S13A–B, the knockdown component of Table S15).

**Design.** Hepatocytes from two wild-type female C57BL/6J mice, pooled and plated at
200,000 cells per collagen-coated 6-well well, were transfected with one siRNA per well:
Neg2 (control), Cers6, Elovl3, Elovl6, Scd1 or Sgms1 (CSB334, October 2026). The 24 wells
are four consecutive sets of the six conditions, in that order (wells 1–6, 7–12, 13–18,
19–24). At 48 h, 80% of each well went to lipidomics and 20% to RNA-seq. The lipid
sample `CSB334 n` and RNA library `n` therefore come from the same well. The paired RNA
fit is Table S20a and the CSB334 rows of Table S19. Elovl3 is not expressed in these
cells (Neg2 CPM < 0.1, Table S19); the siRNA ordered against Elovl3 depletes Elovl1
instead (log2FC −2.0, Table S20a), so the manuscript reports this arm as an Elovl1
knockdown. Sample and contrast labels keep the name of the siRNA as ordered (`Elovl3`).

**Delivery.** `20261111_Lipidomics_Hepatocytes_Exp2.tar` from the lipidomics core
facility, received 11 December 2026 (271,742,464 bytes, SHA-256
`4cad591adf57c2583421699c380e82ce532654f4f550f98e7d514e4c8e44ced5`; kept on the
DO-0012 analysis share under `fcgl_paper/archive_20261209/primary_heps_lipidomics/`). It
holds one zip per ion mode:

| Zip | Bytes | SHA-256 |
| --- | --- | --- |
| `20261111_Lipidomics_Hepatocytes_Exp2_neg.zip` | 122,933,002 | `e5a9aa0e363179144935433a8553a0ccdfff47ccd1452de1ceb584c72e4db465` |
| `20261111_Lipidomics_Hepatocytes_Exp2_pos.zip` | 148,806,239 | `19b9ddaecc20dc2016f4b3952565a81797099846957c016473e7c2e5ecd85db7` |

Each `20261111_Lipidomics_Hepatocytes_Exp2/<mode>/` folder holds the three curated
MS-DIAL tables from that zip, `RawData/RawData_curated_raw.txt`,
`Normalized_TIC/Normalized-TIC_curated_TIC.txt` and
`Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt`, converted from CRLF to LF and
otherwise unchanged. The per-file hashes of the delivered and stored bytes are in
[`docs/provenance/enzyme_knockdown_import_20261211.csv`](../../../docs/provenance/enzyme_knockdown_import_20261211.csv).
Each table has 24 samples and 9 pooled-QC injections, in one batch. The workflow reads
only `Normalized_TIC`. The rest of the delivery (elution-pattern images, the facility's
pairwise t-tests, plots) is not needed by any workflow; the raw spectra are to be
deposited at MetaboLights with the other lipidomics.

`samples.csv` lists each sample's well, siRNA, the delivery's class label, its
replicate block and its injection order (identical in both modes). The workflow checks
it against the table headers. Sources for the design are the Benchling entries
CSB334 "Primary hep RNAi" (condition and well numbering) and CSB334_01 (RNA libraries).

## CSB336 (Exp4): transcription-factor and phospholipase knockdowns, positive mode only

**Design.** Twenty-four wells, six arms in four consecutive blocks of six (wells 1-6, 7-12,
13-18, 19-24): Control, Cebpb, Pla2g4a, Pld1, Pld1+Pld2 (double) and Rxra. Arm membership is
read from the delivered column names and recorded in `samples_csb336.csv`; the well number
gives the replicate block, as in CSB334.

**Delivery.** `20261119_Lipidomics_Hepatocytes_Exp4.tar`, received 21 December 2026
(136,402,432 bytes, SHA-256
`6d3d807cd22300e5a7d61ea9109eae61a41b97af09a13ebd894b457cec2c8a23`; kept under
`fcgl_paper/misc/data/primary_heps_lipidomics/`). **Positive mode only: the negative-mode
half has not been delivered.** 747 features. As for CSB334, only the three curated tables
per mode are tracked here (TIC- and BMIS-normalised and raw); the per-contrast figures in
the delivery are not, being derivable. CRLF line endings were converted to LF on import.

**Status.** Ingested on James's instruction to proceed with positive mode alone
(21 December 2026). Figure S16A and the Table S20b contrasts still need the negative half:
nothing downstream is fitted from this delivery yet.
