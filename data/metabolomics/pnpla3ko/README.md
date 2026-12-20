# Pnpla3 knockout liver lipidomics (tissue, April 2025)

Input of the Pnpla3 block of Figure 3: the knockout's lipidome against its own controls,
beside the sex difference measured in the same run. The figure's point is a negative one,
so the panel is drawn only because the positive control in the same experiment — gonadal
sex — is large.

**Design.** Whole liver from 21 mice, in one batch, with 8 pooled-QC injections:

| Group | n | What it is |
| --- | --- | --- |
| `Female-KO` | 9 | Pnpla3 knockout females |
| `Female-Ctrl` | 7 | control females |
| `Male-Ctrl` | 5 | control males |

There is **no male knockout group**, so the only genotype contrast the data support is within
females, and the only sex contrast is within controls. The two contrasts share the control
females, which is why they are fitted in one model and reported as two coefficients rather
than plotted against each other.

**What the delivery does not record.** Age, diet, body weight, time of sacrifice, the knockout
allele and the colony's background strain are **not** in the export, and no sample sheet came
with it. Everything above is read from the facility's own column headers
(`Class`, `File type`, `Injection order`, `Batch ID`) and from the sample names, which carry the
mouse ID and the group (`Pnpla-14_Female-KO`). The group labels are the facility's, i.e. the
genotype as it was submitted; no genotyping result is part of this delivery. Nothing in the
manuscript may state the allele until that is confirmed from the colony records.

**Files.** `20250424_TissueLipidomics/<mode>/` holds the two curated MS-DIAL tables this
repository uses, converted from CRLF to LF and otherwise unchanged:

| File | Features | Samples |
| --- | --- | --- |
| `pos/Normalized_TIC/Normalized-TIC_curated.txt` | 812 | 21 + 8 QC |
| `neg/Normalized_TIC/Normalized-TIC_curated.txt` | 394 | 21 + 8 QC |
| `pos/RawData/RawData_curated.txt` | 812 | 21 + 8 QC |
| `neg/RawData/RawData_curated.txt` | 394 | 21 + 8 QC |

Both modes carry the same 21 samples in the same injection order. The analysis reads
`Normalized_TIC` only, the normalisation used for every other lipidomics cohort here; the
`RawData` tables are kept so the normalisation can be checked. The rest of the delivery
(per-contrast folders of the facility's own t-tests, ANOVA heatmaps, PCA plots, QC-precision
plots, elution-pattern images and a one-sheet workbook of the positive-mode TIC table) is not
read by any workflow and is left where it was delivered.

**Provenance.** Delivered as a plain directory on the DO-0012 analysis share,
`james_misc/pnpla3ko_lipidomics/20250424_TissueLipidomics` (dated 24 April 2025, given to this
analysis on 20 December 2026). Per-file byte counts and SHA-256 of both the delivered and the
stored copies are in
[`docs/provenance/pnpla3ko_lipidomics_import_20261220.csv`](../../../docs/provenance/pnpla3ko_lipidomics_import_20261220.csv).
The raw spectra are to be deposited at MetaboLights with the other lipidomics.

**Sample key.** `samples.csv` is derived from the positive-mode header block, one row per
mouse, with `delivery_class`, `batch` and `injection_order` kept exactly as delivered so that
the reader can check the header it was built from.

**Reading.** [`scripts/reports/pnpla3_ko_lipidomics.R`](../../../scripts/reports/pnpla3_ko_lipidomics.R)
cleans both modes by the same rules as the other hepatocyte lipidomics
(`scripts/core/validation_enzyme_kd.R`: internal standards and isotope-labelled features out,
one ion per annotation, the repository's excluded classes out) and fits log2 TIC with limma.
1,206 delivered features become **934 lipids**: 20 internal standards, 204 lower-QC repeat ions,
41 excluded classes and 7 acyl-sphingolipid ontologies are dropped. Every fate is written out in
`pnpla3ko_feature_ledger.csv`.
