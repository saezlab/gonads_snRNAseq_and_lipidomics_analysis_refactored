# Pnpla3 heterozygous knockout liver lipidomics (tissue, April 2025)

Input of Figure S10C (the design is drawn in S10B): the heterozygous knockout's lipidome against its own
controls, beside the sex difference measured in the same run. The figure's point is a negative one,
so the panel is drawn only because the positive control in the same experiment — gonadal
sex — is large.

**Design.** Whole liver from 21 mice, in one batch, with 8 pooled-QC injections:

| Group | n | What it is |
| --- | --- | --- |
| `Female-KO` | 9 | Pnpla3 heterozygous knockout (hetKO, +/−) females |
| `Female-Ctrl` | 7 | control (+/+) females |
| `Male-Ctrl` | 5 | control (+/+) males |

There is **no male hetKO group**, so the only genotype contrast the data support is within
females, and the only sex contrast is within controls. The two contrasts share the control
females, which is why they are fitted in one model and reported as two coefficients rather
than plotted against each other.

**Genotype.** The mice called `KO` in the delivery are **heterozygous knockouts**, compared with
controls (James, 24 December 2026: "the lipidomics and sci data here is definitely hetKO vs
control"). The same holds for the sci-RNA-seq of this colony. Homozygous knockouts were used
for some RNA FISH only, never for lipidomics or sci-RNA-seq. The allele is
`B6N.129S6-Pnpla3tm1Eek/J`, [JAX 020621](https://www.jax.org/strain/020621), the deletion described by
Basantani et al., J Lipid Res 2011;52:318-29.
The laboratory notebook agrees mouse by mouse: the animal lists of entries CSB245 (batch 1, 9
mice) and CSB256 (batch 2, 12 mice) cover all 21 mice of `samples.csv`, and give het or −/+ for
the nine `Female-KO` mice and wt or +/+ for the twelve controls. File names, sample IDs, the group
labels and the `genotype` column of `samples.csv` keep the delivery's `KO`; text and figures say
hetKO.

**What the delivery does not record.** Zygosity, age, diet, body weight, time of sacrifice, the knockout
allele and the colony's background strain are **not** in the export, and no sample sheet came
with it. The design above, apart from the zygosity, is read from the facility's own column headers
(`Class`, `File type`, `Injection order`, `Batch ID`) and from the sample names, which carry the
mouse ID and the group (`Pnpla-14_Female-KO`). The group labels are the facility's, i.e. the
genotype as it was submitted; no genotyping result is part of this delivery.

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
reads the deduplicated table of [Workflow 49](../../../docs/workflow_plans/49_lipid_feature_dedup.md),
`data/lipidomics/pnpla3ko_liver_20250424/pnpla3ko_liver_20250424_lipids.csv`, through the same
function as the other hepatocyte lipidomics (`scripts/core/validation_enzyme_kd.R`), and fits log2
TIC with limma. Workflow 49 turns the 1,206 delivered features into 859 lipids: 20 internal
standards, 199 lower-QC ions of the same annotation, 127 co-eluting lower-QC ions of the same
formula and one unannotated feature are dropped
(`data/lipidomics/pnpla3ko_liver_20250424/pnpla3ko_liver_20250424_feature_ledger.csv`). The
repository's excluded classes (41 lipids) and acyl-sphingolipid ontologies (7) then leave **811
lipids** in the fit; the fate of each of the 859 is in `pnpla3ko_feature_ledger.csv`. (Before the
deduplication of 22 December 2026 the fit held 934 lipids.)
