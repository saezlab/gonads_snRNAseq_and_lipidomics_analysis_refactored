# Lipid-treatment lipidomics in primary hepatocytes (CSB335)

Input of [Workflow 07](../../../docs/workflow_plans/07_validation_experiments.md#lipid-treatment-lipidomics-table-s31)
`--lipid-treatment-only` (Table S31). The paired RNA-seq of the same experiment is
Figure S14A and Table S21 (Workflow 19).

**Design.** Primary hepatocytes were treated with one of six lipids or vehicle (CSB335):
Cer(d18:1/16:0), Cer(d18:1/18:0), Cer(d18:1/22:0), Cer(d18:1/24:1(15Z)), the
dihydrosphingomyelin SM(d18:0/16:0) and LPS(18:0), against vehicle only (VO). The 28 wells
are four consecutive sets of the seven conditions, vehicle first (wells 1–7, 8–14, 15–21,
22–28), so every arm appears once per set. Sample IDs are `NN_CSB335_W`, where `W` is the
well. **CSB335 is not CSB336**: the CSB336 knockdown lipidomics behind Figure S13A has not
been delivered.

**Delivery.** `20261113_Lipidomics_Hepatocytes_Exp3.tar` from the lipidomics core facility,
second export, received 11 December 2026 (165,996,032 bytes, SHA-256
`93b4211dc34da2f9a871379b8b4a21b4ec7fc748d3320fce6d7fab478be06c65`; kept on the DO-0012
analysis share under `fcgl_paper/misc/data/primary_heps_lipidomics/`). It supersedes a
positive-mode-only first export of the same day, whose positive-mode table differed (705
rather than 704 features); nothing from the first export is used. The tar holds one zip per
ion mode:

| Zip | Bytes | SHA-256 |
| --- | --- | --- |
| `20261113_Lipidomics_Hepatocytes_Exp3_neg.zip` | 74,613,602 | `7921d7d1a64f54a33927b04e375e05e5e3eafa042e29646e3bb813877851736e` |
| `20261113_Lipidomics_Hepatocytes_Exp3_pos.zip` | 91,379,598 | `3d1d2cb7f4970c26562dfdb54d6e16ff35f0a3d89fdb6cd6a30ea8a92fd411de` |

Each `20261113_Lipidomics_Hepatocytes_Exp3/<mode>/` folder holds the three curated MS-DIAL
tables from that zip, `RawData/RawData_curated_raw.txt`,
`Normalized_TIC/Normalized-TIC_curated_TIC.txt` and
`Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt`, converted from CRLF to LF and otherwise
unchanged. The per-file hashes of the delivered and stored bytes are in
[`docs/provenance/lipid_treatment_import_20261212.csv`](../../../docs/provenance/lipid_treatment_import_20261212.csv).
Each table has 28 samples and 10 pooled-QC injections, in one batch (408 negative-mode and
704 positive-mode features). The workflow reads only `Normalized_TIC`, the normalisation
used for every other lipidomics cohort in the repository. The rest of the delivery
(B-MIS assignments, elution-pattern images, the facility's pairwise t-tests, plots) is not
needed by any workflow; the raw spectra are to be deposited at MetaboLights with the other
lipidomics.

`samples.csv` lists each sample's well, treatment, the applied compound, the delivery's
class label, its replicate block and its injection order (identical in both modes). The
workflow checks it against the table headers.

**LPS(18:0) is not in the curated export of either ion mode**, so uptake in the LPS arm
cannot be shown. The workflow checks that it is still absent and reports the arm's lowest
FDR across all lipids instead.
