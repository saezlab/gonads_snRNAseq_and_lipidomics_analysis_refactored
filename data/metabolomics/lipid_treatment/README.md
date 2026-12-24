# Lipid-treatment lipidomics in primary hepatocytes (CSB335)

Input of [Workflow 07](../../../docs/workflow_plans/07_validation_experiments.md#lipid-treatment-lipidomics-table-s31)
`--lipid-treatment-only` (Table S31). The paired RNA-seq of the same experiment is
Figure S14A and Table S21 (Workflow 19).

**Design.** Primary hepatocytes were treated with one of six lipids or vehicle (CSB335):
Cer(d18:1/16:0), Cer(d18:1/18:0), Cer(d18:1/22:0), Cer(d18:1/24:1(15Z)), the
dihydrosphingomyelin SM(d18:0/16:0) and LPS(18:0), against vehicle only (VO). The 28 wells
are four consecutive sets of the seven conditions, vehicle first (wells 1–7, 8–14, 15–21,
22–28), so every arm appears once per set. Sample IDs are `NN_CSB335_W`, where `W` is the
well. **CSB335 is not CSB336**: the CSB336 knockdown lipidomics behind Figure S17B is a
separate delivery of 21 December 2026, described in
[`../enzyme_knockdown/README.md`](../enzyme_knockdown/README.md).

**Delivery.** `20261113_Lipidomics_Hepatocytes_Exp3.tar` from the lipidomics core facility,
**third export**, received 21 December 2026 (166,046,720 bytes, SHA-256
`2a0342179ae676a4257480a3c5a809a0b01e3e9c5937471012f13722b6e812e3`; kept on the DO-0012
analysis share under `fcgl_paper/misc/data/primary_heps_lipidomics/`). Only the negative-mode
zip changed against the second export (11 December 2026, 165,996,032 bytes): the facility added
one feature, `LPS 18:0*`, so the LPS arm can be assessed. The positive-mode zip is byte-identical.
The tar holds one zip per ion mode:

| Zip | Bytes | SHA-256 |
| --- | --- | --- |
| `20261113_Lipidomics_Hepatocytes_Exp3_neg.zip` | 74,664,305 | `cb1632947d69decddec980d80731bfd3d8a6536a956b98f879de9507db5f39b9` |
| `20261113_Lipidomics_Hepatocytes_Exp3_pos.zip` | 91,379,598 | `3d1d2cb7f4970c26562dfdb54d6e16ff35f0a3d89fdb6cd6a30ea8a92fd411de` |

The second export's negative-mode zip was 74,613,602 bytes (SHA-256
`7921d7d1a64f54a33927b04e375e05e5e3eafa042e29646e3bb813877851736e`). A positive-mode-only
first export of 11 December is not used.

Each `20261113_Lipidomics_Hepatocytes_Exp3/<mode>/` folder holds the three curated MS-DIAL
tables from that zip, `RawData/RawData_curated_raw.txt`,
`Normalized_TIC/Normalized-TIC_curated_TIC.txt` and
`Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt`, converted from CRLF to LF and otherwise
unchanged. The per-file hashes of the delivered and stored bytes are in
[`docs/provenance/lipid_treatment_import_20261212.csv`](../../../docs/provenance/lipid_treatment_import_20261212.csv).
Each table has 28 samples and 10 pooled-QC injections, in one batch (409 negative-mode and
704 positive-mode features). The workflow reads only `Normalized_TIC`, the normalisation
used for every other lipidomics cohort in the repository. The rest of the delivery
(B-MIS assignments, elution-pattern images, the facility's pairwise t-tests, plots) is not
needed by any workflow; the raw spectra are to be deposited at MetaboLights with the other
lipidomics.

`samples.csv` lists each sample's well, treatment, the applied compound, the delivery's
class label, its replicate block and its injection order (identical in both modes). The
workflow checks it against the table headers.

**LPS 18:0\* is a tentative annotation** (facility, 21 December 2026): a low negative-mode
[M−H]− feature at 3.18 min, m/z 524.299, without MS/MS of its own, placed by retention time
against other data. It matches LPS 18:0 identified with MS/MS in two other runs of the same
facility, the sorted-hepatocyte lipidomics (3.200 min, m/z 524.2994) and CSB334 (3.199 min,
m/z 524.3003). The workflow keeps the asterisk (`LPS(18:0*)`) and marks the arm's uptake as
tentative. It rises only 1.26-fold in the LPS arm (q = 0.66), so uptake of the applied LPS
cannot be shown either way.
