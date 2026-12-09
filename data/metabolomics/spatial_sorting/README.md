# Sorted-hepatocyte metabolomics and lipidomics (curated exports)

Paired pericentral (PC) and periportal (PP) hepatocyte fractions from ten
wild-type mice (M1–M5 male, M6–M10 female), magnetically sorted; one PC and one
PP fraction per mouse, plus eight pooled-QC injections per ion mode.

These are the curated MS-DIAL tables from the two core-facility deliveries,
copied from the zip of each ion mode (`<delivery>/<delivery>_<mode>.zip` inside
the tar). Git stores them with LF line endings (`.gitattributes`); the delivered
files use CRLF, which the readers strip, so the values are unchanged.

| Delivery | Archive SHA-256 |
| --- | --- |
| `20261103_Metabolomics_Hepatocytes_Exp1.tar` (small molecules) | `a6ccc10a12609059bf2ca005547ef96eaaec17ca3fd479cb658af163221e0834` |
| `20261106_Lipidomics_Hepatocytes_Exp1.tar` (lipids) | `565c08c60fa522c799294b43c36678196f7aac8fd725f2b32f38f0c3e1143574` |

Each `<delivery>/<mode>/` folder holds `RawData/RawData_curated_raw.txt`,
`Normalized_TIC/Normalized-TIC_curated_TIC.txt` and
`Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt`. The rest of the deliveries
(facility plots, per-contrast statistics) is not needed by any workflow. The raw
spectra are to be deposited at MetaboLights with the other bulk lipidomics.

Used by Workflow 19: S3B (`--cohort=assays`, negative-ion lipid raw areas),
S22D (negative-ion small molecules) and S22E (`--cohort=sorted`; negative-ion
TIC areas for the panel, both ion modes' raw areas for the relative fits). The
`--sorted-metabolites` and `--sorted-lipids` options still accept the original
tar files.
