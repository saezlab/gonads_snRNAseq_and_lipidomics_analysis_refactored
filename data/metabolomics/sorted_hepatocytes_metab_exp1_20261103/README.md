# Sorted-hepatocyte metabolomics (small molecules, curated MS-DIAL tables)

Paired pericentral (PC) and periportal (PP) hepatocyte fractions from ten
wild-type mice (M1–M5 male, M6–M10 female), magnetically sorted; one PC and one
PP fraction per mouse, plus eight pooled-QC injections per ion mode. The lipid
half of the same sorting is in
[`../sorted_hepatocytes_exp1_20261106/`](../sorted_hepatocytes_exp1_20261106/README.md).

These are the curated MS-DIAL tables of the core-facility delivery
`20261103_Metabolomics_Hepatocytes_Exp1.tar` (archive SHA-256
`a6ccc10a12609059bf2ca005547ef96eaaec17ca3fd479cb658af163221e0834`), copied from
the zip of each ion mode inside the tar. Git stores them with LF line endings
(`.gitattributes`); the delivered files use CRLF, which the readers strip, so the
values are unchanged.

Each `raw/<mode>/` folder holds `RawData/RawData_curated_raw.txt`,
`Normalized_TIC/Normalized-TIC_curated_TIC.txt` and
`Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt`. The rest of the delivery
(facility plots, per-contrast statistics) is not needed by any workflow. The raw
spectra are to be deposited at MetaboLights with the other bulk lipidomics.

Used by Workflow 19 for S22C (negative-ion small molecules). The
`--sorted-metabolites` option still accepts the original tar file.
