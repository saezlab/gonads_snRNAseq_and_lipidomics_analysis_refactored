# Sorted-hepatocyte lipidomics (curated MS-DIAL tables)

Paired pericentral (PC) and periportal (PP) hepatocyte fractions from ten
wild-type mice (M1–M5 male, M6–M10 female), magnetically sorted; one PC and one
PP fraction per mouse, plus eight pooled-QC injections per ion mode. The
small-molecule half of the same sorting is in
[`../sorted_hepatocytes_metab_exp1_20261103/`](../sorted_hepatocytes_metab_exp1_20261103/README.md).

These are the curated MS-DIAL tables of the core-facility delivery
`20261106_Lipidomics_Hepatocytes_Exp1.tar` (archive SHA-256
`565c08c60fa522c799294b43c36678196f7aac8fd725f2b32f38f0c3e1143574`), copied from
the zip of each ion mode inside the tar. Git stores them with LF line endings
(`.gitattributes`); the delivered files use CRLF, which the readers strip, so the
values are unchanged.

Each `raw/<mode>/` folder holds `RawData/RawData_curated_raw.txt`,
`Normalized_TIC/Normalized-TIC_curated_TIC.txt` and
`Normalized_BMIS/Normalized-BMIS_curated_BMIS.txt`. The rest of the delivery
(facility plots, per-contrast statistics) is not needed by any workflow. The raw
spectra are to be deposited at MetaboLights with the other bulk lipidomics. The
analysis-ready tables built from the delivery, including the Workflow 49 feature
ledger, are beside this file.

Used by Workflow 19: S1G (`--cohort=assays`, negative-ion lipid raw areas) and
S16E (`--cohort=sorted`; negative-ion TIC areas for the panel, both ion modes'
raw areas for the relative fits). The `--sorted-lipids` option still accepts the
original tar file.
