# Sarker et al. 2026 mouse liver multiome

Sarker et al., *Nature Cell Biology* 2026 (doi:10.1038/s41556-026-02138-w).
Licence: CC BY 4.0. Source URLs, SHA-256 and download dates are in
[`docs/provenance/ncb_liver_multiome_import_20261221.csv`](../../../docs/provenance/ncb_liver_multiome_import_20261221.csv).

| File | Content |
| --- | --- |
| `hepatocyte_eregulon_triplets.csv.gz` | sheet `eRegulon_hepatocyte` of Supplementary Table 5 (eRegulon landscape), reduced to TF, gene, region and eRegulon name |
| `geo_young_h5_sha256.txt` | SHA-256 of the eight young-animal `filtered_feature_bc_matrix.h5` files of GEO series GSE328206 (GSM9674958–65 = YM1–4, YF1–4; 3-month C57BL/6JN, Batch_01) |

The h5 matrices themselves (1.3 GB) are not copied; they are re-downloadable
from GEO and the hash list above fixes exactly which files were used. The
results computed from them are in
`results/current/04_pericentral_and_periportal_hepatocyte_bias/external_validation/ncb_young_multiome/`.

Supplementary Table 2 (hepatocyte sex-resolved expression) was downloaded and
hashed in the same import but is not used, so it is not copied here.
