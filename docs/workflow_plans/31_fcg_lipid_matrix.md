# Workflow 31 · FCG lipid matrix rebuilt from the facility export

> **Since 22 December 2026** the FCG analyses read the deduplicated matrix of
> 1,069 lipids, `../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`.
> It is built by this workflow from the [Workflow 49](49_lipid_feature_dedup.md)
> table with `--from-dedup [--promote]`, using the ontology filter below. The
> rest of this page documents the earlier matrix of 1,254 lipids.

Every FCG liver lipid analysis reads the 48 × 1,254 matrix
`../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv` (43 FCG and 5 wild-type
male livers). [Workflow 31](../../scripts/workflows/31_fcg_lipid_matrix.py)
rebuilds that matrix from the lipidomics facility's export
`../misc/data/metabolomics/Normalized-mTIC_curated_pos-and-neg-mode.csv` and checks the
two against each other:

```sh
python3 -I scripts/workflows/31_fcg_lipid_matrix.py --output=results/runs/workflow31_fcg_lipid_matrix
```

It uses the Python standard library only.

## What the facility did, and what this workflow does

The Methods describe four processing steps. The first three were done by the
facility in MS-DIAL before the export was delivered. The per-mode raw
alignments were not delivered, so those steps are documented here, not rerun:

1. Normalisation to each sample's total ion count (the export is mTIC-normalised).
2. Merging the negative- and positive-mode alignments into one table.
3. Keeping one ion per lipid. The export repeats no lipid name, and its `Avg QC`
   column holds the pooled-QC mean on which the choice was made.

Workflow 31 does the remaining step:

4. It drops the 132 features in 18 MS-DIAL ontologies that are not part of the
   analysed lipidome. These are acylcarnitines (49), acyl sphingomyelins,
   sulfonolipids, diacylglyceryl glucuronides, the phosphatidylmethanol and
   phosphatidylethanol extraction artefacts, N-acyl
   lysophosphatidylethanolamines, hemi-BMP, acylceramides, bile-acid
   conjugates, N-acyl taurine, sphingoid bases and a vitamin A ester. It then
   names each kept feature by its most resolved annotation (the text after
   `|`, written `CLASS(chains)`), leaving 1,254 lipids.

## Check against the tracked matrix

The rebuilt and the tracked matrices have the same 1,254 lipid names and the
same 48 samples.

Both files are rounded copies of the same values:

- The export keeps three significant figures. Wherever the tracked matrix
  keeps enough digits to tell, the export equals the tracked value rounded
  half-up (2,331 of 2,331 such cells).
- The tracked matrix keeps ten decimal places, so its smallest values carry
  fewer digits. 42 cells agree only once that rounding is allowed for.

One cell differs beyond both roundings: PI(38:7) in sx42-30, 1.51e-07 in the
export against 1.52e-07 in the matrix (0.66%). The column order differs between
the two files; the analyses index lipids by name, so the order has no effect.

## Outputs

| File | Content |
| --- | --- |
| `fcg_lipid_matrix_rebuilt.csv` | The rebuilt matrix (not promoted; it equals the tracked matrix to rounding) |
| `fcg_lipid_feature_ledger.csv` | All 1,386 export features, each with its ontology, adduct, Avg QC, fate and reason |
| `fcg_lipid_matrix_check.csv` | Per lipid: the largest relative difference and the number of cells beyond, or only within, ten-decimal rounding |
| `fcg_lipid_matrix_summary.csv` | Headline counts |
| `input_sha256.csv` | Inputs and the script, with their SHA-256 |

The promoted copy is in
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipid_matrix_provenance/`.
