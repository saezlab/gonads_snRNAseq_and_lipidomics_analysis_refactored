# FCG lipid matrix provenance (Workflow 31)

Rebuilds `data/metabolomics/Lipid_data_file_JPC_cleaned.csv` (48 livers ×
1,254 lipids) from the facility's curated, mTIC-normalised, mode-merged export
`data/metabolomics/Normalized-mTIC_curated_pos-and-neg-mode.csv`. The rebuild
drops 132 features in 18 non-analysed MS-DIAL ontologies and renames the rest.
The result matches the tracked matrix in every lipid name and in all but one
cell, allowing for the two files' rounding (see
`docs/workflow_plans/31_fcg_lipid_matrix.md`).

Run on 13 December 2026:
`python3 -I scripts/workflows/31_fcg_lipid_matrix.py --output=results/runs/workflow31_fcg_lipid_matrix`.

- `fcg_lipid_feature_ledger.csv`: the fate of every export feature.
- `fcg_lipid_matrix_check.csv`: per-lipid agreement with the tracked matrix.
- `fcg_lipid_matrix_summary.csv`: headline counts.
- `input_sha256.csv`: input checksums.
