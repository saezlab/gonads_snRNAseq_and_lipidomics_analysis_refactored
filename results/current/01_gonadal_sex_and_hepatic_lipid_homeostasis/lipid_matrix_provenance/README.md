# FCG lipid matrix provenance (Workflow 31)

> **This folder is the run of 13 December 2026, before the lipid deduplication.**
> Since 22 December 2026 the FCG analyses read the matrix of 1,069 lipids,
> `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`. Of the 1,254
> lipids marked `kept` in the ledger here, 185 are not in it: 184 were lower-QC
> duplicates of another row, and one (Uridine-5-diphosphoacetylglucosamine) is
> not a lipid. For the current matrix, the fate of every measured feature is in
> `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_feature_ledger.csv`
> ([Workflow 49](../../../../docs/workflow_plans/49_lipid_feature_dedup.md)), and
> `python3 -I scripts/workflows/31_fcg_lipid_matrix.py --from-dedup --output=FRESH_DIRECTORY`
> writes the ledger of the ontology filter that follows it (1,197 lipids, 128
> excluded, 1,069 kept).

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
