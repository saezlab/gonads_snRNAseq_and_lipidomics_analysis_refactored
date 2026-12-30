# Analysis script directory

Start with the [manuscript index](../results/current_panels.md) to find a panel,
table or Results section. Each reference links to workflows and saved files, and
the [workflow reference](../docs/WORKFLOW_REFERENCE.md) links back to the manuscript.
The [pipeline guide](../PIPELINE.md) gives execution order and rerun commands.

| Location | Role |
| --- | --- |
| `workflows/` | Numbered analysis entries and the explicitly documented replay and external-assay branches |
| `config/` | Release selection, cohort paths, contrasts and shared settings |
| `core/` | Implementation modules for loading data, fitting models and generating workflow results |
| `core/engines/` | Original implementation bodies loaded by the maintained Workflow 05 and 07 adapters |
| `visualization/` | Shared PCA, heatmap and volcano plotting helpers used by Workflows 01–04 |
| `support_functions.R` | Stable shared R entry point that loads `config/support_functions.R` |
| `seurat_compatibility.R` | Seurat v4 and v5 layer access for Workflow 01 pseudobulk preparation |
| `mofa/` | Python trainer called by Workflow 04 when a required fitted model is missing |
| [reports/](reports/README.md) | Workflow 17 staging and source-table export, plus panel rendering and historical report replay |
| `pkn/` | Prior-knowledge network builds, mapping audits and validation for the COSMOS branch |
| [moon/](moon/README.md) | COSMOS/MOON network scoring, extraction and sensitivities for the Factor 1 analysis |
| [maintenance/](maintenance/README.md) | Documentation, release input transport, replay and provenance checks |

The entry scripts of Workflow 12 and its phases 05b and 05c are in the
[31 December retirement archive](../miscellaneous/older_code/retired_20261231/README.md).
The [retirement archive](../miscellaneous/older_code/retired_20261203/README.md)
holds the superseded human bulk analysis, original collaborator materials,
September MOON archive and one-off tools. The [relocation ledger](../docs/provenance/script_relocations_20261203.csv)
records their paths and checksums.
