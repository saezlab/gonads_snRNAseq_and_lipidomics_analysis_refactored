# Retired script sources

The 3 December 2026 manuscript update moved these files from the maintained
`scripts/` directory. The [relocation ledger](../../../docs/provenance/script_relocations_20261203.csv)
records the original and current paths, sizes and SHA256 hashes. The release
resolver looks up the archived file by its original path.

| Source | Purpose |
| --- | --- |
| [Historical human bulk-liver analysis](workflows/09_human_analysis.py) | Earlier human cohort comparison. The [workflow plan](../../../docs/workflow_plans/09_human_analysis.md) describes the replay inputs. |
| [Collaborator materials](james/README.md) | Original sci-RNA-seq, MALDI and proteomics analysis sources |
| [September MOON archive](moon/archive/2026-09/README.md) | Earlier pilot, parameter searches, sensitivity runs and original path ledger |
| `quick_lookup.R` | Scratch Figure 1 result lookup |
| `reports/build_research_plan_pdf.py` | One-off export of the October research plan |
| `maintenance/organize_repository.py` | Dated record of the November repository migration |

Some archived scripts contain the original paths in their code. Consult the
original execution instructions and restore those paths in an isolated copy if
replaying that version. Start a current run from the [script directory guide](../../../scripts/README.md).
