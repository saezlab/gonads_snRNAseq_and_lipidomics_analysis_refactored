# Workflow 00B: FCG hepatocyte zonation preprocessing

**Script:** `scripts/workflows/00b_fcg_zonation_preprocessing.R`  
**Lines:** ~404  
**Purpose:** Assigns FCG hepatocytes (43 animals, XYT-WT excluded) to pericentral or periportal zones with a UCell score over the full zonation marker panel, and builds the donor x zone pseudobulks.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the cohort metadata workbooks and absolute project
paths outside this repository. Public reruns start from the shipped CSV/RDS inputs.

## Why this workflow exists

The repository already tracked the outputs of this script, with byte sizes and SHA-256
sums, in `docs/provenance/james_cohort_inputs_20261204.csv` under `1_fcg_zonation/`, but
not the code that produces them. It was added on 2026-12-07 so that the handoff has a
published producer. Its body is unmodified from the version that generated the
manuscript results; only a provenance header was prepended.

## Named outputs

- `pcppheps_score.rds`
- `fcg_zonation_pseudobulks_score.rds`
- `zonation_score_marker_detection.csv`
- `zonation_score_per_nucleus.csv.gz`

Three of these are the complete `1_fcg_zonation/` handoff: `pcppheps_score.rds`, `zonation_score_marker_detection.csv` and `zonation_score_per_nucleus.csv.gz`. `fcg_zonation_pseudobulks_score.rds` is not part of that handoff. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

Figures S18A and S19A; the FCG side of Workflows 17 and 19.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
