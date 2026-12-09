# Workflow 00D: CF453 Western-diet hepatocyte zonation preprocessing

**Script:** `scripts/workflows/00d_wdsd_zonation_preprocessing.R`  
**Lines:** ~325  
**Purpose:** Attaches the scANVI labels to the imported CF453 object, extracts hepatocytes, assigns zones with the UCell score and builds the animal (cf453_id) x zone pseudobulks. The scANVI run itself is not part of this script.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the cohort metadata workbooks and absolute project
paths outside this repository. Public reruns start from the shipped CSV/RDS inputs.

## Why this workflow exists

The repository already tracked the outputs of this script, with byte sizes and SHA-256
sums, in `docs/provenance/james_cohort_inputs_20261204.csv` under `3_cf453_qc/`, but
not the code that produces them. It was added on 2026-12-07 so that the handoff has a
published producer. Its body is unmodified from the version that generated the
manuscript results; only a provenance header was prepended.

## Named outputs

- `wdsd_heps_zonation_score.rds`
- `wdsd_zonation_pseudobulks_score.rds`
- `zonation_score_marker_detection.csv`
- `zonation_score_per_nucleus.csv.gz`

Of the `3_cf453_qc/` handoff this script produces only `zonation_score_per_nucleus.csv.gz`. `cell_metadata.csv` (the scANVI labels) is its input, and the QC and phenotype files come from elsewhere. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

The pericentral and periportal pseudobulks behind Figure 6 and Workflows 14-16.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
