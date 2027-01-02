# Workflow 00E: Human liver snRNA-seq (GSE210077) preprocessing and mouse comparison

**Script:** `scripts/workflows/00e_human_snrnaseq_preprocessing.R`  
**Lines:** ~1423  
**Purpose:** Processes the Rahman et al. single-centre human liver cohort from raw per-sample matrices to hepatocytes, zones and donor x zone pseudobulks, resolves mouse-human orthologues, then fits the per-donor sex contrasts and the mouse comparison.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the cohort metadata workbooks and absolute project
paths outside this repository. Public reruns start from the shipped CSV/RDS inputs.

## Why this workflow exists

The repository already tracked the outputs of this script, with byte sizes and SHA-256
sums, in `docs/provenance/james_cohort_inputs_20261204.csv` under `5_human_snrnaseq/`, but
not the code that produces them. It was added on 2026-12-07 so that the handoff has a
published producer. Its body is unmodified from the version that generated the
manuscript results; only a provenance header was prepended.

## Named outputs

- `human_rahman_zone_pseudobulk.rds`
- `human_rahman_orthologs_resolved.csv`
- `human_rahman_cells.csv.gz`
- `human_rahman_samples.csv`
- `human_rahman_fitted_donors.csv`

The first four are in the `5_human_snrnaseq/` handoff. `human_rahman_fitted_donors.csv` is also in that handoff and is named in the script header, but no line of this script writes it. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

Old Figures 2I-2K and S8, and the human paragraphs of the Results and Discussion.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
