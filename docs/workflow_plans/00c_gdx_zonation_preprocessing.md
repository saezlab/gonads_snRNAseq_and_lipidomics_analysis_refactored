# Workflow 00C: GDX hepatocyte zonation preprocessing

**Script:** `scripts/workflows/00c_gdx_zonation_preprocessing.R`  
**Lines:** ~588  
**Purpose:** Assigns GDX hepatocytes to zones with the same UCell score and builds the animal x zone pseudobulks. A final section re-processes the full eight-group csb177 cohort.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the cohort metadata workbooks and absolute project
paths outside this repository. Public reruns start from the shipped CSV/RDS inputs.

## Why this workflow exists

The repository already tracked the outputs of this script, with byte sizes and SHA-256
sums, in `docs/provenance/james_cohort_inputs_20261204.csv` under `2_gdx_hormone_replacement/`, but
not the code that produces them. It was added on 2026-12-07 so that the handoff has a
published producer. Its body is unmodified from the version that generated the
manuscript results; only a provenance header was prepended.

One path has changed since then. On 2026-12-24 the marker list was pointed at the copy
tracked in this repository, `data/RNA/zonation/current/Zonation_Genes.csv`, instead of
`james_misc/gene_lists/Zonation_Genes.csv` under `DO_ROOT`. The two files are
byte-identical, so no result changes, but the script now has to be run from the
repository root.

## Named outputs

- `pcppheps_score.rds`
- `gdx_zonation_pseudobulks_score.rds`
- `zonation_score_marker_detection.csv`
- `zonation_score_per_nucleus.csv.gz`

None of these four is in the `2_gdx_hormone_replacement/` handoff. The final eight-group section produces two of its files: `gdx_pseudobulks_8group.rds` and `mice_used_38.csv` (written as `hormone_arms/mice_used.csv`). The roster, workbook and lipid files in that handoff come from elsewhere. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

The gonadectomy validation contrasts in Figures 1C and old 2D, and the GDX mode of Workflow 19.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
