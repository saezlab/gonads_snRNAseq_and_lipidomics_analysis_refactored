# Workflow 00F: P14 (14-day-old) liver sci-RNA-seq preprocessing

**Script:** `scripts/workflows/00f_p14_preprocessing.R`  
**Lines:** ~530  
**Purpose:** Imports the csb303 P14 liver experiment, merges its two sequencing batches, filters, clusters, removes doublets, annotates broad cell types, assigns sex from expression and builds pseudobulks.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the cohort metadata workbooks and absolute project
paths outside this repository. Public reruns start from the shipped CSV/RDS inputs.

## Why this workflow exists

The repository already tracked the outputs of this script, with byte sizes and SHA-256
sums, in `docs/provenance/james_cohort_inputs_20261204.csv` under `4_p14/`, but
not the code that produces them. It was added on 2026-12-07 so that the handoff has a
published producer. Its body is unmodified from the version that generated the
manuscript results; only a provenance header was prepended.

One path has changed since then. On 2026-12-24 the marker list of the final zonation
feasibility section was pointed at the copy tracked in this repository,
`data/RNA/zonation/current/Zonation_Genes.csv`, instead of
`james_misc/gene_lists/Zonation_Genes.csv` under `DO_ROOT`. The two files are
byte-identical, so no result changes, but the script now has to be run from the
repository root.

## Named outputs

- `p14_pseudobulks.rds`
- `annotated.rds`
- `sex_assignment.csv`
- `qc_summary.csv`

Of these, only `p14_pseudobulks.rds` is in the `4_p14/` handoff. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

Figures S8A-S8B and the statement that the gonad-dependent programme is largely absent before puberty.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
