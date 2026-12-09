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

## Nucleus exports for Workflow 19

`scripts/workflows/00b_fcg_nucleus_exports.R` (added 2026-12-09) is a second,
self-contained entry point. It reads the annotated object that Part 0 writes and
exports the compact tables Workflow 19 `--cohort=atlas` needs for Figures S4A–E,
S5A, S5C and S6A, so those panels render without Seurat or the 4 GB object.
Run it from the repository root on a node with about 60 GB of memory.

```sh
Rscript scripts/workflows/00b_fcg_nucleus_exports.R --object=PATH/annotated.rds \
  --markers=PATH/FigS5C_celltype_markers.csv --genes-y=PATH/genes_Y.csv \
  --output=FRESH_DIRECTORY
```

`--validate-only` runs every check and writes nothing. The exporter:

- exports all 466,412 nuclei, XYT-WT included, with the recorded `nCount_RNA`
  and `nFeature_RNA`, the % of reads in the 13 mt- genes (as
  `PercentageFeatureSet` computes it), Xist, summed Y-linked and Sry counts,
  cell type and the unintegrated UMAP;
- recomputes the Y-linked list from the object's feature metadata and stops
  unless it equals the executed `genes_Y.csv`;
- checks that the filtered count matrix never exceeds the recorded totals and
  reports the shortfall in `count_matrix_check.csv`;
- sums the 706 candidate S5C markers per gene, mouse and cell type, and checks
  the sums against `Seurat::DotPlot` for the 25 genes S5C draws
  (`dotplot_check.csv`, tolerance 1e-10).

The 9 December 2026 run used the archived `annotated.rds` and the executed
`figure_source_data` tables. Its inputs and outputs are hashed in
[`fcg_nucleus_exports_20261209.csv`](../provenance/fcg_nucleus_exports_20261209.csv).
The exports (19 MB) stay local with the other nucleus-level handoffs.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). The zonation script is not wired into `PIPELINE.md` and has no argument parser or validate-only mode; the nucleus exporter has both.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
