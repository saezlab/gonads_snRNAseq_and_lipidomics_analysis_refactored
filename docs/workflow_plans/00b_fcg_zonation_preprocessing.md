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

One path has changed since then. On 2026-12-24 the marker list was pointed at the copy
tracked in this repository, `data/RNA/zonation/current/Zonation_Genes.csv`, instead of
`james_misc/gene_lists/Zonation_Genes.csv` under `DO_ROOT`. The two files are
byte-identical, so no result changes, but the script now has to be run from the
repository root.

## Named outputs

- `pcppheps_score.rds`
- `fcg_zonation_pseudobulks_score.rds`
- `zonation_score_marker_detection.csv`
- `zonation_score_per_nucleus.csv.gz`

Three of these are the complete `1_fcg_zonation/` handoff: `pcppheps_score.rds`, `zonation_score_marker_detection.csv` and `zonation_score_per_nucleus.csv.gz`. `fcg_zonation_pseudobulks_score.rds` is not part of that handoff. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

Figures S18C and S20A; the FCG side of Workflows 17 and 19.

## Nucleus exports for Workflow 19

`scripts/workflows/00b_fcg_nucleus_exports.R` (added 2026-12-09) is a second,
self-contained entry point. It reads the annotated object that Part 0 writes and
exports the compact tables Workflow 19 `--cohort=atlas` needs for Figures S4A–E,
S4F, S4H and S5A, so those panels render without Seurat or the 4 GB object.
Run it from the repository root on a node with about 100 GB of memory; the
9 December 2026 run peaked at 84 GB and took 43 minutes.

```sh
Rscript scripts/workflows/00b_fcg_nucleus_exports.R --object=PATH/annotated.rds \
  --markers=PATH/FigS4H_celltype_markers.csv --genes-y=PATH/genes_Y.csv \
  [--check-executed-markers] --output=FRESH_DIRECTORY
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
- recomputes the S4H markers on the 43 FCG mice (419,906 nuclei) with
  `figure_s5.R`'s FindAllMarkers settings: positive markers, Wilcoxon, at most
  10,000 nuclei per cell type, `random.seed = 1`. `figure_s5.R` ran it on all
  466,412 nuclei, the five XYT-WT males included. `marker_check.csv` compares the
  two: the 43-mouse table selects the same 25 genes, and only the order of three
  stellate-cell markers (Nrxn1, Nr1h5, Bmp5) changes. The executed table is
  copied unchanged as `FigS4H_celltype_markers_executed_all_nuclei.csv`.
  `--check-executed-markers` also reruns FindAllMarkers on all nuclei; on
  9 December 2026 that reproduced the executed table to 4e-14;
- sums the 710 candidate S4H markers per gene, mouse and cell type, and checks
  the sums against `Seurat::DotPlot` for the 25 genes S4H draws
  (`dotplot_check.csv`, tolerance 1e-10).

The 9 December 2026 run used the archived `annotated.rds` and the executed
`figure_source_data` tables, with `--check-executed-markers`. Its inputs and outputs are hashed in
[`fcg_nucleus_exports_20261209.csv`](../provenance/fcg_nucleus_exports_20261209.csv).
The exports (19 MB) stay local with the other nucleus-level handoffs.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). The zonation script is not wired into `PIPELINE.md` and has no argument parser or validate-only mode; the nucleus exporter has both.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
