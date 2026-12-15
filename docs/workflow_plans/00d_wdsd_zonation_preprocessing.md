# Workflow 00D: CF453 Western-diet hepatocyte zonation preprocessing

**Script:** `scripts/workflows/00d_wdsd_zonation_preprocessing.R`  
**Upstream scripts:** `scripts/core/cf453_scanvi_labels/` (Python, by Jusung Lee)  
**Lines:** ~340  
**Purpose:** Attaches the scANVI labels to the imported CF453 object, extracts hepatocytes, assigns zones with the UCell score and builds the animal (cf453_id) x zone pseudobulks. The scANVI labels are made by the upstream scripts listed below.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the cohort metadata workbooks and absolute project
paths outside this repository. Public reruns start from the shipped CSV/RDS inputs.

## Why this workflow exists

The repository already tracked the outputs of this script, with byte sizes and SHA-256
sums, in `docs/provenance/james_cohort_inputs_20261204.csv` under `3_cf453_qc/`, but
not the code that produces them. It was added on 2026-12-07 so that the handoff has a
published producer. Its code is unmodified from the version that generated the
manuscript results; only comments were added.

## Upstream: from counts to cell-type labels

`scripts/core/cf453_scanvi_labels/` holds the scripts that select the nuclei and make the
`cell_type_scanvi` labels in `cell_metadata.csv`. They were added on 2026-12-15 with their code unchanged and
are reference code: they need STARsolo output, a GPU and cluster paths that are not in this repository.

| Script | Step |
| --- | --- |
| `00_load_starsolo.py` | Load the STARsolo counts of both sequencing runs and keep nuclei with at least 500 counts, at least 200 genes and under 5% mitochondrial counts |
| `01_merge_cf453_40064_43035_polyploidy.py` | Merge the runs, remove nuclei with a mitochondrial gene score above 0 and score doublets with Scrublet per run and sample |
| `02_scvi_before_doublet_removal.py` | First scVI integration and Leiden clustering |
| `03_scvi_after_cluster_removal.py` | Remove doublet clusters 13, 14, 15, 17 and 20, then repeat scVI and clustering |
| `04_scvi_param_sweep.py` | Remove doublet cluster 12, then compare four scVI and neighbour settings |
| `05_scanvi_after_initial_celltype_annotation.py` | Name clusters from marker genes and refine the labels with scANVI (cell_type_scanvi) |

Settings used for the labels: 2,000 highly variable genes (Pearson residuals), two hidden layers, 10 latent
dimensions, negative binomial likelihood, run and sample as the batch, 15 neighbours, Leiden resolution 2.0 for
the marker-based annotation and 20 scANVI epochs.

- **Two sequencing runs.** Each run holds a different batch of nuclei from the same sci-RNA-seq3 experiment. All 28
  livers are in both runs, and no nucleus barcode is shared between them.
- **Doublets.** Scrublet scores and calls are stored per nucleus, but no script filters on them. Doublets are
  removed as whole clusters, five in step 03 and one in step 04.
- **Counts.** These scripts supply the nucleus selection and labels only. The counts behind Figure 6 come from
  `imported.rds` (sci-rocket output), which workflow 00d subsets to the labelled nuclei.
- **Polyploidy data.** Step 01 also loads a sorted-nuclei reference. It is used to inspect the mitochondrial score
  distribution and limits the genes used for that score. It does not enter the labelled object.

### Open points

- The archived run is the most likely source of `cell_metadata.csv` (293,481 nuclei), judged from its dates,
  column names and labels. Its outputs are on EMBL storage and have not been compared with the file. The later
  rerun in the same project gives 303,546 nuclei, so it is not the source.
- The archived `00_load_starsolo.py` is dated 11 March 2026, after the label file (8 March). The filters match
  those described for the run, but the exact copy that was executed is not confirmed.
- The step that wrote `cell_metadata.csv` from the final AnnData object was not found.
- The manuscript Methods say that nuclei called as doublets by Scrublet were removed. The scripts do not show
  this step; to be confirmed with Jusung Lee.

### Source files

Originals are in `scirnaseq3_gem_processing/_archive/`. Removing the added header gives the original file.

| File here | Original | SHA-256 of the original |
| --- | --- | --- |
| `00_load_starsolo.py` | `1_load_starsolo.py` | `3e384ce6720aff6603f3d008d3d2ff9e1ab342e9f593ff299942b0aad5fd4bb5` |
| `01_merge_cf453_40064_43035_polyploidy.py` | `merge_cf453/01_merge_cf453_40064_43035_polyploidy.py` | `35928164ac49b0cdbba85e1558305262a342d74ecec6b5f2fd2a86b74c6880cd` |
| `02_scvi_before_doublet_removal.py` | `merge_cf453/02_scvi_before_doublet_removal.py` | `2999d035c796cb571e350edc723e50b7a2089465120a3fd004ce80f045f736b9` |
| `03_scvi_after_cluster_removal.py` | `merge_cf453/03_scvi_after_cluster_removal.py` | `d633e3c83e94683f96e5aaf0faac221ba2be0449d4ef5e12ea3cf19f8e91bc72` |
| `04_scvi_param_sweep.py` | `merge_cf453/04_scvi_param_sweep.py` | `bb72da971f7f53e0ef91c84392aa691e735c072b2461688bf893baca7ff771db` |
| `05_scanvi_after_initial_celltype_annotation.py` | `merge_cf453/05_scanvi_after_initial_celltype_annotation.py` | `b6d009c10289ce4d954a75161402ee0f3c1c368e437d11396d5792fc4f9868f6` |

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
