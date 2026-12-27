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

One path has changed since then. On 2026-12-24 the marker list was pointed at the copy
tracked in this repository, `data/RNA/zonation/current/Zonation_Genes.csv`, instead of
`james_misc/gene_lists/Zonation_Genes.csv` under `DO_ROOT`. The two files are
byte-identical, so no result changes, but the script now has to be run from the
repository root.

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

### Nuclei and hepatocytes with the original labels (Figure 6 until 16 December 2026)

| Step | Nuclei | Hepatocytes |
| --- | --- | --- |
| Labelled in `cell_metadata.csv` | 293,481 | 239,337 |
| Found in `imported.rds` and analysed | 293,189 | **239,051** |
| Assigned a zone (112,382 pericentral, 100,765 periportal) | | 213,147 |

The 292 labelled nuclei without counts in `imported.rds` (286 of them hepatocytes) are dropped when 00d joins the two
files. `scripts/reports/verify_cf453_hepatocytes.R` reproduces these numbers and identities from the files in
`data/cohorts/cf453/`. With `--imported=` it also repeats the match against the count object. Both modes passed on
2026-12-15.

**What can be reproduced.** From the label file onwards, the nuclei are reproduced exactly. From raw counts, the
scripts repeat the method but not the exact set: scVI training depends on hardware and software, and the clusters to
remove and their cell types were chosen by hand for one run. Reproducing the labels exactly needs the saved EMBL
objects (the per-nucleus tables of steps 01 to 05).

**Agreement with the later DKFZ rerun** (compared on 2026-12-15, by nucleus):

- 293,469 of the 293,481 labelled nuclei pass the same count, gene and mitochondrial-percentage filters.
- 9,538 of them have a mitochondrial gene score above 0 in the rerun, mostly close to 0 (median 0.07). The score
  depends on the gene set and reference nuclei used, which differed between the runs.
- The four clusters that the rerun removed contain 796 labelled nuclei (21,165 nuclei in total), so both runs
  removed nearly the same clusters.
- 233,467 of the 239,337 labelled hepatocytes (97.5%) are also hepatocytes in the rerun, which has 246,796.
- 1,142 labelled nuclei are Scrublet calls in the rerun, which fits removal by cluster and not by call.

### Open points

- The archived run is the best-supported source of `cell_metadata.csv`, but its outputs are on EMBL storage and have
  not been compared with the file. The later DKFZ rerun gives 303,546 nuclei, so it is not the source.
- The archived `00_load_starsolo.py` is dated 11 March 2026, after the label file (8 March). The exact copy that was
  executed is not confirmed.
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

## Independent reprocessing (16 December 2026)

**This is the source of the hepatocytes in Figure 6 since 16 December 2026** (the `rebuilt` set below). The original label
file cannot be regenerated exactly, whereas this route runs from the counts with the code in this repository.

| Input of Workflows 14 to 16 | Folder |
| --- | --- |
| Zone and whole-hepatocyte pseudobulks | `data/RNA/pseudobulk_csv/current_wdsd_zonation/`, `data/RNA/pseudobulk_csv/wdsd_hepatocytes/` |
| Per-nucleus cell types and zones (Figure S25A) | `data/cohorts/cf453/reprocessed/` |
| The same pseudobulks with the original labels | `data/RNA/pseudobulk_csv/published_labels_*` |

The final set holds 345,861 nuclei, of which 272,037 are hepatocytes (128,479 pericentral, 112,015 periportal and 31,543
without a zone). "Published" below means the original labels.

**Question.** Do the Figure 6 results depend on a label file that cannot be regenerated exactly?

`scripts/reports/cf453_reprocessing.R` processes `imported.rds` again up to the zone pseudobulks without using the
published labels. It combines the collaborator's nucleus QC with the Seurat steps of the other mouse data sets
(00b, 00c and 00f). `scripts/reports/cf453_reprocessing_comparison.R` then compares Figures 7K, 7L and S25E from fresh runs of
Workflows 14 to 16.

| Step | Setting |
| --- | --- |
| Nucleus QC | At least 500 counts and 200 genes, under 5% mitochondrial counts, mitochondrial gene score at most 0; no upper count limit |
| Clustering | 2,000 variable genes, 20 PCs, no integration between the two runs |
| Removed as whole clusters (resolution 1) | Markers of two or more cell lineages, or median below 300 genes |
| Hepatocytes | Marker genes per cluster at resolution 0.03 |
| Zones | The zonation section of 00d, run unchanged |

Two nucleus sets were used: `rebuilt` repeats the QC from the counts, with the gene list in
`data/cohorts/cf453/mt_score_genes.csv`. `rerun` takes the 330,391 nuclei that passed the collaborator's later rerun
(`--nuclei=`; that list is not in the repository).

| | Published | `rebuilt` | `rerun` |
| --- | ---: | ---: | ---: |
| Hepatocytes | 239,051 | 272,037 | 255,852 |
| Published hepatocytes found again | | 98.7% | 98.5% |
| New hepatocytes that are also in the published set | | 86.8% | 92.0% |
| Same zone, for nuclei in both | | 99.4% | 99.7% |
| Lowest correlation of a zone pseudobulk with the published one | | 0.9995 | 0.9997 |
| Figure S25E: retained on the opposite diet | 33 of 40 | 33 of 40 | 33 of 40 |
| Figure S25E: selections shared with the published 40 | | 35 | 37 |
| Figure S25E: genes with a direct interaction (q at most 0.05) | 10 of 35 | the same 10 | the same 10 |
| All eligible selections retained | 294 of 362 (81%) | 299 of 357 (84%) | 288 of 353 (82%) |
| Figure 7K: correlation of the class shifts with the published ones | | 0.96 | 0.96 |
| Figure 7K: class shifts in the same direction | | 89% | 93% |
| Figure 7L: published pairs that change in the same direction | | 24 of 24 | 24 of 24 |
| Figure 7L: published pairs selected again | | 23 of 24 | 17 of 24 |

**Limits.**

- The published number, 239,051, is not reproduced. Only the label file gives it. The new sets hold 7% to 14% more
  hepatocytes, which are absent from the published set.
- This is the same experiment and count matrix, so the check covers nucleus selection and labelling, not biology.
- Cluster thresholds were chosen on this data set after looking at its clusters, before Figure 6 was rerun. A first rule
  (genes per count below 0.5) was rejected because it falls with sequencing depth and removed more than half of the published
  hepatocytes.
- Without the collaborator's QC, the pipeline of the other cohorts does not work here: large clusters of nuclei with few
  genes remain. Its limit of 10,000 counts would also remove 10% to 25% of the published hepatocytes, depending on the group.
- In `rerun`, cholangiocytes fall in the stellate cluster. Hepatocytes are not affected.

Results: `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/`.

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
