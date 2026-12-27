# Workflow 00D: CF453 Western-diet hepatocyte zonation preprocessing

**Script:** `scripts/workflows/00d_wdsd_zonation_preprocessing.R`  
**Upstream scripts:** `scripts/core/cf453_scanvi_labels/` (Python, by J. Lee)  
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

The nuclei and the `cell_type_scanvi` cell-type labels were made by the upstream preprocessing of this cohort
(J. Lee), six Python scripts that need STARsolo output, a GPU and cluster paths outside this repository. They were
held here as reference code under `scripts/core/cf453_scanvi_labels/` and are no longer kept: nothing in this
repository executed, imported or read the output of any of them. What that route did is recorded below, and the
two things the current analysis still takes from it — the nucleus QC thresholds and the mitochondrial score gene
pool — are written down where they are applied as well as here.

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
- **Doublets.** Neither route filters on a per-nucleus doublet call. In step 00 the Scrublet call is commented
  out. Step 01 runs Scrublet per experiment and sample (`expected_doublet_rate=0.1`, `random_state=42`) and stores
  `doublet_score` and `predicted_doublet` for every nucleus; nothing reads them again, and steps 03 and 04 drop
  whole Leiden clusters. `scripts/reports/cf453_reprocessing.R` does the same with scDblFinder: the per-cluster
  call rate goes to `cluster_filter.csv` and nuclei are removed as whole resolution-1 clusters, by the
  two-lineage and median-genes rules.
- **Counts.** These scripts supply the nucleus selection and labels only. The counts behind Figure 6 come from
  `imported.rds` (sci-rocket output), which workflow 00d subsets to the labelled nuclei.
- **Polyploidy data.** Step 01 also loads a sorted-nuclei reference. It is used to inspect the mitochondrial score
  distribution and it limits the genes used for that score, as the next section sets out. It does not enter the
  labelled object.

### What the current analysis still takes from that route

Two things, both applied by `scripts/reports/cf453_reprocessing.R` and both recorded here because the scripts that
established them are no longer in the repository.

**The nucleus QC thresholds.** Four, applied in step 1 of the reprocessing: at least 500 counts per nucleus, at
least 200 genes per nucleus, under 5% mitochondrial counts, and a mitochondrial gene score of at most 0. The first
three come from step 00, the fourth from step 01. There is no upper count limit, and the reprocessing applies all
four itself, so it does not depend on the upstream code.

**The mitochondrial score gene pool**, `data/cohorts/cf453/mt_score_genes.csv`, 28,857 Ensembl IDs. The score is a
nucleus filter — the reprocessing keeps the nuclei scoring at most 0 — so the pool decides which nuclei are
analysed. It is the gene set of the merged object of step 01, which is assembled in two concatenations, each an
inner join on genes: sequencing run 40064 with run 43035, then that result with the sorted-nuclei polyploidy
object. The polyploidy object carries fewer genes than the two sci-RNA-seq3 runs, so the second inner join is what
sets the size of the pool, and the pool is 28,857 genes rather than the full feature table. Mitochondrial genes are
those whose BioMart `chromosome_name` is `MT`; counts are normalised to 1e4 per nucleus and log1p-transformed, and
scanpy's `sc.tl.score_genes` draws its expression-matched control genes from that same pool. `cf453_reprocessing.R`
reproduces that sampling: it restricts to the pool, takes the chrM genes within it and asserts that 11 remain, bins
the pool by mean expression into 24 bins, and samples up to 50 control genes from each bin a mitochondrial gene
falls in.

### What the upstream route produced

The scANVI route selected the nuclei and named the cell types for the version of Figure 6 used until
16 December 2026. Its per-nucleus label file is no longer tracked here and nothing in the repository reads it;
Figure 6, Figure S25A and Figure S26 run entirely on the reprocessing described below.

**What can be reproduced.** From the label file onwards, the nuclei were reproduced exactly. From raw counts, that
route could not be repeated exactly even while its code was held here: scVI training depends on hardware and
software, and the clusters to remove and their cell types were chosen by hand for one run. Reproducing those labels
exactly would need the saved EMBL objects (the per-nucleus tables of steps 01 to 05).

### Open points

- The archived run is the best-supported source of the label file, but its outputs are on EMBL storage and were
  never compared with it. The later DKFZ rerun gives 303,546 nuclei, so it is not the source.
- The archived `00_load_starsolo.py` is dated 11 March 2026, after the label file (8 March). The exact copy that was
  executed is not confirmed.
- The step that wrote the label file from the final AnnData object was not found.
- The manuscript Methods say that nuclei called as doublets by Scrublet were removed. Neither route does that; see
  **Doublets** above for what each one does instead.

### Source files

The six scripts are not in this repository. Their originals are in `scirnaseq3_gem_processing/_archive/`, and the
SHA-256 of each is kept here because it is the only remaining record of exactly which copy was run.

| Script | Original | SHA-256 of the original |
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

The final set holds 345,861 nuclei, of which 272,037 are hepatocytes (128,479 pericentral, 112,015 periportal and 31,543
without a zone).

**Question.** Do the Figure 6 results depend on a label file that cannot be regenerated exactly?

`scripts/reports/cf453_reprocessing.R` processes `imported.rds` again up to the zone pseudobulks without using the
scANVI labels. It keeps the upstream nucleus QC and takes the Seurat steps of the other mouse data sets
(00b, 00c and 00f).

| Step | Setting |
| --- | --- |
| Nucleus QC | At least 500 counts and 200 genes, under 5% mitochondrial counts, mitochondrial gene score at most 0; no upper count limit |
| Clustering | 2,000 variable genes, 20 PCs, no integration between the two runs |
| Removed as whole clusters (resolution 1) | Markers of two or more cell lineages, or median below 300 genes |
| Hepatocytes | Marker genes per cluster at resolution 0.03 |
| Zones | The zonation section of 00d, run unchanged |

Two nucleus sets were used: `rebuilt` repeats the QC from the counts, with the gene list in
`data/cohorts/cf453/mt_score_genes.csv`. `rerun` takes the 330,391 nuclei that passed a later rerun of the
upstream preprocessing (`--nuclei=`; that list is not in the repository).

| | `rebuilt` | `rerun` |
| --- | ---: | ---: |
| Hepatocytes | 272,037 | 255,852 |
| Figure S25E: retained on the opposite diet | 33 of 40 | 33 of 40 |
| Figure S25E: genes with a direct interaction (q at most 0.05) | the same 10 | the same 10 |
| All eligible selections retained | 299 of 357 (84%) | 288 of 353 (82%) |

**Limits.**

- The 239,051 hepatocytes of the label-based route are not reproduced. Only the label file gives that number, and
  the new sets hold 7% to 14% more hepatocytes.
- This is the same experiment and count matrix, so the check covers nucleus selection and labelling, not biology.
- Cluster thresholds were chosen on this data set after looking at its clusters, before Figure 6 was rerun. A first rule
  (genes per count below 0.5) was rejected because it falls with sequencing depth and removed more than half of the
  label-based hepatocytes.
- Without the upstream QC, the pipeline of the other cohorts does not work here: large clusters of nuclei with few
  genes remain. Its limit of 10,000 counts would also remove 10% to 25% of the label-based hepatocytes, depending on the group.
- In `rerun`, cholangiocytes fall in the stellate cluster. Hepatocytes are not affected.

Results: `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_reprocessing/`.

## Named outputs

- `wdsd_heps_zonation_score.rds`
- `wdsd_zonation_pseudobulks_score.rds`
- `zonation_score_marker_detection.csv`
- `zonation_score_per_nucleus.csv.gz`

Of the `3_cf453_qc/` handoff this script produces only `zonation_score_per_nucleus.csv.gz`. The scANVI label file is its input, and the QC and phenotype files come from elsewhere. Every handoff file the script does produce matched its ledger `sha256` on 2026-12-09; compare against that column to confirm a rerun reproduces it.

## Downstream use

The pericentral and periportal pseudobulks behind Figure 6 and Workflows 14-16.

## Caveats

- Registered in `docs/workflow_dependencies.json` with a supporting role in `docs/manuscript_index.json` (2026-12-09). Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment and will need editing.
- Reruns overwrite the named outputs in place.
