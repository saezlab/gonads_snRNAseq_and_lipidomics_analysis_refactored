# Pipeline, data dependencies and provenance

The current zonation and standalone diet release is **expanded_markers_20261116**, selected by [analysis_release.json](scripts/config/analysis_release.json). The published outputs are under `results/current/`. The registry routes saved components into the six Results sections. Numbering identifies workflows; it is not execution order.

Use the [manuscript index](results/current_panels.md) to start from a Results section, figure panel or supplementary table. The workflow reference links back to the same manuscript entries.

Use the [complete workflow reference](docs/WORKFLOW_REFERENCE.md) for each entry's actual file inputs, producers, execution modes, outputs, validation scope and overwrite behavior. It is generated from the [editable JSON contract](docs/workflow_dependencies.json); the same relationships are available as a [filterable dependency CSV](docs/workflow_dependencies.csv) and [workflow catalog](docs/analysis_catalog.csv). The detailed [workflow plans](docs/workflow_plans/) describe methods and limitations.

The [manuscript replay](docs/MANUSCRIPT_RESULTS_REPLAY.md) uses a separate result tree arranged by Results subsection. The replay supplies new producer artifacts to their downstream consumers and retains explicit references to frozen inputs.

## Scientific data flow

Solid arrows below represent data/artifact dependencies. The second diagram shows orchestration separately. A shipped derived artifact can be read without rerunning its producer.

```mermaid
flowchart TD
  RAW[External original cell-type Seurat objects] --> W01[01 preparation and QC]
  W01 --> RNA[Supplied cell-type RNA CSVs and metadata]
  RNA --> W02[02 RNA differential analysis]
  RNA --> W03[03 lipid models on matched mice]
  RNA --> W18[18 gonad × chromosome models]
  EXP[Curated MS-DIAL exports of the 14 experiments] --> W49[49 one row per lipid]
  W49 --> W50[50 match each experiment to the FCG reference]
  W49 --> LIP[FCG lipid table and overview metadata]
  W50 --> XWALK[Crosswalk read by every other-cohort analysis]
  LIP --> W03
  LIP --> W18
  RNA --> W04[04 MOFA and global networks]
  LIP --> W04
  W03 --> W06[06 lipid structural annotation]
  W04 --> GLOBAL[07 global KD validation]
  W06 --> GLOBAL
  KD[Independent culture KD measurements] --> GLOBAL
  W03 --> FCG[05 FCG zonation models and networks]
  ZFCG[Expanded-marker FCG zone CSV transport] --> FCG
  LIP --> FCG
  FCG --> ZKD[07 zonal KD validation]
  GLOBAL --> KDFIT[Saved KD table and fit]
  KDFIT --> ZKD
  W06 --> ZKD
  ZGDX[Expanded-marker GDX zone CSV transport] --> GDX[05 paired GDX supporting analysis]
  ZDIET[Expanded-marker diet zone CSV transport] --> D14[14 standalone diet models]
  HEP[Diet whole-hepatocyte CSV transport] --> D14
  DLIP[Diet cohort whole-liver lipids] --> D14
  D14 --> D15[15 direct diet interactions]
  D14 --> D16[16 selected programmes and associations]
  D15 --> D16
  D15 --> REVISED[Figure 7E and 7G]
  D16 --> REVISED
  W03 -->|6D display order| REVISED
  D16 --> LAYOUT[Two alternative anchor layouts]
  D15 --> MANUSCRIPT[Trajectory view of 6K and alternate 6F]
  D16 --> MANUSCRIPT
  W04 --> W11[11 independent Cyp2c38 validation]
  RNA --> W11
  W02 --> W11
  KO[Independent KO lipid measurements] --> W11
  W04 --> MOON[Optional MOON and PKN extension]
  MOON --> MS[Figure S12A, S12C and Table S17 replay]
  W03 -->|S12A lipid colour| MS
  FISH[Independent csb177 RNA FISH sections] --> W23[23 whole-section FISH zonation and Figure S13H]
```

Support regulons, gene sets, validation measurements and auxiliary annotations are itemized in the complete reference. Workflow 08 is a separate raw-lipid/metadata variance analysis. Archived Workflow 09 replays the earlier human bulk liver comparison with external inputs. Workflow 10 has separate Xenium assay inputs and known execution blockers. Workflow 02's panel-restricted volcano uses FCG sci-RNA-seq.

## Optional zonation and diet batch run

```mermaid
flowchart LR
  W17[17 optional coordinator] -. stages .-> S[Three current zone transports]
  W17 -. invokes .-> F[05 FCG and zonal 07]
  W17 -. invokes .-> G[05 paired GDX analysis]
  W17 -. invokes .-> D14[14 models-only]
  W17 -. invokes .-> D15[15 models-only]
  W17 -. invokes .-> D16[16 full presentation]
  W17 -. invokes .-> A[Anchor layouts and QA]
  W17 -. invokes .-> M[Trajectory view of 6K and alternate 6F]
  D14 --> D15
  D14 --> D16
  D15 --> D16
  D16 --> A
  D15 --> M
  D16 --> M
```

Dotted arrows are calls; they do not imply that the diet cohort uses original FCG estimates. The diet study is analysed independently. Age differences preclude a simple causal bridge to the original cohort. RNA zones are paired profiles within each mouse; lipid measurements are whole-liver. Diet association and threshold-defined edge gains/losses remain exploratory.

### Scientific inputs for FCG, GDX and diet

| Input group | Producer / handoff | Availability |
| --- | --- | --- |
| Current FCG, GDX and diet zone manifests and all layers | Supplied expanded-marker pseudobulks; registry `current_*_zonation_transport` | Shipped split CSV transports |
| Diet whole-hepatocyte manifest | Registry `wdsd_hepatocytes_transport`; mandatory14 intake even in models-only mode | Shipped; additional to the diet zone data |
| FCG and diet lipid measurements; TF/pathway resources | Curated input files under `data/` and `support/` | Shipped; exact files in the reference |
| `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData` and `enrichment/lipid_class_enrichment_scores.RData` | Workflow03 | Shipped derived prerequisites |
| `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/lipids_with_structure.csv` | Workflow06; consumed by zonal07 structural plots | Shipped derived prerequisite |
| `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/knockdown_t_table.csv` and `knockdown_ttop_list.RData` | Independent KD fit in Workflow07 global branch | Shipped derived prerequisites; KD measurements are unchanged |

The zonal workflows reuse the shipped lipid DE, structural annotations and
independent KD fit. The current cohort inputs are the [CSV transports](docs/PSEUDOBULK_CSV_INPUTS.md).
Registry `current_input_root` and the `*_rds` keys identify local originals or
compatibility exports.

## Reproducing from a public checkout

### R packages

Everything runs on R 4.4.3. The package versions the published numbers were
produced with are in [`envs/R_limma_edger.txt`](envs/R_limma_edger.txt), to be
installed into `.local/R-library`, which every workflow and figure script puts
in front of the system library. The other packages the scripts load are listed
with their versions in [`envs/R_packages.txt`](envs/R_packages.txt). Only `limma`, `edgeR` and `statmod` are pinned,
because `limma` is the one package whose version has moved a published number:
3.66.0 changed `voom()`'s `adaptive.span` default. Every `voom()` call in the
repository now passes `adaptive.span = FALSE`, which is what makes the fits the
same under limma 3.62.2 and 3.68.5; that argument, not the pin, is the thing to
keep when adding a fit.

Run R in a UTF-8 locale, for example `LC_ALL=en_US.UTF-8`. The panel text contains characters
(♀, ♂, ×, −) that R cannot draw in the C locale, where Workflow 19 and the sex-by-diet report stop,
and the sort order of the locale decides which permutations Workflow 48 draws.

### Lipid tables first

Every lipid analysis reads the tables under `data/metabolomics/`, so it runs without
rebuilding them. Committed there are:

- `<experiment>_neg.csv`, `<experiment>_pos.csv` and `<experiment>_merged.csv` for each of the
  14 experiments: the curated export of each ion mode and the deduplicated table;
- `<experiment>/`: the sample sheet and the injection list of each ion mode, and the FCG
  liver matrix, `fcg_liver_csb126/fcg_liver_csb126_matrix.csv`;
- `lipid_crosswalk.csv`, `lipid_feature_dedup_summary.csv` and `manifest.csv`;
- under `<experiment>/raw/`, the curated MS-DIAL exports that a panel or result reads directly:
  the raw, TIC and BMIS exports of the sorted-hepatocyte lipids and metabolites and of the XX
  and XO livers, and the TIC exports of the CSB334, CSB335, CSB336 and Pnpla3 experiments;
- the feature ledger of the sorted hepatocytes, and the earlier merged FCG, gonadectomy and
  April 2025 knockdown tables that Workflows 12, 30 and 31 read.

The remaining facility exports are not committed. They are needed only by
`scripts/maintenance/build_lipidomics_inputs.py`, which wrote the tables of each ion mode, and by
Workflow 41, the internal-standard control. `manifest.csv` gives the path and SHA-256 of every
export the tables were built from.

To rebuild the merged tables and the crosswalk from the committed tables of each ion mode, run the
two workflows below before any other lipid step, with `--promote`: Workflow 50 reads the feature
ledgers that Workflow 49 then writes into `data/metabolomics/<experiment>/`.

```sh
# One row per lipid in each of the 14 experiments (Python standard library only).
python3 -I scripts/workflows/49_lipid_feature_dedup.py --output=results/runs/lipid_dedup

# Match each experiment to the FCG liver reference by formula and retention time.
# Needs numpy, pandas and statsmodels: pip install -r envs/python_lipidomics.txt
python3 -I scripts/workflows/50_lipid_crosswalk.py --output=results/runs/lipid_crosswalk
```

Both refuse to write into a directory that exists. Add `--promote` to copy the
tables over `data/metabolomics/`, which is what every downstream workflow reads;
without it the run only writes to its own output directory. Workflow 49
reproduces the 14 committed tables byte for byte, and Workflow 50 the committed
crosswalk, in the environment pinned in `envs/python_lipidomics.txt`.

The rules, and what changed when they were introduced, are in the plans of
[Workflow 49](docs/workflow_plans/49_lipid_feature_dedup.md) and
[Workflow 50](docs/workflow_plans/50_lipid_crosswalk.md).


Run maintained R entries from the repository root with the required packages installed. Reading shipped panels and tables needs no model refit. Reproducing full Workflow01 requires excluded original whole-cell-type FCG/GDX Seurat objects; public downstream analyses can start from the committed cell-type CSVs instead. Workflow00 is a legacy HPC preprocessing reference, with an explicit external import/name handoff to01; it did not generate the current expanded-marker transports as a reproducible numbered step.

### FCG and paired gonadectomy execution

```sh
# FCG models, networks and panels, followed by the zonal knockdown validation.
Rscript scripts/workflows/05_zonation_analysis.R --output=results/runs/fcg_zonation
Rscript scripts/workflows/07_validation_experiments.R --output=results/runs/fcg_zonation

# Paired sham/gonadectomy supporting analysis.
Rscript scripts/workflows/05_zonation_analysis.R --cohort=gdx --output=results/runs/gdx_zonation
```

Both Workflow 05 modes read the current registry-selected transports. For
zonal 07 in a different output directory, pass the prior FCG05 checkpoint with
`--parent=PATH`. Its sibling `networks/` supplies the four reference networks.
Each entry has a `--validate-only` check for its immediate prerequisites.

### Standalone diet execution

Workflow 14 reads the current expanded-marker diet transport by default. Use a
fresh destination at every stage and pass the new parents explicitly.

```sh
Rscript scripts/workflows/14_cf453_standalone_figure6.R --models-only --output=results/runs/diet_models
Rscript scripts/workflows/15_cf453_diet_impact_figure6.R --models-only --parent=results/runs/diet_models/models.rds --output=results/runs/diet_direct
Rscript scripts/workflows/16_cf453_diet_rewiring_figure6.R --parent=results/runs/diet_models/models.rds --direct=results/runs/diet_direct/diet_analysis.rds --output=results/runs/diet_rewiring
Rscript scripts/reports/cf453_figure6a_layouts.R --parent=results/runs/diet_rewiring/rewiring_analysis.rds --output=results/runs/diet_layouts
Rscript scripts/reports/cf453_manuscript_panels.R --lipids=results/runs/diet_direct/tables/lipid_results.csv --edges=results/runs/diet_rewiring/source_data/Fig6C_network_gain_loss.csv --output=results/runs/figure6_manuscript
```

Adjacent parent provenance is required. Defaults15/16 point to the approved release, not whichever fresh sibling directory was most recently written. Ignored `.rds` caches are absent in a public checkout and must be regenerated or restored before cache-consuming modes. Workflow16 `--models-only` still performs its full numerical/resampling stage;14/15/16 have no `--validate-only` option.

Render revised Figure 7E and 7G from the saved tables in the fresh 15 and 16 runs.
The class order defaults to the shipped Workflow 03 table.

```sh
Rscript scripts/reports/cf453_revised_figure6.R \
  --lipids=results/runs/diet_direct/tables/lipid_results.csv \
  --anchors=results/runs/diet_rewiring/source_data/Fig6A_anchor_gene_shifts.csv \
  --classes=results/runs/diet_rewiring/source_data/Fig6B_lipid_class_shift.csv \
  --network=results/runs/diet_rewiring/source_data/Fig6C_network_gain_loss.csv \
  --full-edges=results/runs/diet_rewiring/tables/edges.csv \
  --output=results/runs/figure6_revised
Rscript scripts/reports/cf453_manuscript_panels.R \
  --lipids=results/runs/diet_direct/tables/lipid_results.csv \
  --edges=results/runs/diet_rewiring/source_data/Fig6C_network_gain_loss.csv \
  --output=results/runs/figure6_manuscript
```

To render the shipped panel sources, pass only `--output` and `--full-edges`
with a matching local or regenerated complete Workflow 16 ledger. The output
includes 6B–D and the Network6E_reference graphic, their source CSVs and a verification summary. See the
[revised Figure 7 contract](docs/workflow_plans/16_cf453_diet_rewiring_figure6.md#revised-manuscript-figure-7).

The correlation-by-diet renderer for 6E also accepts `--output` on its own to read its
two shipped sources. The earlier example shows explicit paths for a fresh run.

### Revised manuscript panel replay

The saved-result report renders the FCG lipid and RNA panels, retained Xenium
assay panels, MOFA and validation panels, expanded-marker zonation panels and
S19C. Its PCA panels reproduce the released coordinate calculations. It reads
saved differential and association results for the other panels.

```sh
Rscript scripts/reports/render_saved_manuscript_panels.R --output=results/runs/revised_saved_panels
Rscript scripts/reports/render_saved_manuscript_panels.R --panels=2F,4C,5C,5D --output=results/runs/selected_manuscript_panels
```

Use `--input-root=PATH` to read another manuscript-shaped result tree.
Figure 4A uses `rhdf5` or a Python environment with `h5py`. Each run records
its panel sources, upstream result files and their hashes. See the
[saved-panel workflow plan](docs/workflow_plans/saved_manuscript_panels.md).

### Factorial fits and MOON manuscript replay

```sh
Rscript scripts/workflows/18_fcg_gonad_chromosome.R --output=results/runs/revised_fcg_factorial
Rscript scripts/moon/ancillary/render_factor1_manuscript_panels.R --output=results/runs/revised_moon_panels
```

[Workflow 18](docs/workflow_plans/18_fcg_gonad_chromosome.md) fits the
matched FCG lipid and hepatocyte factorial models for Figures S1G and S4A
and Table S4. The [MOON replay](docs/workflow_plans/moon_factor1_manuscript_panels.md)
re-extracts the four- and six-layer expanded Factor 1 states for Figures S12A
and S12C and Table S17. Both accept `--validate-only` for the numerical
checks in memory and write panel and table files to fresh destinations.

### Nucleus and follow-up cohort handoffs

```sh
handoff=../misc/data/for_aurelien_20261204
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg \
  --input="$handoff/1_fcg_zonation" --output=results/runs/fcg_nuclei
```

Use `--cohort=cf453`, `gdx`, `p14` or `human` for the independent
follow-ups. The [Workflow 19 plan](docs/workflow_plans/19_manuscript_cohort_panels.md)
lists the five supplied inputs, manuscript outputs and verified comparisons.
Use `--panels=4A,S13B` for the compact FCG replay. The full FCG replay also
uses the scored object's expression and count layers. Human fitting starts
at the donor-zone pseudobulks and checks the supplied fitted roster.

The [all-nucleus QC and cell-type panels](docs/workflow_plans/19_manuscript_cohort_panels.md#fcg-all-nucleus-qc-and-cell-types)
(S3A–E, S3F, S3G and S3H) read compact exports of the annotated FCG object.
Write them once on the HPC with `00b_fcg_nucleus_exports.R`; rendering then
needs neither Seurat nor the object.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=atlas \
  --input=results/runs/fcg_nucleus_exports_20261209 --output=results/runs/fcg_atlas
```

### Local assay panel replay

Workflow 19 also renders 4D, 4E, 4I, 6E, S1H, S4C, S4D, S9B, S11B,
S10C and S17D, together with Tables S8 and S21. The S10A run adds the blocked
siRNA response panels and both parts of Table S20. The
[assay replay plan](docs/workflow_plans/19_manuscript_cohort_panels.md#local-assay-replay)
lists the project-local inputs, overrides and related workflows.

```sh
S=data/RNA/primary_hepatocytes
APRIL=$S/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv

Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays \
  --panels=4D,4E,4I,6E,S1H,S9B,S10C,S11B,S17D --april=$APRIL \
  --csb334=$S/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv \
  --csb335=$S/salmon/salmon.merged.gene_counts_length_scaled_csb335.tsv \
  --csb336=$S/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv \
  --output=results/runs/local_assay_panels

Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays \
  --panels=S10A --april=$APRIL \
  --csb334=$S/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv \
  --csb336=$S/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv \
  --output=results/runs/workflow19_sirna_responses
```

S4C and S4D also need the Seurat objects `data/RNA/fcg_pseudobulks.rds` and
`data/RNA/gdx_pseudobulks.rds`, which are not in the published tree.

The [binding-site replay](docs/workflow_plans/19_manuscript_cohort_panels.md#liver-ar-and-erα-binding)
combines public liver ChIP peaks with the FCG hepatocyte contrasts for S4B
and Table S7.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=binding \
  --input=results/runs/public_binding_sources_20261208 \
  --output=results/runs/workflow19_binding_overlap_20261208_verified
Rscript scripts/reports/render_saved_manuscript_panels.R --panels=S9A \
  --output=results/runs/revised_saved_network_20261208_verified
```

### December phenotype, siRNA and sorting replays

Workflow 19 renders [S11A](docs/workflow_plans/19_manuscript_cohort_panels.md#cyp2c38-organ-weights)
from the organ-weight table. The [S10B replay](docs/workflow_plans/19_manuscript_cohort_panels.md#sirna-efficiency-across-five-rounds)
refits the five RNA-seq rounds and verifies the tracked Table S19.
The [S15A replay](docs/workflow_plans/19_manuscript_cohort_panels.md#sorted-hepatocyte-source-analyses)
uses the executed TFN29 RNA fit and refits the paired metabolite source data.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=phenotype --input=. \
  --organ-weights=data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv \
  --omics-key=data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv \
  --output=results/runs/workflow19_phenotypes
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sirna \
  --output=results/runs/workflow19_sirna_efficiency
sorted=results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15A \
  --sorted-rna="$sorted/FigS15A_sorted_hepatocyte_rnaseq_zone.csv" \
  --facs-cpm=data/external/ben_moshe_2019/BenMoshe2019_SuppTable2_cpm.csv \
  --metabolite-reference="$sorted/FigS15A_sorted_hepatocyte_metabolomics_sex.csv" \
  --output=results/runs/workflow19_sorting_qc
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15E \
  --output=results/runs/dec13_s22e
```

The approved [Table S19](results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv)
is in the current Results tree. S15E plots the per-mouse PC / PP ratios of
PI 36:2 and PI 40:6 and the sex × zone interaction, and keeps the
lipidome-wide relative fits as source tables.

### Published human plasma lipid replay

Workflow 19 rebuilds Table S3b and renders Figure 1J–K and S2C from the
published Beyene supplements and the 43 FCG mice shared with RNA. The
[plasma replay plan](docs/workflow_plans/19_manuscript_cohort_panels.md#published-human-plasma-lipid-comparison)
gives the download commands, contrast columns and matching rules.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma \
  --input=results/runs/beyene_2020 --output=results/runs/dec13_plasma
```

### Published mouse liver lipid replay

Workflow 19 rebuilds Figure S2A and Table S3a from the Soares Figure 5
vector PDF, the Surma supplementary workbook and the shared FCG lipid
reference. The [mouse liver replay plan](docs/workflow_plans/19_manuscript_cohort_panels.md#published-mouse-liver-lipid-comparison)
gives the source files, download commands and model definitions.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=mouse \
  --input=results/runs/published_mouse_lipidomes_20261208 \
  --output=results/runs/workflow19_mouse_lipidomes_20261208_verified
```

### XO lipidomics and zonation assignment handoff

Workflow 19 uses the 8 December handoff for [S1F and Table S5](docs/workflow_plans/19_manuscript_cohort_panels.md#xo-versus-xx-female-liver-lipidomics)
and [S14B and Table S23](docs/workflow_plans/19_manuscript_cohort_panels.md#score-based-and-two-marker-zonation).
The first refits both lipid ion modes with the roster from the TIC headers
and matches the saved FCG chromosome contrast. The second checks the seven
contrast summaries from the executed B1 comparison.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=xo \
  --output=results/runs/workflow19_xo_lipidomics_FRESH   # reads data/metabolomics/xx_vs_xo_20260619
handoff=PATH  # folder with the two Table S23 files; not distributed with the repository
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assignment \
  --input="$handoff/exports" --output=results/runs/workflow19_zonation_assignment_20261208_verified
```

### Whole-section RNA FISH zonation

[Workflow 23](docs/workflow_plans/23_gdx_rna_fish_zonation.md) segments one
Cyp2e1/Cyp2f2 RNA FISH section from each of 17 csb177 mice into pericentral and
periportal tissue and renders Figure S13H. The segmentation does not depend on
staining intensity. A full run reads the raw slides from the analysis share and
uses one LSF job per slide. Without the images, `--from-segmentation` re-runs the
statistics and figures from the published label maps. Use that mode to produce the
Workflow 23 run for the consolidated replay index; it reproduces the published
tables and panel PNG byte for byte.

```sh
bash scripts/workflows/23_gdx_rna_fish_zonation.sh \
  --vsi=/omics/odcf/analysis/OE0538_projects/DO-0012/imaging/dkfz/20261204_gdx_fish \
  --scheduler=lsf --output=results/runs/workflow23_gdx_rna_fish_20261209
bash scripts/workflows/23_gdx_rna_fish_zonation.sh \
  --from-segmentation=results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish \
  --output=results/runs/workflow23_figures_20261209
```

The same entry with `--cohort=cyp2c38ko` segments the 12 male csb327 sections (*Cyp2c38* hetKO versus wild type) and renders
Figure S14E.

### Hormone replacement and zonation

[Workflow 33](docs/workflow_plans/33_gdx_hormone_zonation.md) tests whether testosterone or estradiol restores the sex bias of
zonation after gonadectomy (Figures 6G and 6H) and the gonadal regulatory programme (Figure S5E). It runs from tracked
pseudobulk counts in about 3 minutes.

```sh
Rscript scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/workflow33_hormone_zonation_DATE
```

### MALDI-MSI lipid zonation

[Workflow 24](docs/workflow_plans/24_maldi_msi.md) tests sex differences in lipid
zonation by MALDI-MSI with same-section Cyp2f2 RNA FISH. Experiment 4 (3 mice per
sex, one tissue-microarray core each) gives Figure 5H, S16D and Table S26;
Experiment 2 (one whole section per sex) gives the whole-section images S15B–C;
S16C compares the two. It reads only the derived tables in `data/maldi_msi/`
and checks every statistic against the collaborator's notebook tables.

```sh
Rscript scripts/workflows/24_maldi_msi.R --validate-only
Rscript scripts/workflows/24_maldi_msi.R --output=results/runs/workflow24_maldi_20261210
```

### Consolidated manuscript replay index

Use the report indexer on completed runs to link panels, source CSVs and
supplementary tables by manuscript section. It verifies that all references
for each supplied producer are present, records SHA-256 per file and links
each result to its workflow and input provenance. Provide one `--run` per
completed output directory. The example uses the five December cohort
directories and the assay, binding and published lipidome runs for
Workflow 19. Table S3a and S3b and Table S20a and S20b each have their own
replay and source links. Table S15 has two components told apart by file name:
S15a (enzyme panel, Workflow 26, Figures 3A and S7A) and S15b (enzyme knockdowns,
Workflow 07, Figure S8C). Tables S18 and S29 are saved results that no run
exports under those numbers (`"replay_export": false` in the manuscript index),
so `--run 07` does not ask for them.

Runs of Workflows 07, 24 and 26 record their inputs in `input_provenance.csv`
(path and SHA-256) and write tables to `tables/`. The indexer accepts that
layout when a run has no `input_sha256.csv`, and still requires a SHA-256 for
every input. Workflow 19 supplies only Figure S11A from the phenotype cohort, so
Workflow 23 alone supplies Figure S13H. Use fresh 6B–D and 6E exports because the previous network replay claimed
the 6E filename. The example uses the matching local full Workflow 16 ledger.
Replace the run names with your own fresh directories throughout. For an atlas
and FISH handoff without the original runs, stage the reviewed panels with
the released CSVs and input ledgers. This step only copies existing results.
S3F includes the cell-type centres. Individual nucleus coordinates require
the original 00b export. You can also supply full atlas and FISH runs directly.

```sh
python3 scripts/reports/stage_archived_panels.py --output results/runs/archived_panels_dec13
Rscript scripts/reports/cf453_revised_figure6.R \
  --full-edges=results/runs/native_expanded_markers_20261125/cf453_rewiring/tables/edges.csv \
  --output=results/runs/figure6bcd_20261213
Rscript scripts/reports/cf453_manuscript_panels.R --output=results/runs/figure6e_20261213
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=human \
  --input=../misc/data/for_aurelien_20261204/5_human_snrnaseq --output=results/runs/dec13_human
Rscript scripts/workflows/07_validation_experiments.R --enzyme-kd-only --output=results/runs/workflow07_enzyme_kd_20261211
Rscript scripts/workflows/07_validation_experiments.R --lipid-treatment-only --output=results/runs/workflow07_lipid_treatment
Rscript scripts/workflows/24_maldi_msi.R --output=results/runs/workflow24_maldi_20261213_review
Rscript scripts/workflows/26_enzyme_panel.R --output=results/runs/workflow26_enzyme_panel_20261213
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=phenotype --input=. --panels=S11A \
  --organ-weights=data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv \
  --omics-key=data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv \
  --output=results/runs/workflow19_s16b_omics_20261213
```

```sh
run_dir=results/runs
cohort_run="$run_dir/workflow19_james_20261204"
python3 scripts/reports/index_manuscript_replays.py \
  --run 6BE_revised "$run_dir/figure6bcd_20261213" \
  --run 6BE_manuscript "$run_dir/figure6e_20261213" \
  --run saved_manuscript_panels "$run_dir/revised_saved_panels_20261204" \
  --run saved_manuscript_panels "$run_dir/revised_saved_network_20261208_verified" \
  --run 18 "$run_dir/revised_fcg_factorial_verified_20261204" \
  --run MOON_MANUSCRIPT "$run_dir/revised_moon_panels_verified_20261204" \
  --run 19 "$cohort_run/fcg" --run 19 "$cohort_run/gdx_verified" \
  --run 19 "$cohort_run/cf453_assembly" --run 19 "$cohort_run/p14_assembly" --run 19 "$run_dir/dec13_human" \
  --run 19 "$run_dir/workflow19_local_assays_20261208_verified" \
  --run 19 "$run_dir/dec13_plasma" \
  --run 19 "$run_dir/workflow19_mouse_lipidomes_20261208_verified" \
  --run 19 "$run_dir/workflow19_sirna_responses_20261208_final" \
  --run 19 "$run_dir/workflow19_binding_overlap_20261208_verified" \
  --run 19 "$run_dir/workflow19_xo_lipidomics_20261208_verified" \
  --run 19 "$run_dir/workflow19_zonation_assignment_20261208_verified" \
  --run 19 "$run_dir/workflow19_s16b_omics_20261213" \
  --run 19 "$run_dir/dec13_sirna" \
  --run 19 "$run_dir/workflow19_sorting_qc_20261209_verified" \
  --run 19 "$run_dir/dec13_s22e" \
  --run 19 "$run_dir/archived_panels_dec13/atlas" \
  --run 23 "$run_dir/archived_panels_dec13/fish" \
  --run 07 "$run_dir/workflow07_enzyme_kd_20261211" \
  --run 07 "$run_dir/workflow07_lipid_treatment" \
  --run 24 "$run_dir/workflow24_maldi_20261213_review" \
  --run 25 results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis \
  --run 26 "$run_dir/workflow26_enzyme_panel_20261213" \
  --output "$run_dir/manuscript_replay_20261214_stat5"
```

The example uses the local December replay names. The index places the MOON
cutoff and depth comparison (S12C and Table S17) under Methods. The selected
four-layer Factor 1 network remains the Results reference.

### Refresh the current figure panels and catalog

The [current panels](results/figure_panels/README.md) are the individual files
for manual figure assembly and final polishing. Use the numbered figure
directories to find each PDF. After regenerating a producer's
outputs, build a fresh [consolidated replay index](#consolidated-manuscript-replay-index)
using the updated run and the selected runs for the other producers. Then
refresh the panel folder and the local JSON catalog from that index.

```sh
python3 scripts/reports/refresh_manuscript_catalog.py \
  --replay results/runs/manuscript_replay_20261214_stat5 \
  --assembly results/runs/revised_figure_assembly_20261204 \
  --promote-only FigS6A,FigS6B,FigS6C,FigS6D
```

This example promotes the four reviewed S6A–D panels. Use a fresh replay directory
for each new index and pass that same path to the refresh. Change the selection for
other panels or omit `--promote-only` to replace every panel after reviewing
the entire replay. A selective refresh still requires complete coverage of
existing canon panels. It checks the full manifest and records a different
candidate render with `retained` and `replay_sha256` alongside the canon hash.
Confirm that replay sources match retained artwork before using this option.
Keep the catalog and all run folders local.

The refresh checks the replay checksums, copies the artwork and records the
copy checksums in `results/figure_panels/panel_manifest.csv`. A complete
selection retains previously promoted panels whose labels are still in the
manuscript index. Keep manually polished figures in your assembly workspace.

The Git-ignored `results/runs/manuscript_catalog.json` uses repository-relative
paths and manuscript IDs such as `FigS5B` and `TableS9`. Panel entries link
to section and workflow IDs, source CSVs, supplementary tables, the replay's
input ledger and an assembled proof when available. In schema v2, use
`panel_gaps` to identify the work remaining for panels outside the canon.

| Category | What to check |
| --- | --- |
| `missing_computational_results` | Check for an omitted replay or an analysis or export that still needs to run. |
| `external_artwork` | Check the selected images or manual assembly. Artwork can already be verified outside the canon. |
| `pending_experimental_data` | Obtain experimental inputs or confirm whether the comparison remains in scope. |

Each listed panel has a `gap_category` and `next_action`. For partial and
external panels, maintain both fields in `docs/manuscript_index.json`. Split
grouped entries if actions differ. Remove both fields when moving to a workflow
output. Ready panels and schematics stay out of all three lists. The legacy
`missing_result_panels` list combines the three groups in manuscript order.
It is not a count of unfinished analyses. `--partial-run` links source CSVs
and input ledgers for unfinished panels. The optional `--assembly` argument links existing
proofs whose panel order, labels and PDF hashes match the selected replay.

### Optional figure assembly proofs

The assembly report reads `artifacts.csv` from a verified replay. It checks
the producer and manuscript sections against the manuscript index and the
PDF filename and SHA-256 against the replay inventory. It places the vector
PDFs in manuscript order on individual A4 pages.
It lists the source panels and placements for each assembled figure and
the verified panels still missing from the other figures. Use this for
layout review when needed. Publication assembly uses the individual panels.

```sh
python3 scripts/reports/assemble_manuscript_figures.py \
  --replay results/runs/manuscript_replay_20261204_assembly \
  --output results/runs/revised_figure_assembly_20261204
```

This report uses `pypdf` and `reportlab`. Use `--figure S5` to assemble just
S5 in a fresh directory.

### Full supplementary figure proofs

This report reads the current panels in `results/figure_panels/`, checks each
PDF against `panel_manifest.csv` and places them in manuscript order, with
panel letters, on one page per figure in
`results/figure_panels/full_supp_figures/`. Every manuscript supplementary
figure fits one page. A figure listed in `SPLITS` in the script would be
divided into separate, renumbered figures, and the README maps every assembled
figure back to its manuscript panels; `SPLITS` is empty. Panels without a repository PDF (external artwork or
pending data in `docs/manuscript_index.json`) become labelled grey
placeholders. `assembly.csv` records each placement, scale and source hash.
The catalog refresh keeps this folder; rerun the report after panels change.

The page follows the seven main figures rather than a paper size, measured from
`FCGL_Fig1.ai` ... `FCGL_Fig6.ai` on 24 December 2026: it is as wide as their
artboard (612 pt) with their median 6 mm margin, and it grows downwards instead
of scaling the panels down to a fixed height, so a supplementary panel and a
main-figure panel are the same size once both are placed at the manuscript's
column width. The panel letters are their Arial Bold 12 pt, black, at the
panel's top-left corner. No figure title is drawn: the legend carries it.

```sh
python3 scripts/reports/assemble_supplementary_figures.py
```

It needs `pypdf` and `reportlab`, at the versions in
`envs/python_figure_reports.txt`.

### Full main figures

The seven main figures are assembled the same way, but they are not free to
choose a layout: James has already made them in `FCGL_Fig1.ai` ...
`FCGL_Fig6.ai`, so the report borrows their geometry and redraws the content
from the repository. Every position, scale and panel letter comes from
`results/figure_panels/main_figure_layout.csv`, measured from those six files
on 25 December 2026 -- the `%AI3_Cropmarks` artboard, the Illustrator link
matrices and the text matrices of the letters. Each page is the artboard, 612 x
792 pt, and carries the connector page of Figures 1 to 4 underneath, then the
panels, then the letters in James's own Arial Bold 12 pt positions, which are
not the supplementary convention. Panels 2G, 3D and 6D were still drawn
by hand in the artwork; their scripts draw them on the artboard region they
occupy, so the assembled page already carries the repository's version.

Every panel goes in at 100% (James, 25 December 2026: "the key is to have >7pt
font and sufficient white space between panels"), because scaling at placement
is what pushes 7 pt type below 7 pt. The artwork scaled five links (1J, 2I, 2J,
3F and 5G); their scripts were changed on 25 December 2026 to draw at the slot
size, so `artwork_scale` is now 1 in every row and the README lists any that
stops being so. The assembled page is the reference for the figure; the `.ai`
files are archived. `assembly.csv` records every placement and source hash.
Writes `results/figure_panels/full_main_figures/`; the catalog refresh keeps
the folder, and the panel check in `build_analysis_index.py` reads the layout.

```sh
python3 scripts/reports/assemble_main_figures.py
```

### Batch reproduction and manuscript audit

```sh
Rscript scripts/workflows/17_expanded_marker_zonation_update.R --validate-only
Rscript scripts/workflows/17_expanded_marker_zonation_update.R --output=results/runs/expanded_markers_reproduction
```

Workflow 17 stages the current inputs, runs the individual workflows and
records a QA log. Its validation checks the three zone transports, two engine
files and saved KD artifacts. `--with-manuscript-audit` additionally uses local
historical caches, preprocessing references and the private November DOCX. Use
`--report-only --output=PATH` to refresh reports from a complete, writable saved
batch. The [Workflow 17 plan](docs/workflow_plans/17_expanded_marker_zonation_update.md)
documents the input and restoration requirements.

## Execution and overwrite limits

- Current full public05/07 zonal,14,17 and6A-layout entries reject the approved release root and descendants independently of cache presence. Fresh destinations remain required. Existing generic freshness guards also apply. Explicit saved-result refresh modes have their own documented write semantics.
- Workflows01–04,06 and08 execute on source and have fixed output paths, without a safe validation CLI or general fresh-output option. Use an isolated checkout/copy for a reproduction. Passing `--help` does not make these scripts read-only. `analysis_config.R`/`DATASETS` do not globally redirect their literal paths.
- Workflow04's `--reuse-models-only` mode requires all eleven specific factor-count model files before writing and supports a read-only `--model-dir=PATH`. The unflagged mode can train if its cache is incomplete. MOFA2 is required for both modes.
- Workflow07 `--global-only --output=<fresh>` regenerates independent KD/global/structural validation separately from the current zonal branch. It reads04 network and06 structural artifacts. Its validation mode is a prerequisite check; Workflow11's `--validate-only`, by contrast, fits the observed weighted limma model in memory.
- Workflow07 `--fig3fg-only --output=<fresh>` regenerates the two Figure 3 panels from the saved knockdown t-table and global MOFA network. The scatter, regression and ULM use one row per matched lipid.
- Internal staging/engine helpers are called by maintained public entries; direct helper execution is not a substitute for the public rerun contract. Frozen05/07 bodies remain under `scripts/core/engines/`.

Validation is workflow-specific. The complete reference describes its exact scope and which commands mutate saved outputs. No validation flag alone certifies scientific reproducibility.

## Frozen references, optional branches and provenance

| Branch | Required reference | Boundary |
| --- | --- | --- |
| Historical12 and phase wrappers05b/05c | Original two-marker inputs/networks selected by explicit historical registry keys | Do not substitute current zones |
| Independent11 and wrappers07b/07c | Whole-hepatocyte FCG, frozen04 pairs, independent KO data | No expanded-marker zonation dependency |
| Historical human bulk liver (09) and Xenium (10) | External raw inputs and software/resources | The bulk liver comparison is archived. Xenium (10) rebuilds its tables from the public BioImage Archive deposit S-BIAD3448 and checks them against the retained workbooks; its environment is `scripts/core/xenium/environment.yml`. |
| COSMOS/MOON/PKN | Frozen factors/priors/extraction states and branch-specific references | Active optional extension; see [causal map](docs/CAUSAL_ANALYSIS_MAP.md); full fits have a separate pinned environment |

[Organization/provenance](docs/REPOSITORY_ORGANIZATION.md) maps archived inputs/results and recovery by recorded path/SHA256. Historical manifests retain their original embedded paths and hashes. Strict historical code/plan snapshot QA may report drift after documentation edits; that differs from checking preserved scientific bytes or ordinary parent-cache validity. Do not update frozen hashes to conceal a mismatch.

To adopt a future release, preserve and validate it before changing the registry, input/result manifests and documentation. For documentation edits, update the JSON contract and matching plan, regenerate the reference, then run:

```sh
python3 scripts/maintenance/build_workflow_documentation.py --check  # Python 3.13 or later
python3 scripts/maintenance/verify_repository_organization.py
python3 scripts/maintenance/audit_github_readiness.py --strict
```

The [18 November documentation audit](docs/provenance/workflow_documentation_audit_20261118.json) records coverage, preservation and guard-only changes. The earlier layered overview is preserved under [miscellaneous/documentation/dependency_audit_20261118](miscellaneous/documentation/dependency_audit_20261118/README.md).
