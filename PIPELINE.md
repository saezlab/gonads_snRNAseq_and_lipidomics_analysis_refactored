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
  LIP[Supplied FCG lipids and overview metadata] --> W03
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
  D16 --> LAYOUT[Two alternative anchor layouts]
  D15 --> MANUSCRIPT[November A4 alternatives for 6B and 6E]
  D16 --> MANUSCRIPT
  W04 --> W11[11 independent Cyp2c38 validation]
  RNA --> W11
  W02 --> W11
  KO[Independent KO lipid measurements] --> W11
  W04 --> MOON[Optional MOON and PKN extension]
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
  W17 -. invokes .-> M[November A4 alternatives for 6B and 6E]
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

For plot-only replay of the November A4 layouts, `Rscript scripts/reports/cf453_manuscript_panels.R --output=results/runs/figure6_manuscript` reads the two shipped CF453 source CSVs. Fresh runs pass both source paths as above. The revised Figure 6B volcano uses Workflow 15's direct `sex_diet` results, and the revised 6E network uses the selected pairs from Workflow 16.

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
| Historical12/13 and phase wrappers05b/05c | Original two-marker inputs/networks selected by explicit historical registry keys | Do not substitute current zones; CF459 lacks matching expanded-marker input |
| Independent11 and wrappers07b/07c | Whole-hepatocyte FCG, frozen04 pairs, independent KO data | No expanded-marker zonation dependency |
| Historical human bulk liver (09) and Xenium (10) | External raw inputs and software/resources | The bulk liver comparison is archived. Xenium requires code and input review before end-to-end execution. |
| COSMOS/MOON/PKN | Frozen factors/priors/extraction states and branch-specific references | Active optional extension; see [causal map](docs/CAUSAL_ANALYSIS_MAP.md); full fits have a separate pinned environment |

[Organization/provenance](docs/REPOSITORY_ORGANIZATION.md) maps archived inputs/results and recovery by recorded path/SHA256. Historical manifests retain their original embedded paths and hashes. Strict historical code/plan snapshot QA may report drift after documentation edits; that differs from checking preserved scientific bytes or ordinary parent-cache validity. Do not update frozen hashes to conceal a mismatch.

Figure 4A, Figures S17B and S19A, and Table S22 require nucleus-level results and confirmation of the executed retained-marker lists from James.

To adopt a future release, preserve and validate it before changing the registry, input/result manifests and documentation. For documentation edits, update the JSON contract and matching plan, regenerate the reference, then run:

```sh
python3 scripts/maintenance/build_workflow_documentation.py --check
python3 scripts/maintenance/verify_repository_organization.py
python3 scripts/maintenance/audit_github_readiness.py --strict
```

The [18 November documentation audit](docs/provenance/workflow_documentation_audit_20261118.json) records coverage, preservation and guard-only changes. The earlier layered overview is preserved under [miscellaneous/documentation/dependency_audit_20261118](miscellaneous/documentation/dependency_audit_20261118/README.md).
