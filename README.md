# Gonadal hormone coordination of sex-specific adult liver physiology

Analysis code and results for the Four Core Genotypes mouse liver study, with independent validation and a standalone sex × diet × liver-zonation analysis.

> ### Why the December 2026 revision branch is so large — read this first
>
> `james/revision-20261219` changes more than two thousand files. One defect is
> responsible for most of it. On 21 December we found that **we had been counting
> the same lipid more than once, and matching lipids between experiments by
> name.** The curated exports carry one row per lipid *name*, so a single peak
> detected as two adducts was two rows: 185 of the 1,254 FCG liver features were
> duplicates or not lipids, and the matrix is now **1,069** (Western diet: 1,129
> → **966**). Names are not stable between runs, so every cross-experiment
> comparison in the paper had been joined on the wrong key.
>
> Fixing it meant re-running every analysis that reads a lipid, and everything
> downstream of one. Two conclusions reversed; most numbers moved a little;
> several became *stronger*, and one new result (the ether lipids of the plasma comparison) only became visible
> once the lipidomes were matched properly.
>
> - [What was wrong, with the evidence and the full before/after table](docs/corrections/2026-12-21_duplicate_lipid_features.md)
> - [Why the branch diverged, and how to check it without reading 333 commits](docs/handoffs/2026-12-23_why_this_branch_diverged.md)
> - The new rules: [Workflow 49, deduplication within an experiment](docs/workflow_plans/49_lipid_feature_dedup.md) · [Workflow 50, matching between experiments](docs/workflow_plans/50_lipid_crosswalk.md)
>
> The data are untouched: peak detection, identification, normalisation and the
> facility's names are the same files as before.

## Current analysis

**The expanded-marker zonation analysis approved on 16 November 2026 is the default.** Its verified outputs are in the [manuscript-organized Results tree](results/README.md). Current FCG, gonadectomy and standard/Western-diet pseudobulk inputs are distributed under `data/RNA/pseudobulk_csv/` as numbered CSV parts, each strictly under 50 MB. Seurat/RNA RDS objects stay local and are excluded from Git. See [the CSV input guide](docs/PSEUDOBULK_CSV_INPUTS.md) and [the public input manifest](docs/provenance/current_input_manifest.csv).

Start with:

- The [manuscript to workflow index](results/current_panels.md) links the six Results sections, every panel and supplementary table to the relevant code and saved files.
- The [script directory guide](scripts/README.md) lists maintained analysis entry points, helper code and retired sources.
- [Pipeline and dependency map](PIPELINE.md): execution order, current outputs and optional branches.
- [Complete workflow reference](docs/WORKFLOW_REFERENCE.md): each workflow’s inputs, producers, modes, outputs and restoration requirements.
- [Current results](results/README.md): figure-panel and table locations.
- [Result lookup guide](docs/AGENT_GUIDE.md): concise query map.
- [Provenance and archive map](docs/REPOSITORY_ORGANIZATION.md): original paths, archive locations, hashes and restoration.
- [GitHub commit guide](docs/GITHUB_COMMIT_GUIDE.md): what is included, what is external and the pre-commit check.
- [Push handoffs](docs/handoffs/README.md): one dated note per push listing every change since the previous push.
- [Corrections log](docs/corrections/README.md): one dated note for each mistake found in code, saved results or panels, with the fixing commit.
- [Parallel manuscript results replay](docs/MANUSCRIPT_RESULTS_REPLAY.md): subsection layout, handoffs and comparison procedure.

The executable release registry is [scripts/config/analysis_release.json](scripts/config/analysis_release.json). Current scientific outputs and historical reference inputs are different entries; they must not be substituted for one another.

## Reproduce the current zonation and diet analysis

Run commands from the repository root in an R environment with the required packages installed.

```sh
# FCG zonation, gene–lipid networks and Figure 5 panels
Rscript scripts/workflows/05_zonation_analysis.R --output=results/runs/fcg_zonation
Rscript scripts/workflows/07_validation_experiments.R --output=results/runs/fcg_zonation

# Paired sham/gonadectomy zonation
Rscript scripts/workflows/05_zonation_analysis.R --cohort=gdx --output=results/runs/gdx_zonation
```

Workflow 05 reads the supplied expanded-marker profiles directly. Workflow 07 uses
the checkpoint and networks from the FCG run, together with the saved knockdown
effects. Use `--parent=PATH` to use an FCG checkpoint from a different output root.

For standalone diet analysis, Workflow 14 reads the expanded-marker diet profiles
and supplies the model cache to Workflows 15 and 16. The 6B–D renderer uses the full
Workflow 16 edge ledger for the separate network reference. The manuscript
6E renderer plots correlations by diet from the two shipped source tables. See the [command sequence](PIPELINE.md#standalone-diet-execution).

Workflow 17 is an optional batch entry that runs these branches together with
release QA and diet panel exports. Scientific reruns use the shipped derived
prerequisites. The optional retrospective audit uses the November manuscript and additional local references.
See the [Workflow 17 plan](docs/workflow_plans/17_expanded_marker_zonation_update.md).

## Main study pipeline

| Branch | Entry | Main results |
| --- | --- | --- |
| Input preparation and QC | `01_data_preparation_qc.R` | `data/`, `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/qc/` |
| Cell-type RNA differential analysis and validations | `02_fcg_pseudobulk_analysis.R` | `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/` |
| Lipid differential analysis | `03_fcg_lipidomic_analysis.R` | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/` |
| MOFA integration and global networks | `04_mofa_integration.R` | `results/current/03_gonadal_sex_biased_regulatory_circuitry/mofa/` |
| FCG and paired gonadectomy zonation | `05_zonation_analysis.R` (FCG default, `--cohort=gdx` for gonadectomy) | Sections 04–05 under `results/current/` |
| Lipid structural analysis | `06_structural_analysis.R` | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/structural_model/` |
| Experimental validation | `07_validation_experiments.R` (zonal default, `--global-only` for the independent fit) | `results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/`, current release `fcg07/` |
| Lipid variance | `08_variance_analysis.R` | `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/variance_analysis/` |
| In-vivo Cyp2c38 validation | `11_cyp2c38_in_vivo_validation.R` | `results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/` |
| Standalone diet figures | Workflow 14 `--models-only` → 15 `--models-only` → 16 | Section 06 under `results/current/` |
| FCG gonad × chromosome | [Workflow 18](docs/workflow_plans/18_fcg_gonad_chromosome.md) | Figures S1H and S4A and Table S4 in a fresh run |
| Factor 1 MOON manuscript replay | [Saved expanded TF-to-lipid fits](docs/workflow_plans/moon_factor1_manuscript_panels.md) | Figures S12A and S12B and Table S17 in a fresh run |
| Nucleus QC, follow-up cohorts, local assays and published lipidomics | [Workflow 19](docs/workflow_plans/19_manuscript_cohort_panels.md) | FCG zonation, GDX replacement, CF453 QC, P14, human snRNA-seq and assay panels, plus S2A, 1J–L, S2F and Tables S3a–b from the published lipidomes |

Entries are under `scripts/workflows/`. The [workflow plans](docs/workflow_plans/) describe inputs, contrasts, units, outputs and limitations. Raw sci-RNA-seq preprocessing (00) needs external inputs; Xenium (10) downloads its six input files from BioImage Archive S-BIAD3448. Workflow04 requires MOFA2 and supports `--reuse-models-only` to require the retained model set before any writes. Its default mode can train when caches are missing. Workflows01–04,06 and08 have fixed output paths. Use the parallel replay to run them in a fresh destination. The committed whole-cell CSVs allow downstream analyses to start at 02. Workflow01 re-export requires the local whole-cell FCG/GDX pseudobulks.

## Figures and interpretation

The saved-panel renderer reproduces the indexed layouts from the released data and model results. For Figure 6, index 6B–D under `6BE_revised` and 6E under `6BE_manuscript`. Both renderers export source CSVs and input hashes. [Manuscript index](results/current_panels.md) · [Plot-only replay](PIPELINE.md#revised-manuscript-panel-replay)

The [current figure panels](results/figure_panels/README.md) are grouped by figure and available as PDF for manual assembly. The [refresh procedure](PIPELINE.md#refresh-the-current-figure-panels-and-catalog) updates these files and the local catalog of panels, source data and remaining gaps. Use `--promote-only` to update selected artwork while retaining other reviewed files.

Workflow 19 has been run on all five cohort handoffs from 4 December. Its FCG
outputs include Figure 5A, Figures S13B, S13A and S14A, Table S22 and the
executed marker ledger. The [pipeline](PIPELINE.md#consolidated-manuscript-replay-index)
shows how to index the revised panels, supplementary tables and source data
across the Figure 6 replay, saved panels, factorial fits, MOON and the cohorts.

Workflow 19's local assay replay links the original RNA-seq, sorted-cell
lipidomics and KO proteomics data to the canon panels and supplementary
tables. [Local assay replay](PIPELINE.md#local-assay-panel-replay)

The December phenotype, siRNA and sorting replays produce Figures S11D,
S10D and S16D and the current Table S19. Figure 5B, the whole-section RNA FISH
zonation of sham-operated and gonadectomised livers, is produced by
[Workflow 23](docs/workflow_plans/23_gdx_rna_fish_zonation.md). The MALDI-MSI
panels (Figure 5H–J, S15 and S16A–C) and Table S26 are produced by
[Workflow 24](docs/workflow_plans/24_maldi_msi.md). The enzyme-knockdown lipidomics
(Figure S8C and the knockdown component of Table S15) is
[Workflow 07](docs/workflow_plans/07_validation_experiments.md#enzyme-knockdown-lipidomics-figure-s8c)
`--enzyme-kd-only`; the lipid-treatment lipidomics (Table S31) is
[Workflow 07](docs/workflow_plans/07_validation_experiments.md#lipid-treatment-lipidomics-table-s31)
`--lipid-treatment-only`. The reviewer-letter reanalysis of public GH/STAT5
perturbations (Stat5a/b knockout, GH pulse, STAT5ca) is
[Workflow 25](docs/workflow_plans/25_gh_stat5_public_reanalysis.md); its GEO inputs are
fetched with `--fetch` and are not shipped. The chain-length enzyme panel
(Figure 3B–C and the panel part of Table S15) is
[Workflow 26](docs/workflow_plans/26_enzyme_panel.md), on counts-only cell-type exports. Workflow 07 supplies the knockdown component of Table S15 for S8C.
The gonadectomy reversal of the hepatocyte programme (85.0% of genes, GO modules,
TF activity) is [Workflow 27](docs/workflow_plans/27_gonadectomy_reversal.md).
The sex-label permutation behind the empirical FDR of the 173 sex-polarised zonation
genes is [Workflow 28](docs/workflow_plans/28_zonation_sex_permutation.md).
The Figure 5A composition rescored without sex-biased zonation markers is
[Workflow 29](docs/workflow_plans/29_zonation_sex_neutral_markers.md).
[Supplementary table files](docs/SUPPLEMENTARY_TABLE_FILES.md) lists the tracked file
for each supplementary table.
[Replay commands and sources](PIPELINE.md#december-phenotype-sirna-and-sorting-replays)

The diet cohort is analysed independently of the younger original cohort. Gene–lipid associations and illustrative gain/loss networks remain exploratory: no tested correlation passes the declared BH family, and all 108 class bootstrap intervals include zero. The current panel source tables document the thresholds and the estimates.

## Optional analyses and historical references

[COSMOS/MOON and PKN analyses](docs/CAUSAL_ANALYSIS_MAP.md) are retained as an active, separate extension, including their frozen reference dependencies. They are not quick tests. Their pinned model-fitting environment is separate from the R environment used for the zonation update.

Earlier cross-cohort analyses (12/13) retain their original two-marker compartment definition and frozen references. They are not rebased to the expanded-marker inputs. Their saved results, previous Figure 6 versions, old model generations, exploratory outputs and refactoring records are under [miscellaneous/](miscellaneous/README.md). Archived source and provenance remain discoverable; large historical payloads are excluded from ordinary Git commits and can be located by their recorded path and SHA256.

The [historical human bulk-liver workflow](docs/workflow_plans/09_human_analysis.md) is archived. [Workflow 19](docs/workflow_plans/19_manuscript_cohort_panels.md#human-liver-snrna-seq) links the revised human single-nucleus comparisons to their GEO donor metadata, donor-zone handoff and mouse references.

## GitHub preparation

```sh
python3 scripts/maintenance/build_workflow_documentation.py --check
python3 scripts/maintenance/verify_repository_organization.py
python3 scripts/maintenance/audit_github_readiness.py --strict
```

The check inventories the files Git would include, oversized files, local metadata and data/provenance availability. It does not stage, commit or push. See [the commit guide](docs/GITHUB_COMMIT_GUIDE.md) for large-data restoration and review steps. This repository already contains substantial scientific data; generated caches, duplicated bundles, bulk old results, local settings and private manuscript files are excluded.

## Contributing and reuse

Frame each change around its manuscript section, panel, table or workflow
support role. Rebuild the shared index after source edits and use the
Manuscript index check to verify the snapshot, workflow links and canon.
Preserve frozen scientific artifacts and use the release resolver for
relocated sources. [Agent guidance](AGENTS.md) · [Manuscript index check](docs/GITHUB_COMMIT_GUIDE.md#manuscript-index-check)

Licensed under [LICENSE](LICENSE).
