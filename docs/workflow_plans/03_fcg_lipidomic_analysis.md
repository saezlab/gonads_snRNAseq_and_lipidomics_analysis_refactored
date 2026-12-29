# Workflow 03: FCG Lipidomic Analysis

**Script:** `scripts/workflows/03_fcg_lipidomic_analysis.R`  
**Lines:** ~953  
**Purpose:** Run lipid differential abundance across FCG contrasts, optional GDX lipid validation, lipid-class enrichment, LINEX2 network extraction, and structural bubble plots.

## Current execution contract (audited 18 November 2026)

The December presentation reads the saved lipid effects, class order and
gonadectomy concordance. Figure 1B and S1A reproduce the centred PCA on the
matched mouse roster. See the [saved-panel replay](saved_manuscript_panels.md).

[Workflow 18](18_fcg_gonad_chromosome.md) fits the formal gonad × chromosome
test for Figure S1H and Table S4 on the same log2 lipid matrix and mouse
roster. The [Factor 1 replay](moon_factor1_manuscript_panels.md) reads the
shipped Table S1 gonadal t-statistic to colour the lipid nodes in Figure S12A.

[Workflow 19's GDX mode](19_manuscript_cohort_panels.md#gdx-hormone-replacement)
uses the released vehicle-only table as a cross-check on the merged eight-arm
lipid input for Figure S5D and Table S10.

[Workflow 19's assay mode](19_manuscript_cohort_panels.md#local-assay-replay)
reads this workflow's saved Testes vs Ovaries effects for Figure S1G. The
male-versus-female comparison in the sorted cohort uses one pooled
negative-ion lipid profile per mouse. Its fit is the sorted component of Table S3.

Workflow 19 checks its feature-level Testes minus Ovaries fit against this
workflow's released effects before refitting the 43 shared mice at
sum-composition resolution. The
[mouse liver replay](19_manuscript_cohort_panels.md#published-mouse-liver-lipid-comparison)
matches the FCG fits to Soares and Surma for S2A and Table S3a. The
[plasma replay](19_manuscript_cohort_panels.md#published-human-plasma-lipid-comparison)
matches FCG to Beyene for Figures 1J–L, S2B–D and Table S3b.

Both `source()` and `Rscript` execute the complete body. There is no CLI parser,
validate-only, source guard or output-root option; named outputs under
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/` can be overwritten. Use an isolated checkout/copy for a fresh
reproduction. The script uses literal/default loader paths, not `DATASETS` routing.

The main branch needs the supplied cleaned lipid CSV, overview workbook and main
RNA metadata roster, but no Workflow02 result. It explicitly intersects lipid
samples with the RNA mouse roster before fitting. The supplied roster retains43
FCG mice; Workflow 08 also uses the 43 (since 9 December 2026). The five WT males
are used only for Figure S1F. Treat regenerated tables as authoritative if inputs change.

The optional GDX lipid branch reads `../misc/data/metabolomics/lipidomics_gdxhr.csv`
directly; it does not need Workflow01's GDX RNA CSVs or Workflow02 GDX results.
LINEX2 adjacency and supplied bubble-plot CSVs are separate curated resources.
Outputs supply lipid DE/enrichment to05 and lipid DE to06. Public-clone execution
requires these files and the R packages, without any source RNA/Seurat object.

## Source Dependencies

```r
source("scripts/support_functions.R")
source("scripts/core/data_loading.R")
source("scripts/core/differential_analysis.R")
source("scripts/core/enrichment_analysis.R")
source("scripts/config/contrasts.R")
source("scripts/config/plotting_themes.R")
source("scripts/visualization/volcano_plots.R")
source("scripts/visualization/dimred_plots.R")
source("scripts/visualization/heatmaps.R")
```

## Section Breakdown

| # | Section | Lines (approx) | Description |
|---|---------|----------------|-------------|
| 1 | Load and Prepare Data | 77-114 | Load log2 lipidomics and metadata, then filter lipidomics to RNA-shared samples using `meta_data_df.csv`. |
| 2 | PCA Visualization | 116-151 | Lipid PCA colored by gonad/allosome. |
| 3 | FCG Differential Analysis | 154-235 | Six FCG contrasts on lipids. |
| 3.5 | GDX Lipid Differential Analysis | 238-356 | Optional GDX lipidomic validation from `lipidomics_gdxhr.csv`. |
| 4 | Volcano Plots | 358-410 | Volcano plots for lipid contrasts. |
| 4.5 | FCG-GDX Correlation | 412-505 | Optional correlation between FCG and GDX lipid t-values. |
| 5 | Lipid Class Enrichment | 507-568 | Build t-stat matrix and run class enrichment with `minsize = 5`. |
| 6 | Enrichment Plot | 570-678 | Jitter/crossbar lipid-class plot for the gonadal contrast. |
| 7 | LINEX2 Network | 681-778 | Convert LINEX2 adjacency to edge list and save significant-lipid subnetwork. |
| 7.5 | Bubble Plots | 781-864 | Plot chain length (C) vs DB for every CSV in `../misc/data/metabolomics/for_bubbles/`. |
| 8 | Summary Statistics | 867-953 | Print key lipidomic findings and output list. |

## Input Files

- `../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`
- `data/Suppl_Table_1_OverviewData.xlsx` via `load_metadata()`
- `data/RNA/meta_data_df.csv` - Used to keep lipid samples shared with RNA.
- `../misc/data/metabolomics/lipidomics_gdxhr.csv` - Optional GDX lipid validation input.
- `support/linex2_adjacency_matrix_OT.csv`
- `../misc/data/metabolomics/for_bubbles/*.csv`

## Output Files

The manuscript PCA exports include `pca/pca_lipidomic_gonadal_type.pdf` and
`pca/pca_lipidomic_chromosomal_sex.pdf`. The gonadectomy branch also exports
`fcg_gdx_correlation_by_sex.pdf`, `fcg_gdx_correlation_source.csv` and
`fcg_gdx_correlation_statistics.csv` under `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/`. Both Pearson
tests use an exact lipid-ID join and finite t statistics. The source records
the matched species separately for each sex.

- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gdxhr_t_table.csv`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gdxhr_ttop_list.RData`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/volcanos/*.pdf`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/pca/*.pdf`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/fcg_gdx_correlation.pdf`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_scores.RData`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_plot.pdf`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/network/significant_lipids_network_SIF.csv`
- `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/network/significant_lipids_network_ATT.csv`

## Key Variables

| Variable | Type | Description |
|----------|------|-------------|
| `lipidomic` | data.frame | Log2 lipid abundance matrix, filtered to RNA-shared samples |
| `metadata_lipid` | data.frame | Metadata for lipidomic samples retained in the analysis |
| `ttop_full_list` | list | Nested lipid limma result list by contrast |
| `tval_matrix` | matrix | Lipid t-statistic matrix used for enrichment |
| `lipid_class_results` | data.frame | decoupleR lipid-class enrichment scores |
| `lipid_enrichment_gonade` | data.frame | Gonadal enrichment scores used for plotting |

## Coherence Assessment

**Status: GOOD.** The workflow is linear after optional GDX input checks. It feeds workflow 05 with lipid DE/enrichment outputs and workflow 06 with `ttop_full_list.RData`.

## Key Constants and Caveats

- Lipid class enrichment uses `minsize = 5`.
- The enrichment plot marks classes with `abs(enrichment) > 1.8`.
- The loader reads the deduplicated lipid matrix (`../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`), then the entry filters samples to the RNA-shared cohort; use generated results for feature counts.
- The final printed counts are computed from the fit: 648 of 1,069 lipids are gonad-dependent at FDR < 0.05 and none is chromosome-dependent (since the 22 December 2026 deduplication; 744 of 1,254 before). The 773 of 1,254 in the frozen `gonade_type_ttop.csv` is an older fit, not this one before deduplication: it is the PKN feature universe and never a count (see the availability note in `docs/workflow_dependencies.json`).

## Contrasts and Table S1

The six FCG contrasts and their signs are as in
[Workflow 02](02_fcg_pseudobulk_analysis.md#contrasts): each is the first named
group minus the rest. The step after the differential analysis writes Table S1
(`supplementary_tables/TableS1_FCG_lipids_as_run.csv`), the moderated t of every
lipid in every contrast, one `<contrast>_tval` column each.

## Notes for Context Restoration

1. WF03's `ttop_full_list.RData` is nested (`contrast -> comparison`) and is handled tolerantly in workflow 05.
2. LINEX2 outputs are in `results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/network/`; older root-level network CSVs may exist but are not written by the current script.
3. Bubble plots use `../misc/data/metabolomics/for_bubbles/`, while workflow 06 parses lipid names directly from limma results.

## Lipid class harmonisation (18 December 2026)

One function, `harmonised_lipid_class()` in `scripts/core/lipid_classes.R`, now assigns the lipid class in every lipidomics
intake (FCG, WD, CF453, Cyp2c38 KO, enzyme knockdown and lipid treatment). The FCG lipidome of Figures 1-5 is the reference
vocabulary. Later facility exports annotate FAHFA, TG estolides and SM_3O, which the FCG export does not. No species is dropped:
FAHFA species are counted as FA, TG estolides as TG and SM_3O as SM, and CoQ8, CoQ9 and CoQ10 form one class, CoQ. Class-level
displays show a class only when it has at least five species in the cohort (`lipid_class_min_species`, the Workflow 03
enrichment threshold). This replaces the earlier display rule that put FAHFA in the place of LPG.

`run_lipid_class_enrichment()` now uses it by default. In FCG this only merges CoQ8 and CoQ9 (one species each, below the minimum size), so the saved enrichment is unchanged and was not rerun.
