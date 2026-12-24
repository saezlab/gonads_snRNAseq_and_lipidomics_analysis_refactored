# Workflow 30 · Table S30: panel → dataset, strain, platform and sample number

The manuscript's Table S30 maps every main and supplementary panel to its
dataset, platform, strain and sample number. Run
[Workflow 30](../../scripts/workflows/30_table_s30.py) from the repository root:

```sh
python3 -I scripts/workflows/30_table_s30.py --output=results/runs/workflow30_table_s30
```

It uses the Python standard library only and finishes in seconds. It reads no
RDS or h5ad object. The promoted copy is in
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/`.

## Outputs

| File | Content |
| --- | --- |
| `TableS30.csv` | One row per panel (155) and per supplementary table (S1–S32): figure, panel, what is shown, dataset, strain, platform, unit of n, n per group, total n, exclusions, source workflow and files (from `docs/manuscript_index.json`), confidence, the n the legend states, and the counting evidence |
| `TableS30_cohorts.csv` | One row per dataset, with the same fields and the file the count came from |
| `TableS30_discrepancies.csv` | Legend or Methods statements set against the data, with a severity |
| `TableS30_inputs.csv` | Every file read, with its SHA-256 |

A panel that combines datasets (for example FCG × knockdown) joins them with
` | ` (descriptions) and ` || ` (counts). Its confidence is the weakest of the
datasets it joins.

## Where each count comes from

| Dataset | Counted from |
| --- | --- |
| FCG lipidomics and sci-RNA-seq (43 mice) | `data/Suppl_Table_1_OverviewData.xlsx` ∩ `data/metabolomics/Lipid_data_file_JPC_cleaned.csv` ∩ `data/RNA/meta_data_df.csv` |
| FCG zonal pseudobulks | `data/RNA/zonation/current/fcg/meta_data_df_zonation.csv` |
| Gonadectomy vehicle arms; hormone replacement (38 of 44) | `data/metabolomics/lipidomics_gdxhr.csv`, `data/RNA/meta_data_df_gdxhr.csv`, `data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv` |
| Gonadectomy RNA FISH (17 sections); *Cyp2c38* hetKO RNA FISH (12 sections) | Workflow 23 `segment_per_slide.csv` of each cohort |
| Hormone replacement profiles of Figures 5G, 5H and S8E (38 mice) | `data/RNA/cell_type_counts/gdx_hormone_{zonation,cell_types}/profiles.csv` |
| P14 (6 mice) | `data/cohorts/p14/sex_assignment.csv` |
| XO and XX (24 mice) | class row of `data/lipidomics_xo/*/Normalized_TIC/Normalized-TIC_curated.txt` (both ion modes must agree) |
| Sorted hepatocytes (10 mice) | Workflow 19 `FigureS22D_sorted_lipid_zonation_stats.csv` |
| Xenium (10 cores) | Workflow 10 `xenium/checks/sex_by_core_xist.csv` |
| MALDI experiment 4 (Fig 4H, S22B, S23E; 3 mice per sex, 497 ions) | `data/maldi_msi/expt4/samples.csv`, Workflow 24 `Figure4H_points.csv` |
| MALDI experiment 2 (Fig 4I–J, S22A, S23A, S23C–D; 1 mouse per sex, 373 ions) | `data/maldi_msi/expt2/sections.csv` and the 373-ion export |
| WT proteomics (12) | `data/proteomics/metadata.csv` |
| *Cyp2c38* hetKO omics (32) and phenotyping (53) | the protein–lipid pairing manifest; `data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv` |
| siRNA rounds; CSB334 enzyme knockdown; CSB335 lipid treatment | Table S19; `data/metabolomics/lipidomics_20250423transfections.csv`; `data/metabolomics/enzyme_knockdown/samples.csv`; `data/metabolomics/lipid_treatment/samples.csv` |
| Western diet CF453 (28) | Workflow 14 `cf453_models/tables/metadata.csv` |
| Human snRNA-seq (35 donors) | `data/human_gse210077/human_rahman_fitted_donors.csv`, `support/human_gse210077_donors.csv` |
| Published data (plasma, mouse lipidomes, ChIP-seq, Ben-Moshe, GH/STAT5) | legend, Methods or workflow plan; n not re-derived |

Strains follow Methods. Where Methods still carries a placeholder (XO cohort,
P14 source), the strain column is XYZ.

## Confidence values

- `verified-from-data`: counted from the roster or data file the panel uses.
- `from-legend-only`: no tracked file gives the n; taken from the legend or Methods (published human plasma data).
- `from-repo-doc`: stated in a workflow plan but not counted (published mouse lipidomes, Ben-Moshe reference, GH/STAT5 studies).
- `unknown`: no source gives the n (ChIP-seq peak sets in S6C).

## Checks

The run stops if an input is missing, if its panel list differs from the
figure letters in `docs/manuscript_index.json`, or if its table count differs
from the index. `--manuscript=TXT` prints whether each quoted legend phrase in
`TableS30_discrepancies.csv` occurs in a plain-text manuscript export. The
manuscript is not part of the repository, so nothing from it is written.

## Caveats

- Xenium: the unit is the TMA core, one core per mouse (laboratory notebook entry CSB199). Tests are cell-level.
- Fig 4I–J are crops of the Experiment 2 sections, unchanged since the first submission apart from the lipid names; S23C–D show the whole sections.
- Knockdown and lipid-treatment n are wells from one hepatocyte preparation pooled from two mice, so they are technical replicates.
- The gonadectomy vehicle arms keep the vehicle mice without a pump, which the hormone-replacement analysis excludes (see the discrepancies file).
