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
| `TableS30.csv` | One row per panel (176) and per supplementary table (S1–S33): figure, panel, what is shown, dataset, strain, platform, unit of n, n per group, total n, exclusions, source workflow and files (from `docs/manuscript_index.json`), confidence, the n the legend states, and the counting evidence |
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
| Sorted 2n and 4n nuclei (8 of the CF453 standard-diet mice, Figure S19E) | `data/cohorts/ploidy_sorted/sex_assignment.csv`; Workflow 29 `zonation_nuclear_ploidy/tables/nuclear_ploidy_per_mouse.csv` |
| Human snRNA-seq (35 donors) | `data/human_gse210077/human_rahman_fitted_donors.csv`, `support/human_gse210077_donors.csv` |
| *Pnpla3* hetKO lipidomics (21) | `data/metabolomics/pnpla3ko/samples.csv`; ages from the laboratory notebook (below) |
| Published data (plasma, mouse lipidomes, ChIP-seq, Ben-Moshe, GH/STAT5) | legend, Methods or workflow plan; n not re-derived |

Strains follow Methods; no strain is XYZ. The *Pnpla3* strain and zygosity are
James's statement of 24 December 2026.

### Facts taken from records outside the repository

**Ages of the *Pnpla3* mice.** The facility's delivery gives none. The laboratory
notebook gives birth and collection dates for all 21 (CSB245, organ-collection
sheet; CSB256, animal list), and CSB263 lists the same 21 dates of death. CSB245
calls its nine mice "9 wks", but its own dates make them exactly 10 weeks.

| Mouse labels | Born | Collected | Age (days) | Entry |
| --- | --- | --- | --- | --- |
| 4, 5, 6, 9, 11 | 5 Nov 2024 | 14 Jan 2025 | 70 | CSB245 |
| 13, 14, 15, 16 | 15 Nov 2024 | 24 Jan 2025 | 70 | CSB245 |
| 17, 18, 19, 20, 21, 22 | 29 Nov 2024 | 7 Feb 2025 | 70 | CSB256 |
| 26 | 8 Dec 2024 | 17 Feb 2025 | 71 | CSB256 |
| 27, 28, 29, 31, 34 | 24 Dec 2024 | 10 Mar 2025 | 76 | CSB256 |

Diet and body weight are in none of these records.

***Cyp2c38* hetKO organ records.** The CSB327 sample sheet gives weights and time
of death per mouse. It shows that organ row 4, labelled 19, is label 20, and it
gives the sample key's genotype for labels 23, 24 and 27.

**GH pulse.** GEO series GSE93381 and GSE93379 state "8 Individual RNA samples were
pooled to make 2 biological replicates per condition". They do not say whether that
is eight per condition or per replicate, so the table repeats the wording.

## Confidence values

- `verified-from-data`: counted from the roster or data file the panel uses.
- `from-legend-only`: no tracked file gives the n; taken from the legend or Methods (published human plasma data).
- `from-repo-doc`: stated in a workflow plan but not counted (published mouse lipidomes, Ben-Moshe reference, GH/STAT5 studies).
- `unknown`: no source gives the n (no row at present). The ChIP-seq libraries of S6C are `from-repo-doc`; the number of mice behind them is not in the deposit.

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
