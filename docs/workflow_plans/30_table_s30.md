# Workflow 30 · Table S30: cohorts, datasets and panels; panel → dataset, strain, platform and sample number

The manuscript's Table S30 has two reader-facing parts. Part (a) lists every
cohort of the study, the datasets generated from it and the panels drawn from
each dataset. Part (b) maps every main and supplementary panel to its dataset,
platform, strain and sample number. Run
[Workflow 30](../../scripts/workflows/30_table_s30.py) from the repository root:

```sh
python3 -I scripts/workflows/30_table_s30.py --output=results/runs/workflow30_table_s30
```

It uses the Python standard library only and finishes in seconds. It reads no
RDS or h5ad object. The promoted copy is in
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/`.

## Outputs

| File | Part | Content |
| --- | --- | --- |
| `TableS30_cohort_dataset_panels.csv` | a | One row per dataset (45), grouped by the cohort it came from (27): origin, cohort with its internal identifier, strain or source, design and groups, animals or donors, dataset, samples in the dataset, main-figure panels, supplementary-figure panels |
| `TableS30.csv` | b | One row per panel (170) and per supplementary table (S1–S33): figure, panel, what is shown, dataset, strain, platform, unit of n, n per group, total n, exclusions, source workflow and files (from `docs/manuscript_index.json`), confidence, the n the legend states, and the counting evidence |
| `TableS30_inputs.csv` | c | Every file read, with its SHA-256 |
| `TableS30_cohorts.csv` | not submitted | The counting evidence: one row per comparison key (47) with the fields of part (b), the file the count came from, and the cohort and dataset of part (a) the key belongs to |
| `TableS30_discrepancies.csv` | not submitted | Legend or Methods statements set against the data, with a severity |

A panel that combines datasets (for example FCG × knockdown) joins them with
` | ` (descriptions) and ` || ` (counts) in part (b). Its confidence is the
weakest of the datasets it joins.

The order of the parts is the order of the files in the Table S30 row of
[`docs/SUPPLEMENTARY_TABLE_FILES.md`](../SUPPLEMENTARY_TABLE_FILES.md), which the
submission export reads. `TableS30_cohorts.csv` is not a part of the submitted
table: every fact in it is repeated in part (b) for each panel and table that uses
it (all 47 keys are used). It is tracked as the evidence behind both parts.

## Part (a): cohort → dataset → panels

A **cohort** is one group of animals. In vitro it is the hepatocyte preparation of
one experiment, pooled from two mice. For published data it is one study. A
**dataset** is one assay run on a cohort. A cohort may carry several datasets; a
dataset has exactly one cohort.

The script holds four curated maps and derives the panel lists from them and from
the panel list of part (b), so the two parts cannot disagree:

- `COHORT`: origin, name, strain or source, design and groups, animals. Counts are
  taken from the rosters the script already reads; the strain is the one part (b)
  gives.
- `DATASET`: its cohort, the assay, and the samples in it, counted from the
  dataset's own sample sheet.
- `KEY_DS`: the dataset or datasets each of the 47 comparison keys draws on.
- `PICK`: for a key that covers several datasets, which panels use which. This is
  where a combined key such as `SORT` (lipidomics, metabolomics and RNA-seq of one
  sort) or `KD_ALL` (five siRNA rounds) is resolved panel by panel.

Panel lists are written in figure order with the letters of one figure run
together, `1A–K; 4A–C, G, H`. A panel that combines datasets is listed under each.
The design schematics (1A, 1I, 2A, 2E, 2H, 4D, 4I, 5F and 7A) are
listed under the datasets they depict. Supplementary tables are not listed in part
(a); part (b) has a row for each.

### What the one-dataset-one-cohort rule was checked against

It holds for every dataset of this study, on the rosters and sample sheets:

| Cohort | Roster | Datasets and what was compared |
| --- | --- | --- |
| FCG (csb126, sequencing names sx42), 48 mice | `data/Suppl_Table_1_OverviewData.xlsx` | Lipidomics: the 48 samples of `fcg_liver_csb126_samples.csv` are the roster. sci-RNA-seq: the 48 libraries of `data/cohorts/fcg/sci_metadata.csv` are the roster; the 43 analysed mice are the roster without the five wild-type males |
| csb177, 44 mice | `gdx_hormone_roster_44mice_pump_status.csv` | Lipidomics: the 44 samples of `gdx_hormone_csb177_samples.csv` are the roster. sci-RNA-seq: the 44 names of `data/cohorts/gdx/sci_metadata.csv` are the roster; 22 vehicle mice and 38 mice with a pump are analysed, 41 in all. RNA FISH: 17 sections, all of roster mice |
| csb327, 32 mice | `cyp2c38ko_liver_samples.csv` | Lipidomics sample sheet, DIA proteomics pairing manifest and the 32 batch-1 organ records name the same 32 mice; the 12 RNA FISH sections are 12 of them |
| CF453, 28 mice | Workflow 14 `metadata.csv` | Lipidomics sample sheet, hepatocyte profiles and `Mouse_phenotypes.csv` name the same 28 mice; the 8 mice whose nuclei were sorted are 8 of its standard-diet mice |
| TFN29, 10 mice | the lipidomics sample sheet | Lipidomics, metabolomics and RNA-seq carry the same 20 fractions, a pericentral-enriched and a periportal-enriched one of each mouse |

The other cohorts carry one dataset each (P14, XO and XX, Xenium, wild-type
proteomics, *Pnpla3*), or two acquisitions on the same tissue microarray (MALDI
Experiment 4: imaging on six cores, MS/MS on two of them).

Judgements, none of which breaks the rule:

- **The five wild-type males in the FCG batch.** They were collected, measured
  and sequenced with the 43 FCG mice, under the same identifiers (csb126, sx42),
  so they are part of the FCG cohort and not a cohort of their own. They are used
  in Figure S1F only; their nuclei are not analysed.
- **Two notebook animal lists behind the *Pnpla3* lipidomics.** The 21 mice come
  from entries CSB245 (9 mice) and CSB256 (12 mice), with five birth dates between
  5 November and 24 December 2024, measured in one batch. They are entered as one
  cohort: one colony, one design, one run. This is the nearest thing to a dataset
  drawn from two groups of animals.
- **Wild-type mice behind Xenium, MALDI Experiments 2 and 4, TMT proteomics and
  the sorted hepatocytes.** They are five separate cohorts here (10, 2, 6, 12 and
  10 mice). No file gives animal identifiers that would link them, and no record
  says an animal was used twice.
- **`MALDI24` and `KD_ALL` are comparisons, not datasets.** Figure S15C matches
  ions between the two MALDI experiments, and Figures S10B and S17E put all siRNA
  rounds side by side. Each sits under every dataset it uses.
- **Each in vitro experiment has its own preparation.** The six experiments
  (2025-03-19, 2025-03-25, 2025-04-23, CSB334, CSB335, CSB336) are six cohort
  rows. CSB334 has a record of its own, one preparation pooled from two female
  mice (`../misc/data/metabolomics/enzyme_kd_csb334_exp2_20261111/README.md`). For the 2025-04-23 round
  and CSB335 the same is stated in this script and in the legends of Figures 4E,
  3F and 5E. For the two March rounds and CSB336 the repository has no statement
  of their own; the entry rests on the Methods, which say it of every experiment.
  CSB334 and CSB335 were sequenced in one run (`coldata_JC_20261024.csv`); whether
  they shared an isolation is not recorded.
- **Published data.** One row per study. `PUBMOUSE` is two studies (Soares et
  al. 2017; Surma et al. 2021) and `GHPUB` three (Hao and Waxman 2021, Figures
  S6A–B; Connerney et al. 2017, S6C; Lau-Corona et al. 2022, S6D).
- **Figure S10B.** It shows knockdown efficiency for all five siRNA rounds and a
  lipid score for the three rounds of 2025. For CSB334 and CSB336 it only points
  to the panels that show their lipids, so it is not listed under those two
  lipidomics datasets.

### What the repository does not record

Left empty or unstated in part (a), not filled in:

- Age of the csb177, XO/XX, MALDI and TFN29 mice. The Methods give them (surgery
  at 6 weeks and collection 4 weeks later; 10 weeks; 12 weeks for the wild-type
  groups), but no tracked record does, and the TFN29 README asks for a record
  before its 12 weeks is repeated in Table S30. Part (a) gives an age only where
  part (b) already does.
- A cohort identifier for the XO and XX females; the row names the sample prefix.
- Which two cores of MALDI Experiment 4 carried the MS/MS.
- The number of animals behind the published ChIP-seq, *Stat5a/b* knockout and
  GH-pulse libraries.
- The RNA-seq pipeline of the two March 2025 siRNA rounds.

## Where each count comes from

| Dataset | Counted from |
| --- | --- |
| FCG lipidomics and sci-RNA-seq (43 mice) | `data/Suppl_Table_1_OverviewData.xlsx` ∩ `../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` ∩ `data/RNA/meta_data_df.csv` |
| FCG zonal pseudobulks | `data/RNA/zonation/current/fcg/meta_data_df_zonation.csv` |
| Gonadectomy vehicle arms; hormone replacement (38 of 44) | `../misc/data/metabolomics/lipidomics_gdxhr.csv`, `data/RNA/meta_data_df_gdxhr.csv`, `data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv` |
| Gonadectomy RNA FISH (17 sections); *Cyp2c38* hetKO RNA FISH (12 sections) | Workflow 23 `segment_per_slide.csv` of each cohort |
| Hormone replacement profiles of Figures 6G and S5E (38 mice) | `data/RNA/cell_type_counts/gdx_hormone_{zonation,cell_types}/profiles.csv` |
| P14 (6 mice) | `data/cohorts/p14/sex_assignment.csv` |
| XO and XX (24 mice) | class row of `data/metabolomics/xx_vs_xo_20260619/*/Normalized_TIC/Normalized-TIC_curated.txt` (both ion modes must agree) |
| Sorted hepatocytes (10 mice) | Workflow 19 `FigureS16E_sorted_lipid_zonation_stats.csv` |
| Xenium (10 cores) | Workflow 10 `xenium/checks/sex_by_core_xist.csv` |
| MALDI experiment 4 (Fig 5F–J, S15A–D, S16C, S16F; 3 mice per sex, 497 ions) | `data/maldi_msi/expt4/samples.csv`, Workflow 24 `Figure4H_points.csv` |
| MALDI experiment 2 (S15C, S16A–B; 1 mouse per sex, 373 ions) | `data/maldi_msi/expt2/sections.csv` and the 373-ion export |
| WT proteomics (12) | `data/proteomics/wt_liver_proteomics.csv` |
| *Cyp2c38* hetKO omics (32) and phenotyping (the same 32, of 53 organ records) | the protein–lipid pairing manifest; `data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv`; `data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv` |
| siRNA rounds; CSB334 enzyme knockdown; CSB335 lipid treatment | Table S19; `../misc/data/metabolomics/lipidomics_20250423transfections.csv`; `../misc/data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv`; `../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv` |
| Western diet CF453 (28) | Workflow 14 `cf453_models/tables/metadata.csv` |
| Sorted 2n and 4n nuclei (8 of the CF453 standard-diet mice, Figure S14D) | `data/cohorts/ploidy_sorted/sex_assignment.csv`; Workflow 29 `zonation_nuclear_ploidy/tables/nuclear_ploidy_per_mouse.csv` |
| Human snRNA-seq (35 donors) | `data/external/GSE210077/human_rahman_fitted_donors.csv`, `support/human_gse210077_donors.csv` |
| *Pnpla3* hetKO lipidomics (21) | `../misc/data/metabolomics/pnpla3ko_liver_20250424/raw/samples.csv`; ages from the laboratory notebook (below) |
| Published data (plasma, mouse lipidomes, ChIP-seq, Ben-Moshe, GH/STAT5) | legend, Methods or workflow plan; n not re-derived |
| Enzyme counts in the descriptions of Figures 3A and S7A | rows of Workflow 26 `enzyme_panel/source_data/enzyme_sex_bias_by_group.csv` and `enzyme_gonadectomy_reversal.csv` |
| Part (a): samples of each lipidomics dataset | `../misc/data/metabolomics/manifest.csv` and each experiment's `<experiment>_samples.csv` (Workflow 49) |
| Part (a): sci-RNA-seq libraries of the FCG and csb177 cohorts | `data/cohorts/fcg/sci_metadata.csv`, `data/cohorts/gdx/sci_metadata.csv` |
| Part (a): sorted-hepatocyte fractions (20 per assay) | the lipidomics sample sheet, the header of the negative-mode metabolomics export and the header of `data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv` |
| Part (a): CF453 phenotyping (28 mice, one liver weight missing) | `data/cohorts/cf453/Mouse_phenotypes.csv` |
| Part (a): in vitro arms and libraries | `data/RNA/primary_hepatocytes/<round>transfections/metadata.csv`, `data/RNA/primary_hepatocytes/salmon/coldata_JC_*.csv` and the lipidomics sample sheets |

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
- `unknown`: no source gives the n (no row at present). The ChIP-seq libraries of S4B are `from-repo-doc`; the number of mice behind them is not in the deposit.

## Checks

The run stops if an input is missing, if its panel list differs from the
figure letters in `docs/manuscript_index.json`, or if its table count differs
from the index. For part (a) it also stops if

- a comparison key has no dataset, or a dataset is named by no key;
- a dataset names an unknown cohort, or a cohort has no dataset;
- a panel sits under no dataset, or a dataset has no panel;
- `PICK` places a panel that does not use the key, or misses one that does;
- a lipidomics experiment of `../misc/data/metabolomics/manifest.csv` is neither a dataset
  nor named as unused (`b6_38wk_liver_csb343`, in no panel or table);
- an animal on a dataset's sample sheet is not on its cohort's roster, or an
  identifier is on two rosters;
- the strain of a comparison differs from the strain of its cohort;
- the arms of an in vitro experiment differ from the ones its row names.

`tests/test_supplementary_table_copies.py` holds the promoted copies of parts (a)
and (b) to the panel letters of the index between runs. `--manuscript=TXT` prints whether each quoted legend phrase in
`TableS30_discrepancies.csv` occurs in a plain-text manuscript export. The
manuscript is not part of the repository, so nothing from it is written.

## Caveats

- Xenium: the unit is the TMA core, one core per mouse (laboratory notebook entry CSB199). Tests are cell-level.
- Fig 5I–J show one Experiment 4 core per sex; the Experiment 2 sections are shown whole in S16A–B.
- Knockdown and lipid-treatment n are wells from one hepatocyte preparation pooled from two mice, so they are technical replicates. Part (a) gives each experiment its own preparation.
- The gonadectomy vehicle arms keep the vehicle mice without a pump, which the hormone-replacement analysis excludes (see the discrepancies file).
