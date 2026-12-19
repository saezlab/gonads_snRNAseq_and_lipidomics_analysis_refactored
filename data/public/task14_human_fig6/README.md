# Public data slice for revision control Task 14 (Workflow 47)

Minimal derived slice of two public datasets, so that nothing quotable in
`results/revision_controls/task14_human_fig6/` depends on a file outside this
repository. Built by `scripts/workflows/47_human_fig6_support.R --stage=slice`
from downloads that are **not** copied here. Every file is a CSV (plain or
gzipped), none is an RDS and none exceeds 50,000,000 bytes.

## GSE202379 — human liver single-nucleus RNA-seq across the NAFLD spectrum

Gribben et al., *Nature* 2024 (PMID 38778114). GEO series GSE202379. The slice is
derived from the deposited all-cells Seurat object
(`GSE202379_SeuratObject_AllCells.rds.gz`, sha256
`227d5d12cf411359f4e590396ef314ad656e39854dad1acd4fd9c58c90bd4592`) and the
series matrix (sha256
`2994ba6b7cddad4b5f44626fbc3e12f495d6c617db7b70a72770a75e49f060cc`). The GEO
file is double gzipped; the outer layer must be removed on disk before
`readRDS`.

| File | Content |
| --- | --- |
| `gse202379_hepatocyte_pseudobulk_counts.csv.gz` | 31,257 genes x 59 samples. Summed raw RNA counts over the nuclei the authors labelled `Hepatocytes` in `cell.annotation`. |
| `gse202379_samples.csv` | 59 samples: patient, disease status, liver lobe, SAF score, steatosis / ballooning / inflammation grades, sex, age, BMI, ethnic group, and nucleus counts. Taken from the object's own metadata. |
| `gse202379_nuclei_per_sample_celltype.csv` | nuclei per sample and cell type, all 10 annotated types. |
| `gse202379_geo_series_metadata.csv` | the same attributes as published in the GEO series matrix, parsed by key rather than by row position (two samples lack a liver-lobe field, which shifts the columns). Used only to cross-check the object; the two agree for all 59 samples with no disagreement. |

## ST000915 — human liver lipidomics across the NAFLD spectrum

Metabolomics Workbench study ST000915, project PR000633, DOI
10.21228/M8V961, LIPID MAPS (Fahy). Six analyses AN001485–AN001490, fetched as
mwTab text. The Workbench REST API returned empty bodies throughout, so the
files came from `data/study_textformat_view.php` with an explicit `ANALYSIS_ID`.

| File | Content |
| --- | --- |
| `st000915_lipid_matrix.csv` | 542 named species x 88 samples, with the source analysis, the reported units (`pmol/mg`, except AN001486 in `nmol/mg`) and the harmonised mouse lipid class. Missing values are left missing. |
| `st000915_samples.csv` | 88 samples: diagnosis (Normal 31, Steatosis 17, NASH 20, Cirrhosis 20), sex, BMI, ethnicity, age, AST, ALT. Per-sample sex is published in the mwTab `SUBJECT_SAMPLE_FACTORS` `GENDER` field and is used as published; nothing is imputed. |

Class harmonisation follows `scripts/core/lipid_classes.R` and the fixed rules in
`docs/workflow_plans/47_human_fig6_support.md` section 3.4: notably GlcCer and
GalCer are dropped as isomer-resolved duplicates of HexCer, and the eicosanoids,
dolichols, 1-deoxyceramides and free sphingoid bases are dropped because they
have no counterpart class in the mouse lipidome.

Cite both accessions when any of this is quoted.
