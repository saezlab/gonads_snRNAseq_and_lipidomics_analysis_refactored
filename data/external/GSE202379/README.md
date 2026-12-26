# GSE202379 — human liver single-nucleus RNA-seq across the NAFLD spectrum

Gribben et al., *Nature* 2024 (PMID 38778114). GEO series GSE202379.

Minimal derived slice, so that nothing quotable in
`results/revision_controls/task14_human_fig6/` depends on a file outside this
repository. Built by `scripts/workflows/47_human_fig6_support.R --stage=slice`
from downloads that are **not** copied here. Every file is a CSV (plain or
gzipped), none is an RDS and none exceeds 50,000,000 bytes.

The slice is derived from the deposited all-cells Seurat object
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

The human liver lipidomes these data are compared with are a separate study,
in [`../ST000915/`](../ST000915/). Cite both accessions when any of the
comparison is quoted.
