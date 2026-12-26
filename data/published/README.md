# Published data sets used by the comparison analyses

Every third-party input the analyses read, one folder per source: first author and
year where the source is a journal supplementary file, the accession where it is
an archive deposit. Each folder keeps its own `PROVENANCE.md` or `README.md`
(source, download date, SHA-256 of the downloaded file).

The first six folders below were imported on 12 December 2026 from the local
`fcgl_paper/figure_source_data/published/` and `figure_source_data/GSE36514/`;
per-file origin and hashes of those copies are in
[`docs/provenance/offrepo_data_import_20261212.csv`](../../docs/provenance/offrepo_data_import_20261212.csv).
The last three are minimal slices written by the revision-control workflows
themselves, each from an untrusted download directory that is not copied here;
their source hashes are in the workflow's own `input_inventory.csv`.

| Folder | Source | Licence | Content here | Used for |
| --- | --- | --- | --- | --- |
| `beyene_2020/` | Beyene et al. 2020, PLOS Biology | CC BY 4.0 | S30 data CSV as published; S24, S25, S34, S35, S37 workbooks converted cell by cell to CSV (one file per sheet, no header row added) | Figures 1J–K, S3A; Table S3b |
| `surma_2021/` | Surma et al. 2021, Scientific Reports | CC BY 4.0 | ESM1–4 workbooks converted cell by cell to CSV (one file per sheet) | Figure S2C; Table S3a |
| `soares_2017/` | Soares et al. 2017, NMR Biomedicine | publisher copyright | only the digitised Figure 5 values made here (`derived/`) and the record of how they were made; the article PDF and its text are not redistributed | Figure S2C; Table S3a |
| `E-MTAB-805/` | Li et al. 2012, ArrayExpress E-MTAB-805 | public archive | IDF, SDRF and the AR and ERα peak files | Figure S6E; Table S7 |
| `annotation/` | GENCODE vM23; UCSC liftOver | public | `gencode_vM23_genes_mm10.tsv.gz` (gene table derived from the GTF) and the mm9→mm10 chain | Figure S6E; Table S7 |
| `GSE36514/` | Matic et al. 2013, GEO GSE36514 | public archive | series matrix and GPL11533 annotation | ERα knockout reanalysis (Discussion) |
| `ben_moshe_2019/` | Ben-Moshe et al. 2019, Nature Metabolism | publisher copyright | Supplementary Table 2 reformatted to CSV: CPM for FACS-sorted hepatocytes from 5 male mice across 8 zonal gates | Figure S21C |
| `rampersaud_2023/` | Rampersaud et al. 2023, eLife 12:RP91367 | CC BY 4.0 | 34-column gzipped slice of Supplementary File 1A, the 70,211-DHS reference set, plus the three flags Workflow 46 derives | Table S32; sex-biased liver chromatin control (reviewer letter) |
| `GSE202379/` | Gribben et al. 2024, Nature; GEO GSE202379 | public archive | hepatocyte pseudobulk counts, sample and nucleus tables derived from the deposited Seurat object, and the parsed series matrix | human MASLD comparison (reviewer letter) |
| `ST000915/` | Metabolomics Workbench ST000915 (PR000633, LIPID MAPS) | public archive | 542 named lipid species x 88 samples harmonised to the mouse lipid classes, and the sample table | human MASLD comparison (reviewer letter) |

The GENCODE vM23 GTF itself (28 MB) is not copied; its URL and SHA-256 are in
`annotation/PROVENANCE.md`. The figure scripts read the original workbooks;
the CSV conversions here hold the same cell values for inspection.
