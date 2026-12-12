# Published data sets used by the comparison analyses

Third-party inputs of the published-lipidome, AR/ERα binding and ERα-knockout
comparisons. Imported on 12 December 2026 from the local
`fcgl_paper/figure_source_data/published/` and `figure_source_data/GSE36514/`;
each folder keeps its original `PROVENANCE.md` (source URL, download date,
SHA-256 of the downloaded file). Per-file origin and hashes of the copies are in
[`docs/provenance/offrepo_data_import_20261212.csv`](../../docs/provenance/offrepo_data_import_20261212.csv).

| Folder | Source | Licence | Content here | Used for |
| --- | --- | --- | --- | --- |
| `beyene_2020/` | Beyene et al. 2020, PLOS Biology | CC BY 4.0 | S30 data CSV as published; S24, S25, S34, S35, S37 workbooks converted cell by cell to CSV (one file per sheet, no header row added) | Figures 1J–L, S3A; Table S3b |
| `surma_2021/` | Surma et al. 2021, Scientific Reports | CC BY 4.0 | ESM1–4 workbooks converted cell by cell to CSV (one file per sheet) | Figure S2C; Table S3a |
| `soares_2017/` | Soares et al. 2017, NMR Biomedicine | publisher copyright | only the digitised Figure 5 values made here (`derived/`) and the record of how they were made; the article PDF and its text are not redistributed | Figure S2C; Table S3a |
| `E-MTAB-805/` | Li et al. 2012, ArrayExpress E-MTAB-805 | public archive | IDF, SDRF and the AR and ERα peak files | Figure S7E; Table S7 |
| `annotation/` | GENCODE vM23; UCSC liftOver | public | `gencode_vM23_genes_mm10.tsv.gz` (gene table derived from the GTF) and the mm9→mm10 chain | Figure S7E; Table S7 |
| `GSE36514/` | Matic et al. 2013, GEO GSE36514 | public archive | series matrix and GPL11533 annotation | ERα knockout reanalysis (Discussion) |

The GENCODE vM23 GTF itself (28 MB) is not copied; its URL and SHA-256 are in
`annotation/PROVENANCE.md`. The figure scripts read the original workbooks;
the CSV conversions here hold the same cell values for inspection.
