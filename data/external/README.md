# External data sets used by the comparison analyses

Every input the analyses read that was produced outside this study, one folder
per source: first author and year where the source is a journal supplementary
file, the accession where it is an archive deposit, and the resource's own name
where it is a reference database. Each folder keeps its own `PROVENANCE.md` or
`README.md` (source, download date, SHA-256 of the downloaded file).

Nothing here is raw third-party bulk: each folder holds the published tables, or
the minimal derived slice of them, that the analyses actually read, so that no
number in the manuscript rests on a file outside the repository. Large payloads
(the GENCODE GTF, the GEO matrices, the multiome h5 files) stay out.

Where each copy came from is recorded per file:
[`docs/provenance/offrepo_data_import_20261212.csv`](../../docs/provenance/offrepo_data_import_20261212.csv)
for the December 2026 import from the local `fcgl_paper/figure_source_data/`
tree, [`source_data_import_20261225.csv`](../../docs/provenance/source_data_import_20261225.csv),
[`ncb_liver_multiome_import_20261221.csv`](../../docs/provenance/ncb_liver_multiome_import_20261221.csv)
and [`jaspar_core_vertebrates_import_20261223.csv`](../../docs/provenance/jaspar_core_vertebrates_import_20261223.csv)
for the later downloads, and the workflow's own `input_inventory.csv` for the
slices a revision-control workflow writes itself.

`public_downloads.csv` lists the files that are downloaded, with address, size and SHA-256:

```sh
python3 scripts/maintenance/fetch_public_inputs.py --list
python3 scripts/maintenance/fetch_public_inputs.py --set=rampersaud_2023 --output=FOLDER
```

| Set | Reader |
| --- | --- |
| `rampersaud_2023` | `Rscript scripts/workflows/46_waxman_dhs_sex_chromatin.R --downloads=FOLDER` |
| `GSE328206` | `scripts/reports/ncb_young_multiome_crossval.R FOLDER OUTPUT`, `ncb_multiome_atac_sex_contrast.R FOLDER OUTPUT` and `ncb_tf_activity_sex_concordance.R OUTPUT FOLDER` |
| `GSE210077` | [Workflow 00e](../../docs/workflow_plans/00e_human_snrnaseq_preprocessing.md) |
| `GSE202379` | `Rscript scripts/workflows/47_human_fig6_support.R --stage=prepare --snrna-dir=FOLDER`, then `--stage=slice` |

| Folder | Source | Licence | Content here | Used for |
| --- | --- | --- | --- | --- |
| `beyene_2020/` | Beyene et al. 2020, PLOS Biology | CC BY 4.0 | S30 data CSV as published; S24, S25, S34, S35, S37 workbooks converted cell by cell to CSV (one file per sheet, no header row added) | Figures 1J–K, S3A; Table S3b |
| `surma_2021/` | Surma et al. 2021, Scientific Reports | CC BY 4.0 | ESM1–4 workbooks converted cell by cell to CSV (one file per sheet) | Figure S2B; Table S3a |
| `soares_2017/` | Soares et al. 2017, NMR Biomedicine | publisher copyright | only the digitised Figure 5 values made here (`derived/`) and the record of how they were made; the article PDF and its text are not redistributed | Figure S2B; Table S3a |
| `E-MTAB-805/` | Li et al. 2012, ArrayExpress E-MTAB-805 | public archive | IDF, SDRF and the AR and ERα peak files | Figure S6E; Table S7 |
| `annotation/` | GENCODE vM23; UCSC liftOver | public | `gencode_vM23_genes_mm10.tsv.gz` (gene table derived from the GTF) and the mm9→mm10 chain | Figure S6E; Table S7 |
| `GSE36514/` | Matic et al. 2013, GEO GSE36514 | public archive | series matrix and GPL11533 annotation | ERα knockout reanalysis (Discussion) |
| `ben_moshe_2019/` | Ben-Moshe et al. 2019, Nature Metabolism | publisher copyright | Supplementary Table 2 reformatted to CSV: CPM for FACS-sorted hepatocytes from 5 male mice across 8 zonal gates | Figure S21C |
| `rampersaud_2023/` | Rampersaud et al. 2023, eLife 12:RP91367 | CC BY 4.0 | 34-column gzipped slice of Supplementary File 1A, the 70,211-DHS reference set, plus the three flags Workflow 46 derives | Table S32; sex-biased liver chromatin control (reviewer letter) |
| `GSE202379/` | Gribben et al. 2024, Nature; GEO GSE202379 | public archive | hepatocyte pseudobulk counts, sample and nucleus tables derived from the deposited Seurat object, and the parsed series matrix | human MASLD comparison (reviewer letter) |
| `ST000915/` | Metabolomics Workbench ST000915 (PR000633, LIPID MAPS) | public archive | 542 named lipid species x 88 samples harmonised to the mouse lipid classes, and the sample table | human MASLD comparison (reviewer letter) |
| `GSE210077/` | Rahman et al., GEO GSE210077 | public archive | derived per-nucleus, per-donor and per-zone tables of the human liver snRNA-seq, computed by Workflow 00e | Figures 2I–K, S8, S9; Table S14 |
| `sarker_2026/` | Sarker et al. 2026, Nature Cell Biology; GEO GSE328206 | CC BY 4.0 | hepatocyte eRegulon triplets from Supplementary Table 5, and the SHA-256 of the eight young-animal multiome h5 files | transcription-factor layer external validation |
| `fang_2026/` | Fang et al. 2026, Cell; GTEx (eGTEx) liver proteome | open access | the liver protein matrix as published (8,675 proteins, 130 donors) and a donor table with sex, age decade, Hardy scale and ischaemic time | Figure 3H |
| `jaspar/` | JASPAR 2024 CORE vertebrates, non-redundant (Rauluseviciute et al. 2024) | CC BY-NC-SA 4.0 | 879 position frequency matrices, gzipped | motif-containing peak sets for the TF activity validation |

The GENCODE vM23 GTF itself (28 MB) is not copied; its URL and SHA-256 are in
`annotation/PROVENANCE.md`. The figure scripts read the original workbooks;
the CSV conversions here hold the same cell values for inspection.
