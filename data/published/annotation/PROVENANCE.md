# Annotation files for Fig. S3E (AR / ERalpha binding)

Downloaded 2026-11-22 (curl, generic User-Agent).

| file | source URL | sha256 |
|---|---|---|
| gencode.vM23.annotation.gtf.gz | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M23/gencode.vM23.annotation.gtf.gz (GENCODE M23 = Ensembl 98, GRCm38/mm10, comprehensive, CHR) | a484dedf40b633adeac71a0f4c92d29395e83259a7e9def8883d58884fc015ab |
| mm9ToMm10.over.chain.gz | https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/mm9ToMm10.over.chain.gz (UCSC liftOver chain) | 3368aa2ad89cfdb2c4afa3ef7e8fda9eaa15a385ae92b0516a9f6d60f40aeafc |

Derived (made by /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/scripts/figures/figure_s3.R, section S3E, only when absent):
gencode_vM23_genes_mm10.tsv.gz (sha256 290a43baa35d958d254f6bdc633b2ffe898809ac3a95077b8f64234dfcc59730):
all `gene` records of the GTF (rtracklayer::import(feature.type = "gene"); 55,335 genes,
all gene types) with columns gene_id, gene_name, gene_type, chr, start, end (1-based), strand.
