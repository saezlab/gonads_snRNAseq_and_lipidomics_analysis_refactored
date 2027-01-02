# E-MTAB-805: mouse liver ERalpha and AR ChIP-seq (Li et al. 2012)

Citation: Li Z, Tuteja G, Schug J, Kaestner KH. Foxa1 and Foxa2 are essential for
sexual dimorphism in liver cancer. Cell 2012;148(1-2):72-83. doi:10.1016/j.cell.2011.11.026
(PMID 22265403, PMC3266536).
This is the ChIP-seq data set that Zheng D et al. 2018, Mol Cell Endocrinol 471:33-41
(doi:10.1016/j.mce.2017.05.025, PMC5702598, Methods 2.3) used for their liver ERalpha / AR
target genes. Zheng et al. did not publish their target gene lists as files.

Accession: ArrayExpress / BioStudies E-MTAB-805 (ENA ERP001029). Not in GEO.
Base URL: https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/805/E-MTAB-805/Files/
Downloaded: 2026-11-22 (curl, generic User-Agent).

| file | sample (SDRF) | sha256 |
|---|---|---|
| E-MTAB-805.idf.txt | protocols (ELAND alignment; GLITR peak calling vs input) | 828d7149b985d8466756004cd54a5858ff1538ef53e2394b4f1bb937bd923801 |
| E-MTAB-805.sdrf.txt | sample/file mapping | b978b7ac9f96c07a68ed956ffd9d739f97eb162cb3c2e1b02b9090b14fcc0bf0 |
| kkzl_183_1_rd_v_pool_p5_glitr.gz | FER: ERalpha ChIP, untreated female liver, Foxa1/2 lox/lox (no Cre), GLITR FDR 0.5%; 31,497 peaks | 34cb4133cbd46a3a8bb27e1d6f47ed911c16ad269a244541f43a7dfc4df6d50d |
| kkzl_183_3_rd_v_pool_1_glitr.gz | MAR: AR ChIP, untreated male liver, Foxa1/2 lox/lox (no Cre), GLITR FDR 1%; 8,234 peaks | d9d463132adb64e43945643baea9eaffb17b3e3c37fbc127671e71405dd0ce37 |

Used: the two peak files (BED, 1 track line, chr/start/end/name/score/strand).
Not downloaded: DEN-treated and Foxa1/2-mutant ERalpha/AR peak files and Foxa1/2 peaks.

Genome build: mm9 (NCBI37). Not stated in the files; inferred from coordinates: peaks
reach chr1:196,864,969 and chr13:120,548,273, beyond the mm10 chromosome ends
(195,471,971 and 120,421,639) but within mm9. Lifted to mm10 in figure_s3.R (S3E) with
../annotation/mm9ToMm10.over.chain.gz (AR 8,165 / ERalpha 31,285 peaks lifted).
