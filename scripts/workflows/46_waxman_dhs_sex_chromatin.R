#!/usr/bin/env Rscript
# Revision control, Task 11 (Workflow 46): are our gonadal-sex-biased hepatocyte
# genes, and our sex-polarised zonation genes, associated with sex-biased,
# GH-responsive liver chromatin?
#
# Published resource: Rampersaud et al., eLife 2023;12:e91367 (Waxman lab),
# "Plasma growth hormone pulses induce male-biased pulsatile chromatin opening
# and epigenetic regulation in adult mouse liver". Standard reference set of
# 70,211 mouse liver DNase hypersensitive sites (DHS) with sex specificity,
# GH-pulse (STAT5-high/low) dynamic-vs-static class, STAT5 ChIP-seq binding,
# hypophysectomy and GH-injection responses, and RiPPM-normalised DNase-seq read
# counts per condition (Supplementary File 1A). Plus GSE130912 B6/CAST liver
# DNase-seq merged peak sets.
#
# Run from the repository root:
#   Rscript scripts/workflows/46_waxman_dhs_sex_chromatin.R \
#     [--output=results/revision_controls/task11_waxman_dhs] \
#     [--supptable=results/current/02_.../gh_stat5_public_reanalysis/tables] \
#     [--public=data/published/rampersaud_2023] \
#     [--downloads=~/public_data_downloads/task11_waxman_dhs] \
#     [--stage=all|inventory] [--flank=10000]
#
# PRESPECIFIED PLAN: docs/workflow_plans/46_waxman_dhs_sex_chromatin.md.
# The inventory and the genome-build determination (stage "inventory") were run
# first, as the plan requires; the plan and its decision rule were then written
# in full before any estimand below was computed or printed, and no threshold was
# revised afterwards.
#
# ONE FIXED ANNOTATION RULE, taken unchanged from Figure S7E (AR / ERalpha
# binding), so that the GH/STAT5 chromatin result is directly comparable with the
# steroid-receptor cistrome result the reviewer is pressing on:
#   a gene carries a site if any peak overlaps its GENCODE vM23 locus
#   (gene start-end over all loci with that gene_name) extended by 10 kb on both
#   sides. Peaks are lifted mm9 -> mm10 with the tracked UCSC chain.
#
# NOTHING outside the repository is read except the untrusted download directory,
# whose files are passed as paths and only ever parsed as data.

suppressWarnings(suppressMessages({
  library(GenomicRanges)
  library(rtracklayer)
}))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
OUT_DEFAULT <- "results/revision_controls/task11_waxman_dhs"
OUT <- opt("output", OUT_DEFAULT)
# With another --output, the public slice and the Table S32 sheets go below it too, so that a trial
# run leaves the tracked files alone. --public and --supptable still override.
beside <- function(default, name) if (sub("/+$", "", OUT) == OUT_DEFAULT) default else file.path(OUT, name)
PUB <- opt("public", beside("data/published/rampersaud_2023", "public"))
DL <- path.expand(opt("downloads", "~/public_data_downloads/task11_waxman_dhs"))
STAGE <- opt("stage", "all")
# The two supplementary-table sheets this workflow contributes to Table S32, which
# already holds the GH/STAT5 public reanalysis (Workflow 25). Written from the same
# objects as enrichment_tests.csv and gene_level_table.csv in the same run, so the
# published table and the control directory cannot drift apart.
SUPP <- opt("supptable", beside("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/tables", "supplementary_tables"))
FLANK <- as.integer(opt("flank", "10000"))   # identical to Figure S7E
SEED <- as.integer(opt("seed", "20261219"))
MAX_PUBLIC_BYTES <- 50000000L

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(PUB, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

cat(sprintf("Workflow 46 | Task 11 | stage %s | flank %d bp | seed %d\n\n", STAGE, FLANK, SEED))

w <- function(d, name) utils::write.csv(d, file.path(OUT, name), row.names = FALSE)
rd <- function(p) utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)

# =========================================================== 1. INPUT INVENTORY
inventory <- list()
need <- function(path, role, source) {
  if (!file.exists(path)) stop("Missing required input: ", path)
  inventory[[length(inventory) + 1L]] <<- data.frame(
    file = path, source = source, role = role,
    bytes = file.info(path)$size,
    sha256 = digest::digest(path, file = TRUE, algo = "sha256"),
    stringsAsFactors = FALSE)
  path
}

## -- our side, tracked repository files only
P_S7 <- "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/TableS7_AR_ERa_binding_overlap.csv"
P_S13ALL <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_all_gene_t_statistics.csv"
P_S13SEL <- "results/current/05_sex_polarised_zonation_gene_lipid_interactions/supplementary_tables/TableS13_selected_zonation_genes.csv"
P_PANEL <- "data/RNA/enzyme_panel/enzyme_panel_97_list.csv"
P_GENES <- "data/published/annotation/gencode_vM23_genes_mm10.tsv.gz"
P_CHAIN <- "data/published/annotation/mm9ToMm10.over.chain.gz"

need(P_S7, "gene universe (20,123 hepatocyte pseudobulk genes), gonadal-sex limma t and FDR, the GENCODE match flag, and the tracked AR / ERalpha site flags used for the head-to-head", "repository (tracked)")
need(P_S13ALL, "all-gene zonation t statistics: portal_vs_Central, testes_vs_ova and the zone-by-sex contrasts", "repository (tracked)")
need(P_S13SEL, "the 173 published sex-polarised zonation genes and their four categories", "repository (tracked)")
need(P_PANEL, "a priori 97-enzyme lipid-metabolic panel (secondary, reported without a decision rule)", "repository (tracked)")
need(P_GENES, "GENCODE vM23 (GRCm38/mm10) gene loci: the gene windows", "repository (tracked)")
need(P_CHAIN, "UCSC mm9 -> mm10 liftOver chain", "repository (tracked)")

## -- the download directory (untrusted data; parsed, never executed)
P_SUPP <- file.path(DL, sprintf("elife-91367-supp%d-v1.xlsx", 1:10))
SUPP_ROLE <- c(
  "USED. Sheet 1A, the standard reference set of 70,211 liver DHS: mm9 coordinates, sex specificity, GH-pulse dynamic/static class, STAT5 binding, DHS class, target gene, hypophysectomy and GH-injection responses, and RiPPM-normalised read counts per condition. This is the only eLife table the analysis reads.",
  "NOT USED. Sex-biased gene lists from whole-liver RNA-seq; a transcriptome-to-transcriptome comparison, not the chromatin question asked. The per-DHS target-gene sex bias is already carried in sheet 1A (column AF).",
  "NOT USED. Per-DHS raw signal across all datasets; sheet 1A carries the normalised per-condition counts this analysis needs.",
  "NOT USED. Summary table.",
  "NOT USED. The differential-DHS calls (STAT5 high vs low, hypox, GH time course) whose categorical summary is columns AI-AM and H of sheet 1A.",
  "NOT USED. Summary table.",
  "NOT USED. Enrichment of DHS for other TF binding and histone marks; a different mechanism question.",
  "NOT USED. FoxA1/FoxA2 ChIP-seq; a different mechanism question.",
  "NOT USED. Gene <-> DHS mappings for the four dynamic/static DHS sets, derived from sheet 1A columns I and X. This analysis assigns DHS to genes with its own fixed rule instead.",
  "NOT USED. The four dynamic/static DHS sets themselves, identical to the sheet 1A column I classes.")
for (i in 1:10) need(P_SUPP[i], SUPP_ROLE[i], "eLife 91367 supplementary file (download)")

P_BED <- file.path(DL, sprintf("GSE130912_%s_%s_DNaseI_merged_peaks.bed.gz",
                               rep(c("Female", "Male"), each = 2), c("B6", "CAST")))
for (p in P_BED) need(p, "USED (strain check only). Merged liver DNase-seq peaks for that sex and strain; our Western-diet cohort is a M. m. castaneus x C57BL/6J F1.", "GSE130912 (download)")

P_X5 <- file.path(DL, c("GSE131848_01_Male_STAT5_High_DHS.xlsx", "GSE131848_02_Male_STAT5_Low_DHS.xlsx",
                        "GSE131852_01_Female_Control_DHS.xlsx", "GSE131852_02_Male_Hypox_DHS.xlsx",
                        "GSE131852_03_Female_Hypox_DHS.xlsx", "GSE131852_04_Male_Hypox_GH_30min_DHS.xlsx",
                        "GSE131852_05_Male_Hypox_GH_90min_DHS.xlsx", "GSE131852_06_Male_Hypox_GH_240min_DHS.xlsx"))
for (p in P_X5) need(p, "NOT USED. Per-sample GEO DHS tables for the same conditions; their pooled, RiPPM-normalised values are columns BF-BN of sheet 1A, which the analysis uses instead so that every condition comes from one consistently processed table.", "GEO series (download)")

inv <- do.call(rbind, inventory)
w(inv, "input_inventory.csv")
cat(sprintf("Inventory: %d files, %.1f MB total; %d used, %d inventoried but not used.\n",
            nrow(inv), sum(inv$bytes) / 1e6,
            sum(!grepl("^NOT USED", inv$role)), sum(grepl("^NOT USED", inv$role))))

# ----------------------------------------------- the statistics ledger
stats_rows <- list()
record <- function(part, quantity, estimate, ci_low = NA_real_, ci_high = NA_real_,
                   interval = NA_character_, p = NA_real_, n = NA_real_, note = NA_character_) {
  stats_rows[[length(stats_rows) + 1L]] <<- data.frame(
    part = part, quantity = quantity, estimate = as.numeric(estimate),
    ci_low = as.numeric(ci_low), ci_high = as.numeric(ci_high),
    interval = as.character(interval), p = as.numeric(p), n = as.numeric(n),
    note = as.character(note), stringsAsFactors = FALSE)
  invisible(NULL)
}

# ========================================== 2. READ THE DHS REFERENCE (sheet 1A)
SHEET_1A <- "1A_70,211 Reference set DHS"
cat("\nReading eLife Supplementary File 1A (70,211 DHS x 55 columns)...\n")
t0 <- Sys.time()
raw1a <- as.data.frame(readxl::read_excel(P_SUPP[1], sheet = SHEET_1A, skip = 4,
                                          col_names = TRUE, .name_repair = "minimal",
                                          guess_max = 100000))
cat(sprintf("  read in %.0f s; %d rows x %d columns\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), nrow(raw1a), ncol(raw1a)))
stopifnot(nrow(raw1a) == 70211L, ncol(raw1a) == 55L)

# columns are taken by position, with the header text asserted so a re-release of
# the file cannot silently shift a column underneath the analysis
col_at <- function(i, pattern) {
  if (!grepl(pattern, names(raw1a)[i], ignore.case = TRUE))
    stop(sprintf("Supplementary File 1A column %d is '%s', expected to match '%s'",
                 i, substr(names(raw1a)[i], 1, 60), pattern))
  raw1a[[i]]
}
dhs <- data.frame(
  dhs_id      = as.integer(col_at(1, "^Merged DHS site number$")),
  chr         = as.character(col_at(2, "^chr$")),
  start       = as.integer(col_at(3, "^start$")),
  end         = as.integer(col_at(4, "^end$")),
  width_given = as.integer(col_at(5, "^DHS site length$")),
  sex_spec    = as.character(col_at(6, "^Sex specificity$")),
  stat5_dhs   = as.character(col_at(8, "STAT5 high/low livers")),
  gh_class    = as.character(col_at(9, "Response to endogenous GH pulses")),
  stat5_flag  = as.character(col_at(10, "^STAT5 TFBS Flag$")),
  stat5_sex   = as.character(col_at(11, "^Overlap STAT5 TFBS$")),
  dhs_class   = as.character(col_at(19, "^DHS Class$")),
  tss_chr     = as.character(col_at(20, "^chrom TSS$")),
  tss_start   = suppressWarnings(as.numeric(col_at(21, "^chromStart TSS$"))),
  tss_end     = suppressWarnings(as.numeric(col_at(22, "^chromEnd TSS$"))),
  tss_strand  = as.character(col_at(23, "^strand TSS$")),
  target_gene = as.character(col_at(24, "^Gene Symbol$")),
  tss_dist    = suppressWarnings(as.numeric(col_at(26, "Distance to TSS"))),
  gene_sexbias = as.character(col_at(32, "^Gene Sex Bias$")),
  mhx_vs_m    = as.character(col_at(35, "^MHx vs Male Control$")),
  fhx_vs_f    = as.character(col_at(36, "^FHx vs Female Control$")),
  gh30        = as.character(col_at(37, "GH 30min vs MHx")),
  gh90        = as.character(col_at(38, "GH 90min vs MHx")),
  gh240       = as.character(col_at(39, "GH 240min vs MHx")),
  c_male_hi   = suppressWarnings(as.numeric(col_at(46, "^Male STAT5 Hi$"))),
  c_male_lo   = suppressWarnings(as.numeric(col_at(47, "^Male STAT5 Lo$"))),
  c_male_hx   = suppressWarnings(as.numeric(col_at(49, "^Male Hypox$"))),
  c_female    = suppressWarnings(as.numeric(col_at(50, "^Female Control$"))),
  c_female_hx = suppressWarnings(as.numeric(col_at(51, "^Female Hypox$"))),
  c_gh30      = suppressWarnings(as.numeric(col_at(52, "^Male Hypox GH 30min$"))),
  c_gh90      = suppressWarnings(as.numeric(col_at(53, "^Male Hypox GH 90min$"))),
  c_gh240     = suppressWarnings(as.numeric(col_at(54, "^Male Hypox GH 240min$"))),
  stringsAsFactors = FALSE)
rm(raw1a); invisible(gc(FALSE))

# coordinates are 1-based inclusive: end - start + 1 reproduces the stated length
stopifnot(all(dhs$end - dhs$start + 1L == dhs$width_given))
cat("  coordinates verified 1-based inclusive (end - start + 1 == stated DHS length for all 70,211)\n")

dhs$sex <- ifelse(grepl("^Male", dhs$sex_spec), "male",
           ifelse(grepl("^Female", dhs$sex_spec), "female", "sex_indep"))
dhs$robust <- grepl("\\(robust\\)", dhs$sex_spec)
dhs$dynamic <- grepl("_dynamic", dhs$gh_class)
dhs$stat5_bound <- dhs$stat5_flag == "STAT5_bound"
dhs$hypox_resp_m <- dhs$mhx_vs_m %in% c("dDHS_open", "dDHS_close")
dhs$hypox_resp_f <- dhs$fhx_vs_f %in% c("dDHS_open", "dDHS_close")
dhs$gh_inj_resp <- dhs$gh30 %in% c("dDHS_open", "dDHS_close") |
                   dhs$gh90 %in% c("dDHS_open", "dDHS_close") |
                   dhs$gh240 %in% c("dDHS_open", "dDHS_close")

cat(sprintf("  DHS: %d male-biased (%d dynamic / %d static), %d female-biased (%d / %d), %d sex-independent\n",
            sum(dhs$sex == "male"), sum(dhs$sex == "male" & dhs$dynamic), sum(dhs$sex == "male" & !dhs$dynamic),
            sum(dhs$sex == "female"), sum(dhs$sex == "female" & dhs$dynamic), sum(dhs$sex == "female" & !dhs$dynamic),
            sum(dhs$sex == "sex_indep")))
stopifnot(sum(dhs$sex == "male") == 2729L, sum(dhs$sex == "female") == 1366L)

# ============================================= 3. GENOME BUILD, ESTABLISHED
gt <- read.delim(gzfile(P_GENES), stringsAsFactors = FALSE)
stopifnot(nrow(gt) == 55335L)
chain_file <- tempfile(fileext = ".chain")       # import.chain needs plain text
writeLines(readLines(gzfile(P_CHAIN)), chain_file)
chain <- import.chain(chain_file)
unlink(chain_file)

# -- (a) the DHS table. Its own supplied TSS coordinates are compared, gene by
#        gene, with the GENCODE vM23 (mm10) TSS of the same symbol, before and
#        after lifting mm9 -> mm10. The build whose TSS agree is the build.
build_rows <- list()
tss <- unique(dhs[!is.na(dhs$tss_end) & !is.na(dhs$target_gene),
                  c("target_gene", "tss_chr", "tss_end", "tss_strand")])
gt$key <- tolower(gt$gene_name)
gt1 <- gt[gt$gene_type == "protein_coding", ]
nloc <- table(gt1$key)
gt1 <- gt1[gt1$key %in% names(nloc)[nloc == 1L], ]
gt1$tss_mm10 <- ifelse(gt1$strand == "+", gt1$start, gt1$end)
m <- merge(tss, gt1[, c("key", "chr", "tss_mm10")],
           by.x = "target_gene", by.y = "key")
m <- m[m$tss_chr == m$chr, ]
asis <- abs(m$tss_end - m$tss_mm10)
lift_one <- function(chrv, posv) {
  g <- GRanges(chrv, IRanges(posv, posv))
  l <- liftOver(g, chain)
  out <- rep(NA_real_, length(g))
  k <- which(lengths(l) > 0)
  if (length(k)) {
    flat <- unlist(l[k])
    first <- cumsum(c(1L, utils::head(lengths(l[k]), -1L)))
    out[k] <- start(flat)[first]
  }
  out
}
lifted <- lift_one(m$tss_chr, m$tss_end)
liftd <- abs(lifted - m$tss_mm10)
build_rows[[1]] <- data.frame(
  resource = "eLife 91367 Suppl. File 1A (DHS reference set)",
  n_compared = nrow(m),
  median_abs_bp_as_given = stats::median(asis, na.rm = TRUE),
  pct_within_1kb_as_given = 100 * mean(asis <= 1000, na.rm = TRUE),
  median_abs_bp_after_mm9_to_mm10 = stats::median(liftd, na.rm = TRUE),
  pct_within_1kb_after_mm9_to_mm10 = 100 * mean(liftd <= 1000, na.rm = TRUE),
  stringsAsFactors = FALSE)
build_rows[[1]]$build_called <- if (stats::median(liftd, na.rm = TRUE) < stats::median(asis, na.rm = TRUE))
  "mm9 (NCBI37)" else "mm10 (GRCm38)"
cat(sprintf("\nBuild check, DHS table: %d protein-coding TSS compared with GENCODE vM23 (mm10).\n", nrow(m)))
cat(sprintf("  as given      : median |dTSS| = %.0f bp, %.1f%% within 1 kb\n",
            stats::median(asis, na.rm = TRUE), 100 * mean(asis <= 1000, na.rm = TRUE)))
cat(sprintf("  mm9 -> mm10   : median |dTSS| = %.0f bp, %.1f%% within 1 kb\n",
            stats::median(liftd, na.rm = TRUE), 100 * mean(liftd <= 1000, na.rm = TRUE)))
cat(sprintf("  => DHS coordinates are %s\n", build_rows[[1]]$build_called))

# -- (b) the GSE130912 peak files. Overlap with the DHS reference set in its own
#        build is compared with overlap after the reference is lifted to mm10.
dhs_mm9 <- GRanges(dhs$chr, IRanges(dhs$start, dhs$end))
dhs_lift <- liftOver(dhs_mm9, chain)
dhs_mm10 <- reduce(unlist(dhs_lift))
read_bed <- function(f) {
  b <- read.delim(gzfile(f), header = FALSE, stringsAsFactors = FALSE)[, 1:3]
  GRanges(b$V1, IRanges(b$V2 + 1L, b$V3))        # BED is 0-based half-open
}
beds <- lapply(P_BED, read_bed)
names(beds) <- sub("^GSE130912_(.*)_DNaseI_merged_peaks\\.bed\\.gz$", "\\1", basename(P_BED))
for (nm in names(beds)) {
  b <- beds[[nm]]
  f9 <- mean(overlapsAny(b, reduce(dhs_mm9)))
  f10 <- mean(overlapsAny(b, dhs_mm10))
  build_rows[[length(build_rows) + 1L]] <- data.frame(
    resource = paste0("GSE130912 ", nm), n_compared = length(b),
    median_abs_bp_as_given = NA_real_, pct_within_1kb_as_given = 100 * f9,
    median_abs_bp_after_mm9_to_mm10 = NA_real_, pct_within_1kb_after_mm9_to_mm10 = 100 * f10,
    build_called = if (f9 >= f10) "mm9 (NCBI37)" else "mm10 (GRCm38)", stringsAsFactors = FALSE)
  cat(sprintf("Build check, GSE130912 %s: %d peaks; %.1f%% overlap the DHS set in mm9, %.1f%% after mm9->mm10 => %s\n",
              nm, length(b), 100 * f9, 100 * f10,
              build_rows[[length(build_rows)]]$build_called))
}
build <- do.call(rbind, build_rows)
w(build, "genome_build_check.csv")

if (!all(build$build_called == "mm9 (NCBI37)"))
  stop("Genome builds disagree across the public resources; the analysis rule assumes a single source build.")
BUILD_PUBLIC <- "mm9 (NCBI37)"
BUILD_OURS <- "mm10 (GRCm38), GENCODE vM23"

if (identical(STAGE, "inventory")) {
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
  cat("\nStage 'inventory' complete.\n")
  quit(save = "no", status = 0)
}

# ========================================== 4. GENE WINDOWS AND DHS ASSIGNMENT
# Figure S7E rule, unchanged: GENCODE vM23 locus +/- 10 kb, all loci of a symbol.
gr_genes <- GRanges(gt$chr, IRanges(pmax(1, gt$start - FLANK), gt$end + FLANK),
                    gene_name = gt$gene_name)

# lifted DHS fragments, each tagged with its DHS index, so a DHS keeps its identity
lift_df <- data.frame(idx = rep(seq_along(dhs_lift), lengths(dhs_lift)))
flat <- unlist(dhs_lift)
gr_dhs10 <- GRanges(seqnames(flat), ranges(flat))
gr_dhs10$idx <- lift_df$idx
n_lifted <- length(unique(gr_dhs10$idx))
cat(sprintf("\nLiftOver mm9 -> mm10: %d of %d DHS lifted (%.2f%%), into %d fragments.\n",
            n_lifted, nrow(dhs), 100 * n_lifted / nrow(dhs), length(gr_dhs10)))
record("inventory", "DHS lifted mm9 -> mm10", n_lifted, NA, NA, NA, NA, nrow(dhs),
       sprintf("%.2f%% of the 70,211 reference DHS lift; unlifted DHS are dropped, never guessed",
               100 * n_lifted / nrow(dhs)))

hits <- findOverlaps(gr_genes, gr_dhs10)
map <- data.frame(gene = gr_genes$gene_name[queryHits(hits)],
                  idx = gr_dhs10$idx[subjectHits(hits)], stringsAsFactors = FALSE)
map <- unique(map)
cat(sprintf("Gene-DHS assignment: %d unique (gene, DHS) pairs over %d gene symbols.\n",
            nrow(map), length(unique(map$gene))))

# ======================================================== 5. OUR SIDE, TRACKED
s7 <- rd(P_S7)
stopifnot(nrow(s7) == 20123L, all(c("gene", "t", "adj_P", "bias", "matched", "AR_site", "ERa_site") %in% names(s7)))
s13 <- rd(P_S13ALL)
stopifnot(nrow(s13) == 20123L)
sel <- rd(P_S13SEL)
panel97 <- rd(P_PANEL)

uni <- s7[s7$matched %in% c(TRUE, "True", "TRUE"), ]
uni <- merge(uni, s13, by = "gene", all.x = TRUE, sort = FALSE)
stopifnot(!anyDuplicated(uni$gene))
cat(sprintf("\nUniverse: %d expressed genes, %d matched to a GENCODE vM23 gene_name; male-biased %d, female-biased %d.\n",
            nrow(s7), nrow(uni), sum(uni$bias == "male"), sum(uni$bias == "female")))

# gene-level DHS indicators
has <- function(keep) {
  g <- unique(map$gene[map$idx %in% which(keep)])
  uni$gene %in% g
}
uni$dhs_any        <- has(rep(TRUE, nrow(dhs)))
uni$dhs_male       <- has(dhs$sex == "male")
uni$dhs_female     <- has(dhs$sex == "female")
uni$dhs_sexbiased  <- has(dhs$sex != "sex_indep")
uni$dhs_male_dyn   <- has(dhs$sex == "male" & dhs$dynamic)
uni$dhs_male_stat  <- has(dhs$sex == "male" & !dhs$dynamic)
uni$dhs_male_rob   <- has(dhs$sex == "male" & dhs$robust)
uni$dhs_female_rob <- has(dhs$sex == "female" & dhs$robust)
uni$dhs_stat5      <- has(dhs$stat5_bound)
uni$dhs_male_stat5 <- has(dhs$sex == "male" & dhs$stat5_bound)
uni$dhs_sexindep   <- has(dhs$sex == "sex_indep")

# gene locus width, the obvious confounder of "carries any peak"
gw <- tapply(gt$end - gt$start + 1 + 2 * FLANK, gt$gene_name, sum)
uni$locus_kb <- as.numeric(gw[uni$gene]) / 1000

# gene-level chromatin scores from the RiPPM-normalised counts, summed over the
# DHS assigned to the gene (pseudocount 1 on the summed counts)
agg <- function(keep, col) {
  k <- map[map$idx %in% which(keep), ]
  v <- tapply(dhs[[col]][k$idx], k$gene, function(z) sum(z, na.rm = TRUE))
  as.numeric(v[uni$gene])
}
allD <- rep(TRUE, nrow(dhs))
S <- data.frame(
  male_ctrl = (agg(allD, "c_male_hi") + agg(allD, "c_male_lo")) / 2,
  male_hi = agg(allD, "c_male_hi"), male_lo = agg(allD, "c_male_lo"),
  male_hx = agg(allD, "c_male_hx"), female_ctrl = agg(allD, "c_female"),
  gh240 = agg(allD, "c_gh240"))
uni$score_sex     <- log2(S$male_ctrl + 1) - log2(S$female_ctrl + 1)
uni$score_ghpulse <- log2(S$male_hi + 1) - log2(S$male_lo + 1)
uni$score_hypox   <- log2(S$male_hx + 1) - log2(S$male_ctrl + 1)
uni$score_gh240   <- log2(S$gh240 + 1) - log2(S$male_hx + 1)
uni$n_dhs <- as.numeric(table(map$gene)[uni$gene]); uni$n_dhs[is.na(uni$n_dhs)] <- 0

# the 173 sex-polarised zonation genes
names(sel)[1] <- "gene"
uni$zonation <- uni$gene %in% sel$gene
uni$zonation_cat <- sel$category[match(uni$gene, sel$gene)]
uni$zonation_gonad <- ifelse(is.na(uni$zonation_cat), NA_character_,
                             ifelse(grepl("^Testes", uni$zonation_cat), "testes", "ovaries"))
uni$enzyme97 <- uni$gene %in% panel97$gene
cat(sprintf("Sex-polarised zonation genes: %d of %d in the universe; a priori enzyme panel: %d of %d.\n",
            sum(uni$zonation), nrow(sel), sum(uni$enzyme97), nrow(panel97)))

# ========================================================== 6. ESTIMATORS
fisher_row <- function(part, quantity, set, site, note = NA_character_) {
  tb <- table(factor(set, c(TRUE, FALSE)), factor(site, c(TRUE, FALSE)))
  ft <- stats::fisher.test(tb)
  p1 <- mean(site[set]); p0 <- mean(site[!set])
  # Katz log risk-ratio interval for the fold enrichment
  a <- sum(site & set); b <- sum(set); cc <- sum(site & !set); d <- sum(!set)
  se <- sqrt(1/a - 1/b + 1/cc - 1/d)
  rr <- p1 / p0
  record(part, paste0(quantity, " | odds ratio"), ft$estimate, ft$conf.int[1], ft$conf.int[2],
         "95% exact (Fisher)", ft$p.value, sum(set),
         sprintf("%d/%d (%.1f%%) of the set vs %d/%d (%.1f%%) of the rest%s",
                 a, b, 100 * p1, cc, d, 100 * p0, if (is.na(note)) "" else paste0("; ", note)))
  record(part, paste0(quantity, " | fold enrichment"), rr, exp(log(rr) - 1.96 * se), exp(log(rr) + 1.96 * se),
         "95% Katz log-RR", ft$p.value, sum(set), "ratio of the two percentages above")
  data.frame(quantity = quantity, or = unname(ft$estimate), or_lo = ft$conf.int[1], or_hi = ft$conf.int[2],
             fold = rr, fold_lo = exp(log(rr) - 1.96 * se), fold_hi = exp(log(rr) + 1.96 * se),
             p = ft$p.value, n_set = sum(set), n_set_site = a, pct_set = 100 * p1, pct_rest = 100 * p0,
             stringsAsFactors = FALSE)
}
mean_diff_row <- function(part, quantity, x, g, note = NA_character_) {
  tt <- stats::t.test(x[g], x[!g])
  record(part, quantity, diff(rev(tt$estimate)), tt$conf.int[1], tt$conf.int[2],
         "95% Welch", tt$p.value, sum(g),
         sprintf("mean %.3f (n=%d) vs %.3f (n=%d)%s", tt$estimate[1], sum(g), tt$estimate[2], sum(!g),
                 if (is.na(note)) "" else paste0("; ", note)))
  invisible(NULL)
}
spearman_row <- function(part, quantity, x, y, note = NA_character_) {
  k <- is.finite(x) & is.finite(y); x <- x[k]; y <- y[k]; n <- length(x)
  ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
  z <- atanh(ct$estimate); se <- 1.06 / sqrt(n - 3)          # Bonett-Wright
  record(part, quantity, ct$estimate, tanh(z - 1.96 * se), tanh(z + 1.96 * se),
         "95% Fisher z (Bonett-Wright SE)", ct$p.value, n, note)
  invisible(unname(ct$estimate))
}
wilson <- function(k, n) {
  if (n == 0) return(c(NA, NA))
  p <- k / n; z <- 1.959964
  d <- 1 + z^2 / n
  c(((p + z^2 / (2 * n)) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    ((p + z^2 / (2 * n)) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d)
}

# ======================================= 7. PRIMARY: SEX-BIAS ALIGNMENT (P1-P2)
cat("\n--- Primary 1: does the gonadal-sex programme sit at sex-biased liver chromatin?\n")
enr <- list()
enr$P1 <- fisher_row("P1 sex-bias alignment", "male-biased genes carry a male-biased DHS",
                     uni$bias == "male", uni$dhs_male)
enr$P2 <- fisher_row("P2 sex-bias alignment", "female-biased genes carry a female-biased DHS",
                     uni$bias == "female", uni$dhs_female)
# discordant directions, reported whatever they show
enr$P1x <- fisher_row("P1 sex-bias alignment", "male-biased genes carry a female-biased DHS",
                      uni$bias == "male", uni$dhs_female)
enr$P2x <- fisher_row("P2 sex-bias alignment", "female-biased genes carry a male-biased DHS",
                      uni$bias == "female", uni$dhs_male)
enr$P1r <- fisher_row("P1 sensitivity", "male-biased genes carry a ROBUST male-biased DHS",
                      uni$bias == "male", uni$dhs_male_rob)
enr$P2r <- fisher_row("P2 sensitivity", "female-biased genes carry a ROBUST female-biased DHS",
                      uni$bias == "female", uni$dhs_female_rob)
enr$P0 <- fisher_row("P0 negative control", "sex-biased genes carry a sex-INDEPENDENT DHS",
                     uni$bias != "none", uni$dhs_sexindep,
                     "the 66,116 sex-independent DHS; a specificity control, not a decision")

# locus-width adjustment, prespecified sensitivity
for (nm in c("male", "female")) {
  y <- if (nm == "male") uni$dhs_male else uni$dhs_female
  x <- uni$bias == nm
  fit <- stats::glm(y ~ x + log10(uni$locus_kb), family = binomial())
  ci <- suppressMessages(stats::confint.default(fit))
  record("P1/P2 sensitivity", sprintf("%s-biased gene -> %s-biased DHS, adjusted for log10 locus width | odds ratio", nm, nm),
         exp(coef(fit)[2]), exp(ci[2, 1]), exp(ci[2, 2]), "95% Wald",
         summary(fit)$coefficients[2, 4], sum(x), "logistic regression over the matched universe")
}

# ============================= 8. PRIMARY: IS THE ASSOCIATION GH-RESPONSIVE (P3)
# DHS-level. Among the 2,729 male-biased DHS, does the subset that is GH-pulse
# dependent land at our male-biased genes more often than the subset that is not?
cat("--- Primary 2: is the association carried by the GH-responsive chromatin?\n")
male_genes <- uni$gene[uni$bias == "male"]
female_genes <- uni$gene[uni$bias == "female"]
dhs$hits_male_gene <- seq_len(nrow(dhs)) %in% map$idx[map$gene %in% male_genes]
dhs$hits_female_gene <- seq_len(nrow(dhs)) %in% map$idx[map$gene %in% female_genes]
dhs$hits_zonation_gene <- seq_len(nrow(dhs)) %in% map$idx[map$gene %in% uni$gene[uni$zonation]]
dhs$lifted <- seq_len(nrow(dhs)) %in% unique(gr_dhs10$idx)

mb <- dhs$sex == "male" & dhs$lifted
fb <- dhs$sex == "female" & dhs$lifted
enr$P3a <- fisher_row("P3 GH-responsiveness", "male-biased DHS: GH-pulse DYNAMIC vs static, landing at a male-biased gene",
                      dhs$dynamic[mb], dhs$hits_male_gene[mb], "DHS-level test within the male-biased DHS")
enr$P3b <- fisher_row("P3 GH-responsiveness", "male-biased DHS: STAT5-BOUND vs not, landing at a male-biased gene",
                      dhs$stat5_bound[mb], dhs$hits_male_gene[mb], "DHS-level test within the male-biased DHS")
enr$P3c <- fisher_row("P3 GH-responsiveness", "male-biased DHS: HYPOPHYSECTOMY-responsive vs not, landing at a male-biased gene",
                      dhs$hypox_resp_m[mb], dhs$hits_male_gene[mb], "DHS-level test within the male-biased DHS")
enr$P3d <- fisher_row("P3 GH-responsiveness (reported, no rule)", "male-biased DHS: GH-INJECTION-responsive vs not, landing at a male-biased gene",
                      dhs$gh_inj_resp[mb], dhs$hits_male_gene[mb], "DHS-level test within the male-biased DHS")
enr$P3f <- fisher_row("P3 GH-responsiveness (reported, no rule)", "female-biased DHS: HYPOPHYSECTOMY-responsive vs not, landing at a female-biased gene",
                      dhs$hypox_resp_f[fb], dhs$hits_female_gene[fb], "DHS-level test within the female-biased DHS")

# gene-level counterpart: dynamic vs static male-biased DHS carriers
enr$P3g <- fisher_row("P3 GH-responsiveness (gene level)", "genes carrying a DYNAMIC male-biased DHS are male-biased",
                      uni$dhs_male_dyn, uni$bias == "male")
enr$P3h <- fisher_row("P3 GH-responsiveness (gene level)", "genes carrying a STATIC male-biased DHS are male-biased",
                      uni$dhs_male_stat, uni$bias == "male")

## ---- POST-HOC DIAGNOSTICS (added 2026-12-19, recorded in section 12 of the
## plan, AFTER the prespecified R2 came out inverted). These carry no decision
## and change no threshold. They ask the one question an inverted R2 demands:
## is it an artefact of the +/- 10 kb window rule, or is it in the data?
cat("--- Post-hoc diagnostics for the inverted R2 (no decision attached).\n")
dhs$in_any_window <- seq_len(nrow(dhs)) %in% map$idx
for (lab in c("GH-pulse dynamic", "STAT5-bound", "hypophysectomy-responsive")) {
  v <- switch(lab, "GH-pulse dynamic" = dhs$dynamic, "STAT5-bound" = dhs$stat5_bound,
              dhs$hypox_resp_m)[mb]
  r <- dhs$in_any_window[mb]
  for (g in c(TRUE, FALSE)) {
    ci <- wilson(sum(r[v == g]), sum(v == g))
    record("P3 post-hoc diagnostic", sprintf("male-biased DHS, %s = %s: reaches ANY GENCODE vM23 gene window",
                                             lab, g),
           mean(r[v == g]), ci[1], ci[2], "95% Wilson", NA, sum(v == g),
           "window-reachability check: if the inverted odds ratio were a window artefact these two rates would differ")
  }
}
mbw <- mb & dhs$in_any_window
enr$P3a2 <- fisher_row("P3 post-hoc diagnostic", "CONDITIONAL on reaching a gene window: dynamic vs static male-biased DHS at a male-biased gene",
                       dhs$dynamic[mbw], dhs$hits_male_gene[mbw], "post-hoc; carries no decision")
enr$P3b2 <- fisher_row("P3 post-hoc diagnostic", "CONDITIONAL on reaching a gene window: STAT5-bound vs not at a male-biased gene",
                       dhs$stat5_bound[mbw], dhs$hits_male_gene[mbw], "post-hoc; carries no decision")
enr$P3c2 <- fisher_row("P3 post-hoc diagnostic", "CONDITIONAL on reaching a gene window: hypox-responsive vs not at a male-biased gene",
                       dhs$hypox_resp_m[mbw], dhs$hits_male_gene[mbw], "post-hoc; carries no decision")
# the same question asked entirely inside the published data, with the authors'
# own TAD-based target-gene assignment and their own sex-biased gene calls
enr$P3a3 <- fisher_row("P3 post-hoc diagnostic", "AUTHORS' OWN annotation: dynamic vs static male-biased DHS whose TAD target gene is male-biased",
                       dhs$dynamic[dhs$sex == "male"], dhs$gene_sexbias[dhs$sex == "male"] == "Male",
                       "uses the eLife table's own target gene and its own sex-bias call; our data are not involved")
for (lab in c("dynamic", "static")) {
  k <- dhs$sex == "male" & (dhs$dynamic == (lab == "dynamic"))
  record("P3 post-hoc diagnostic", sprintf("male-biased DHS, %s: median |distance to TSS| (bp)", lab),
         stats::median(abs(dhs$tss_dist[k]), na.rm = TRUE), NA, NA, NA, NA, sum(k),
         sprintf("enhancer %.1f%%, insulator %.1f%%, promoter %.1f%% - a distal-enhancer explanation would show here",
                 100 * mean(dhs$dhs_class[k] == "enhancer", na.rm = TRUE),
                 100 * mean(dhs$dhs_class[k] == "insulator", na.rm = TRUE),
                 100 * mean(dhs$dhs_class[k] == "promoter", na.rm = TRUE)))
}

# ============================ 9. CONTINUOUS CHROMATIN SCORES (P4-P6)
cat("--- Primary 3: continuous chromatin scores against our t statistics.\n")
withdhs <- uni$n_dhs > 0
spearman_row("P4 continuous", "our gonadal-sex t (testes vs ovaries) vs gene chromatin sex score log2(male/female accessibility)",
             uni$t[withdhs], uni$score_sex[withdhs], "genes carrying at least one lifted DHS")
spearman_row("P5 continuous", "our gonadal-sex t vs gene GH-pulse score log2(STAT5-high / STAT5-low accessibility)",
             uni$t[withdhs], uni$score_ghpulse[withdhs], "genes carrying at least one lifted DHS")
spearman_row("P5 continuous", "our gonadal-sex t vs gene hypophysectomy score log2(hypox / intact male accessibility)",
             uni$t[withdhs], uni$score_hypox[withdhs], "negative = closes without the pituitary")
spearman_row("P5 continuous", "our gonadal-sex t vs acute GH score log2(hypox + GH 240 min / hypox)",
             uni$t[withdhs], uni$score_gh240[withdhs], "single GH injection in hypophysectomised male liver")
fitP6 <- stats::lm(t ~ score_sex + score_ghpulse + log10(locus_kb), data = uni[withdhs, ])
ciP6 <- stats::confint(fitP6)
for (v in c("score_sex", "score_ghpulse")) {
  record("P6 partial", sprintf("our gonadal-sex t on %s, adjusted for the other and for log10 locus width", v),
         coef(fitP6)[v], ciP6[v, 1], ciP6[v, 2], "95% OLS", summary(fitP6)$coefficients[v, 4],
         sum(withdhs), "linear model; does GH-pulse responsiveness add beyond chromatin sex bias?")
}

# ================================================ 10. ZONATION (Z1-Z4)
cat("--- Primary 4: the sex-polarised zonation programme.\n")
enr$Z1 <- fisher_row("Z1 zonation", "the 173 sex-polarised zonation genes carry a sex-biased DHS",
                     uni$zonation, uni$dhs_sexbiased)
fitZ <- stats::glm(dhs_sexbiased ~ zonation + abs(t) + log10(locus_kb), family = binomial(), data = uni)
ciZ <- suppressMessages(stats::confint.default(fitZ))
record("Z2 zonation, adjusted", "sex-polarised zonation gene -> sex-biased DHS, adjusted for |gonadal-sex t| and log10 locus width | odds ratio",
       exp(coef(fitZ)["zonationTRUE"]), exp(ciZ["zonationTRUE", 1]), exp(ciZ["zonationTRUE", 2]),
       "95% Wald", summary(fitZ)$coefficients["zonationTRUE", 4], sum(uni$zonation),
       "the decisive zonation test: association beyond the gene's own gonadal-sex bias")
# Z2 also goes into the enrichment table, and so into Table S32. It is the number the
# manuscript quotes, and until 25 December 2026 Table S32 carried only the unadjusted Z1
# (4.556), so a reviewer checking the adjusted 2.40 against the supplementary table found
# nothing. Z2 is a logistic-regression coefficient, not a Fisher test, so the Fisher-only
# columns (fold enrichment, the two percentages) are left empty rather than filled with a
# number that would mean something else.
enr$Z2 <- data.frame(
  quantity = "Z1 adjusted for the gene's own |gonadal-sex t| and log10 locus width",
  or = unname(exp(coef(fitZ)["zonationTRUE"])),
  or_lo = unname(exp(ciZ["zonationTRUE", 1])), or_hi = unname(exp(ciZ["zonationTRUE", 2])),
  fold = NA_real_, fold_lo = NA_real_, fold_hi = NA_real_,
  p = summary(fitZ)$coefficients["zonationTRUE", 4], n_set = sum(uni$zonation),
  n_set_site = sum(uni$zonation & uni$dhs_sexbiased), pct_set = NA_real_, pct_rest = NA_real_,
  stringsAsFactors = FALSE)
stopifnot("Z2 no longer agrees with the published adjusted odds ratio of 2.40 (1.65-3.48)" =
            abs(enr$Z2$or - 2.40) < 0.01 && abs(enr$Z2$or_lo - 1.65) < 0.01 &&
            abs(enr$Z2$or_hi - 3.48) < 0.01)
spearman_row("Z3 zonation continuous", "our zone-by-sex interaction t (testes_effect_zonation) vs gene chromatin sex score",
             uni$testes_effect_zonation[withdhs], uni$score_sex[withdhs])
spearman_row("Z3 zonation continuous", "our zone-by-sex interaction t vs gene GH-pulse score",
             uni$testes_effect_zonation[withdhs], uni$score_ghpulse[withdhs])
spearman_row("Z3 zonation continuous", "our portal-vs-central t vs gene chromatin sex score (specificity control)",
             uni$portal_vs_Central[withdhs], uni$score_sex[withdhs])
zt <- uni$zonation & uni$zonation_gonad == "testes"
zo <- uni$zonation & uni$zonation_gonad == "ovaries"
enr$Z4a <- fisher_row("Z4 zonation direction", "testes-zonated genes carry a male-biased DHS",
                      ifelse(is.na(zt), FALSE, zt), uni$dhs_male)
enr$Z4b <- fisher_row("Z4 zonation direction", "ovaries-zonated genes carry a female-biased DHS",
                      ifelse(is.na(zo), FALSE, zo), uni$dhs_female)
mean_diff_row("Z3 zonation continuous", "zone-by-sex interaction t: genes with a male-biased DHS minus genes without",
              uni$testes_effect_zonation, uni$dhs_male)

# ============================== 11. HEAD-TO-HEAD WITH THE STEROID CISTROMES (H1)
cat("--- Head-to-head with the AR / ERalpha cistromes on the identical universe and rule.\n")
s7flag <- function(v) v %in% c(TRUE, "True", "TRUE")
enr$H_AR <- fisher_row("H1 head-to-head", "sex-biased genes carry an AR site (Fig. S7E rule, recomputed here)",
                       uni$bias != "none", s7flag(uni$AR_site))
enr$H_ER <- fisher_row("H1 head-to-head", "sex-biased genes carry an ERalpha site (Fig. S7E rule, recomputed here)",
                       uni$bias != "none", s7flag(uni$ERa_site))
enr$H_DHS <- fisher_row("H1 head-to-head", "sex-biased genes carry a sex-biased DHS (same rule, GH/STAT5 chromatin)",
                        uni$bias != "none", uni$dhs_sexbiased)

# ===================================== 12. SECONDARY: THE 97-ENZYME PANEL
enr$E1 <- fisher_row("E1 enzyme panel (secondary, no rule)", "the a priori 97 lipid-metabolic enzymes carry a sex-biased DHS",
                     uni$enzyme97, uni$dhs_sexbiased)

# ======================================= 13. STRAIN CHECK, B6 vs CAST (D1)
cat("--- Strain check: are the sex-biased DHS open in CAST as well as B6 liver?\n")
strain <- list()
for (sx in c("male", "female")) {
  k <- which(dhs$sex == sx)
  g <- GRanges(dhs$chr[k], IRanges(dhs$start[k], dhs$end[k]))
  b6 <- overlapsAny(g, beds[[paste0(if (sx == "male") "Male" else "Female", "_B6")]])
  ca <- overlapsAny(g, beds[[paste0(if (sx == "male") "Male" else "Female", "_CAST")]])
  for (lab in c("B6", "CAST", "both")) {
    v <- switch(lab, B6 = b6, CAST = ca, both = b6 & ca)
    ci <- wilson(sum(v), length(v))
    record("D1 strain", sprintf("%s-biased DHS open in %s liver of the same sex", sx, lab),
           mean(v), ci[1], ci[2], "95% Wilson", NA, length(v),
           "overlap with the GSE130912 merged peak set; mm9, no liftOver needed")
    strain[[length(strain) + 1L]] <- data.frame(dhs_sex = sx, peak_set = lab, n_dhs = length(v),
                                                n_open = sum(v), fraction = mean(v),
                                                ci_low = ci[1], ci_high = ci[2], stringsAsFactors = FALSE)
  }
  ci <- wilson(sum(ca[b6]), sum(b6))
  record("D1 strain", sprintf("%s-biased DHS open in B6: also open in CAST", sx),
         mean(ca[b6]), ci[1], ci[2], "95% Wilson", NA, sum(b6),
         "conditional on being detected in B6 liver of the same sex")
  strain[[length(strain) + 1L]] <- data.frame(dhs_sex = sx, peak_set = "CAST | open in B6", n_dhs = sum(b6),
                                              n_open = sum(ca[b6]), fraction = mean(ca[b6]),
                                              ci_low = ci[1], ci_high = ci[2], stringsAsFactors = FALSE)
}
w(do.call(rbind, strain), "strain_b6_cast.csv")

# ================================================ 14. MULTIPLICITY AND DECISION
enr_tab <- do.call(rbind, enr)
enr_tab$test_id <- names(enr)
w(enr_tab[, c("test_id", setdiff(names(enr_tab), "test_id"))], "enrichment_tests.csv")

# exactly the seven prespecified primaries of section 6 of the plan, no others
PRIMARY_QUANTITY <- c(
  "male-biased genes carry a male-biased DHS | odds ratio",
  "female-biased genes carry a female-biased DHS | odds ratio",
  "male-biased DHS: GH-pulse DYNAMIC vs static, landing at a male-biased gene | odds ratio",
  "male-biased DHS: STAT5-BOUND vs not, landing at a male-biased gene | odds ratio",
  "male-biased DHS: HYPOPHYSECTOMY-responsive vs not, landing at a male-biased gene | odds ratio",
  "the 173 sex-polarised zonation genes carry a sex-biased DHS | odds ratio",
  "sex-polarised zonation gene -> sex-biased DHS, adjusted for |gonadal-sex t| and log10 locus width | odds ratio")
allp <- do.call(rbind, lapply(stats_rows, function(r) r[, c("part", "quantity", "estimate", "ci_low", "ci_high", "p")]))
prim_idx <- match(PRIMARY_QUANTITY, allp$quantity)
stopifnot(!anyNA(prim_idx), length(prim_idx) == 7L)
prim <- allp[prim_idx, ]
prim$test_id <- c("P1", "P2", "P3a", "P3b", "P3c", "Z1", "Z2")
prim$bh <- stats::p.adjust(prim$p, "BH")
w(prim[, c("test_id", "part", "quantity", "estimate", "ci_low", "ci_high", "p", "bh")],
  "multiplicity_primary.csv")

sig <- function(row) !is.na(row$or_lo) && row$or_lo > 1
dec <- data.frame(
  rule = c("R1 sex-bias alignment", "R2 GH-responsiveness", "R3 zonation", "R4 head-to-head"),
  question = c(
    "Do our gonadal-sex-biased genes sit at correspondingly sex-biased liver chromatin?",
    "Within the sex-biased DHS, is the association carried by the GH-responsive subset?",
    "Are the sex-polarised zonation genes at sex-biased chromatin beyond their own sex bias?",
    "Is the GH/STAT5 chromatin association stronger than the published AR / ERalpha cistromes?"),
  prespecified = c(
    "supported if BOTH P1 and P2 have OR > 1 with the 95% CI lower bound > 1",
    "supported if >= 2 of the 3 DHS-level contrasts (dynamic vs static, STAT5-bound vs not, hypox-responsive vs not) have OR > 1 with the 95% CI lower bound > 1; 'no GH specificity' if none does; mixed if exactly 1",
    "supported if the adjusted OR (Z2) > 1 with the 95% CI excluding 1",
    "supported if the sex-biased-DHS fold-enrichment 95% CI lower bound exceeds BOTH the AR and the ERalpha point fold enrichments on the same universe and rule"),
  stringsAsFactors = FALSE)
r2n <- sum(c(sig(enr$P3a), sig(enr$P3b), sig(enr$P3c)))
z2row <- allp[allp$part == "Z2 zonation, adjusted", ]
z2 <- stats_rows[[which(vapply(stats_rows, function(r) r$part == "Z2 zonation, adjusted", logical(1)))[1]]]
dec$value <- c(
  sprintf("P1 OR %.2f (%.2f-%.2f); P2 OR %.2f (%.2f-%.2f)",
          enr$P1$or, enr$P1$or_lo, enr$P1$or_hi, enr$P2$or, enr$P2$or_lo, enr$P2$or_hi),
  sprintf("dynamic OR %.2f (%.2f-%.2f); STAT5-bound OR %.2f (%.2f-%.2f); hypox OR %.2f (%.2f-%.2f); %d of 3 qualify",
          enr$P3a$or, enr$P3a$or_lo, enr$P3a$or_hi, enr$P3b$or, enr$P3b$or_lo, enr$P3b$or_hi,
          enr$P3c$or, enr$P3c$or_lo, enr$P3c$or_hi, r2n),
  sprintf("adjusted OR %.2f (%.2f-%.2f), p = %.3g", z2$estimate, z2$ci_low, z2$ci_high, z2$p),
  sprintf("sex-biased DHS fold %.2f (%.2f-%.2f); AR fold %.2f; ERalpha fold %.2f",
          enr$H_DHS$fold, enr$H_DHS$fold_lo, enr$H_DHS$fold_hi, enr$H_AR$fold, enr$H_ER$fold))
dec$verdict <- c(
  if (sig(enr$P1) && sig(enr$P2)) "SUPPORTED" else "NOT SUPPORTED",
  if (r2n >= 2) "SUPPORTED" else if (r2n == 0) "NO GH SPECIFICITY DETECTED" else "MIXED",
  if (!is.na(z2$ci_low) && z2$ci_low > 1) "SUPPORTED" else "NOT SUPPORTED",
  if (enr$H_DHS$fold_lo > enr$H_AR$fold && enr$H_DHS$fold_lo > enr$H_ER$fold) "SUPPORTED" else "NOT SUPPORTED")
w(dec, "decision_rule.csv")
cat("\n"); print(dec[, c("rule", "value", "verdict")], right = FALSE)

# =========================================== 15. PER-GENE AND PER-DHS TABLES
gene_tab <- uni[, c("gene", "logFC_testes_vs_ovaries", "t", "adj_P", "bias", "AR_site", "ERa_site",
                    "portal_vs_Central", "testes_vs_ova", "testes_effect_zonation",
                    "zonation", "zonation_cat", "enzyme97", "locus_kb", "n_dhs",
                    "dhs_any", "dhs_male", "dhs_female", "dhs_sexbiased", "dhs_male_dyn",
                    "dhs_male_stat", "dhs_male_rob", "dhs_female_rob", "dhs_stat5", "dhs_sexindep",
                    "score_sex", "score_ghpulse", "score_hypox", "score_gh240")]
w(gene_tab, "gene_level_table.csv")

# Table S32, sheet "sex-biased liver chromatin": the same two tables under their
# supplementary-table names, so every chromatin number in the manuscript is
# readable from a published file.
if (nzchar(SUPP)) {
  dir.create(SUPP, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(enr_tab[, c("test_id", setdiff(names(enr_tab), "test_id"))],
                   file.path(SUPP, "TableS32_sex_biased_liver_chromatin_tests.csv"),
                   row.names = FALSE, na = "")
  utils::write.csv(gene_tab,
                   file.path(SUPP, "TableS32_sex_biased_liver_chromatin_genes.csv"),
                   row.names = FALSE, na = "")
  cat(sprintf("\nTable S32 sheets written to %s (%d tests, %d genes)\n",
              SUPP, nrow(enr_tab), nrow(gene_tab)))
}

dhs_out <- dhs[, c("dhs_id", "chr", "start", "end", "sex_spec", "sex", "robust", "gh_class", "dynamic",
                   "stat5_flag", "stat5_sex", "stat5_bound", "dhs_class", "target_gene", "tss_dist",
                   "gene_sexbias", "mhx_vs_m", "fhx_vs_f", "gh30", "gh90", "gh240", "hypox_resp_m",
                   "gh_inj_resp", "lifted", "in_any_window", "hits_male_gene", "hits_female_gene", "hits_zonation_gene",
                   "c_male_hi", "c_male_lo", "c_male_hx", "c_female", "c_female_hx", "c_gh240")]
w(dhs_out[dhs_out$sex != "sex_indep", ], "sex_biased_dhs_annotated.csv")

# minimal input slice, so no manuscript number rests on a file outside the repo
slice_path <- file.path(PUB, "elife91367_supp1A_dhs_reference_slice.csv.gz")
con <- gzfile(slice_path, "w"); utils::write.csv(dhs_out, con, row.names = FALSE); close(con)
sz <- file.info(slice_path)$size
if (sz >= MAX_PUBLIC_BYTES) stop("public slice too large: ", sz)
writeLines(c(
  "# Rampersaud et al. 2023 sex-biased mouse liver DNase-hypersensitive sites",
  "",
  "Minimal public-data slice for Workflow 46 (revision control Task 11).",
  "",
  sprintf("`%s` (%.1f MB): the %d columns of the eLife 91367 Supplementary File 1A",
          basename(slice_path), sz / 1e6, ncol(dhs_out)),
  sprintf("reference set of %d mouse liver DHS that Workflow 46 reads, plus the three", nrow(dhs_out)),
  "derived flags the workflow computes (whether the DHS lifts to mm10 and whether it",
  "lands at one of our male-biased, female-biased or sex-polarised zonation genes).",
  "",
  sprintf("Coordinates are %s, exactly as published.", BUILD_PUBLIC),
  "",
  "Source: Rampersaud A, Connerney J, Waxman DJ. eLife 2023;12:RP91367,",
  "Supplementary File 1 (sheet '1A_70,211 Reference set DHS').",
  "sha256 of the source workbook is in results/revision_controls/task11_waxman_dhs/input_inventory.csv.",
  "",
  "The GSE130912 B6/CAST merged peak files used for the strain check are NOT copied",
  "here: they are public GEO supplementary files and the workflow reads only their",
  "coordinates; `strain_b6_cast.csv` in the results directory carries every number",
  "derived from them."), file.path(PUB, "README.md"))
cat(sprintf("\nPublic slice: %s (%.1f MB)\n", slice_path, sz / 1e6))

# ====================================================== 16. FIGURE, HOUSE STYLE
suppressWarnings(suppressMessages(library(ggplot2)))
msp <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"),
        axis.line = element_line(linewidth = .25),
        axis.ticks = element_line(linewidth = .25),
        axis.ticks.length = grid::unit(.8, "mm"),
        legend.key.size = grid::unit(3, "mm"),
        plot.margin = margin(2, 2, 2, 2, "mm"),
        plot.title = element_text(size = 7, face = "plain"))

fcol <- c("fold", "fold_lo", "fold_hi")
pa <- rbind(
  data.frame(lab = "Male-biased DHS\nat male-biased genes", enr$P1[, fcol], grp = "GH / STAT5 chromatin"),
  data.frame(lab = "Female-biased DHS\nat female-biased genes", enr$P2[, fcol], grp = "GH / STAT5 chromatin"),
  data.frame(lab = "Sex-biased DHS\nat sex-biased genes", enr$H_DHS[, fcol], grp = "GH / STAT5 chromatin"),
  data.frame(lab = "AR site\nat sex-biased genes", enr$H_AR[, fcol], grp = "steroid receptor"),
  data.frame(lab = "ERa site\nat sex-biased genes", enr$H_ER[, fcol], grp = "steroid receptor"),
  data.frame(lab = "Sex-independent DHS\nat sex-biased genes", enr$P0[, fcol], grp = "control"))
pa$lab <- factor(pa$lab, levels = rev(pa$lab))
pA <- ggplot(pa, aes(fold, lab, colour = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_linerange(aes(xmin = fold_lo, xmax = fold_hi), linewidth = .3) +
  geom_point(size = 1) +
  scale_x_continuous(trans = "log10", breaks = c(1, 1.5, 2, 3, 5)) +
  scale_colour_manual(values = c("GH / STAT5 chromatin" = "#1f6f8b", "steroid receptor" = "#b8562f",
                                 "control" = "#808080"), guide = "none") +
  labs(x = "Fold enrichment (95% CI), log scale", y = NULL,
       title = "A  Chromatin at our sex-biased genes") + msp

pb <- rbind(
  data.frame(lab = "GH-pulse dynamic\nvs static", enr$P3a[, c("or", "or_lo", "or_hi")], src = "our genes"),
  data.frame(lab = "STAT5-bound\nvs not", enr$P3b[, c("or", "or_lo", "or_hi")], src = "our genes"),
  data.frame(lab = "Hypophysectomy-responsive\nvs not", enr$P3c[, c("or", "or_lo", "or_hi")], src = "our genes"),
  data.frame(lab = "GH-injection-responsive\nvs not", enr$P3d[, c("or", "or_lo", "or_hi")], src = "our genes"),
  data.frame(lab = "dynamic vs static, authors'\nown target genes (post-hoc)",
             enr$P3a3[, c("or", "or_lo", "or_hi")], src = "published only"))
pb$lab <- factor(pb$lab, levels = rev(pb$lab))
pB <- ggplot(pb, aes(or, lab, colour = src)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_linerange(aes(xmin = or_lo, xmax = or_hi), linewidth = .3) +
  geom_point(size = 1) +
  scale_colour_manual(values = c("our genes" = "#1f6f8b", "published only" = "#808080"), guide = "none") +
  scale_x_continuous(trans = "log10") +
  labs(x = "Odds ratio (95% CI), log scale", y = NULL,
       title = sprintf("B  Within the %d male-biased DHS:\n    does it land at one of our male-biased genes?", sum(mb))) + msp

bq <- uni[withdhs, ]
bq$bin <- cut(bq$score_sex, breaks = stats::quantile(bq$score_sex, seq(0, 1, length.out = 11), na.rm = TRUE),
              include.lowest = TRUE, labels = FALSE)
bs <- do.call(rbind, lapply(split(bq, bq$bin), function(d) {
  tt <- stats::t.test(d$t)
  data.frame(x = stats::median(d$score_sex), m = mean(d$t), lo = tt$conf.int[1], hi = tt$conf.int[2], n = nrow(d))
}))
pC <- ggplot(bs, aes(x, m)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = .3, colour = "#333333") +
  geom_point(size = 1, colour = "#333333") +
  labs(x = "Gene chromatin sex score, log2 male / female accessibility",
       y = "Mean gonadal-sex t (testes vs ovaries)",
       title = "C  Decile bins of chromatin sex bias") + msp

pd <- rbind(
  data.frame(lab = "All sex-polarised\nzonation genes", enr$Z1[, c("or", "or_lo", "or_hi")]),
  data.frame(lab = "Testes-zonated\n-> male-biased DHS", enr$Z4a[, c("or", "or_lo", "or_hi")]),
  data.frame(lab = "Ovaries-zonated\n-> female-biased DHS", enr$Z4b[, c("or", "or_lo", "or_hi")]),
  data.frame(lab = "Adjusted for the gene's\nown sex bias (Z2)",
             or = z2$estimate, or_lo = z2$ci_low, or_hi = z2$ci_high))
pd$lab <- factor(pd$lab, levels = rev(pd$lab))
pD <- ggplot(pd, aes(or, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .25, colour = "grey60") +
  geom_linerange(aes(xmin = or_lo, xmax = or_hi), linewidth = .3, colour = "#5a4a8a") +
  geom_point(size = 1, colour = "#5a4a8a") +
  scale_x_continuous(trans = "log10") +
  labs(x = "Odds ratio (95% CI), log scale", y = NULL,
       title = "D  Sex-polarised zonation genes") + msp

grDevices::cairo_pdf(file.path(OUT, "Task11_waxman_dhs.pdf"), width = 7.1, height = 5.2,
                     onefile = TRUE, family = "Arial")
print(patchwork::wrap_plots(pA, pB, pC, pD, nrow = 2))
grDevices::dev.off()

# ======================================================= 17. BOOKKEEPING
record("inventory", "genes in the universe matched to GENCODE vM23", nrow(uni), NA, NA, NA, NA, nrow(s7),
       sprintf("build of our gene models: %s; build of the public DHS: %s", BUILD_OURS, BUILD_PUBLIC))
record("inventory", "male-biased genes (adj.P < 0.05, logFC > 0)", sum(uni$bias == "male"), NA, NA, NA, NA, nrow(uni), NA)
record("inventory", "female-biased genes (adj.P < 0.05, logFC < 0)", sum(uni$bias == "female"), NA, NA, NA, NA, nrow(uni), NA)
record("inventory", "sex-polarised zonation genes in the universe", sum(uni$zonation), NA, NA, NA, NA, nrow(sel), NA)

all_stats <- do.call(rbind, stats_rows)
all_stats$flank_bp <- FLANK
w(all_stats, "all_statistics.csv")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat(sprintf("\nWrote %d files to %s\n", length(list.files(OUT)), OUT))
