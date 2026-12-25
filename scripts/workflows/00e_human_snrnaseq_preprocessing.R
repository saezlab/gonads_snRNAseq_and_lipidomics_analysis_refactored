################################################################################
# Workflow 00E: Human liver snRNA-seq (GSE210077) preprocessing and mouse comparison
################################################################################
#
# Processes the Rahman et al. single-centre human liver cohort from raw per-sample matrices to hepatocytes, zones and donor x zone pseudobulks, resolves mouse-human orthologues, then fits the per-donor sex contrasts and the mouse comparison.
#
# Named outputs (written under the cohort's own directory):
#   - human_rahman_zone_pseudobulk.rds
#   - human_rahman_orthologs_resolved.csv
#   - human_rahman_cells.csv.gz
#   - human_rahman_samples.csv
#   - human_rahman_fitted_donors.csv
#
# Provenance. Added to the repository on 2026-12-07. This is the producer of the
# collaborator handoff recorded under `5_human_snrnaseq/` in
# docs/provenance/james_cohort_inputs_20261204.csv, whose byte sizes and SHA-256
# sums the repository already tracks. Until now the repository held those outputs
# but not the code that generates them.
#
# Runtime status. This script was written for, and run in, the original HPC
# environment: it expects raw alignment output, the cohort metadata workbooks and
# absolute project paths that are not part of this repository, and it is not wired
# into the public replay pipeline. Public reruns continue to start from the shipped
# CSV/RDS inputs. It is published here for transparency of method, not as a
# turnkey entry point, and its body is unmodified from the version that produced
# the manuscript results.
#
# Original filename: preprocessing_04_human_snrnaseq.R
################################################################################

### 4.0 Human liver snRNA-seq (GSE210077) - hepatocyte zonation, differential ###
###     expression, and the mouse comparison                                 ###
#
# A single-centre, single-protocol human cohort: 10x 3' v3.1 single-NUCLEUS
# RNA-seq of 40 liver samples (Liver-1 ... Liver-41, no Liver-12), CellRanger
# counts against GRCh38, deposited as per-sample MTX/TSV triplets.
#
#   Rahman RU, Epstein ET, Murphy S, Amir-Zilberstein L, et al.
#   Single-cell transcriptomics reveals the impact of sex and age in the
#   healthy human liver. JHEP Rep 2026 May;8(5):101773.  PMID 41990579
#   Watson BR, Paul B, Rahman RU, et al. Nat Commun 2025;16:319. PMID 39747812
#
# Why this cohort: one protocol, one centre, near-balanced sexes. Sex therefore
# cannot be aliased with suspension type or with study, so a sex coefficient
# needs no adjustment and a null sex result cannot be blamed on either. The
# price is breadth - one centre, mostly one ancestry, surgical excess tissue -
# so this is a well-conditioned cohort rather than a representative one.
#
# PART I   (sections 1-5)  raw matrices -> hepatocytes -> zones -> pseudobulks
# PART II  (sections 6-7)  mouse tables, orthologs, donor ages
# PART III (sections 8-11) per run: limma, mouse comparison, signature scores
# PART IV  (section 12)    the runs side by side
#
# NOTHING IS INHERITED FROM THE DEPOSIT EXCEPT COUNTS. The deposit carries raw
# CellRanger output: no QC, no ambient correction, no doublet calls, no cell
# type labels. Hepatocytes are identified here, and zonation is scored with the
# same UCell procedure used for the mouse cohorts, so the human and mouse calls
# are produced by identical code rather than by someone else's annotation.
#
# UCell ranks genes WITHIN each cell, so its scores are unchanged by library
# size normalisation and identical whether computed per sample or on everything
# at once. That is what makes per-sample processing exact rather than
# approximate. The only global steps are the marker detection filter and the
# standardisation of the two zonation scores, both done across all hepatocytes
# after the per-sample pass.
#
# RUNS STANDALONE.

## ---- paths and constants ----------------------------------------------------
# raw_dir holds the extracted GSE210077_RAW.tar, i.e. files named
#   GSM<id>_<lib>_barcodes.tsv.gz / _features.tsv.gz / _matrix.mtx.gz
## ---- paths ---------------------------------------------------------------
## Both roots are overridable, so this script runs outside DKFZ unchanged:
##   DO_ROOT=/your/path FCGL_ROOT=/your/path Rscript <this script>
DO_ROOT   <- Sys.getenv("DO_ROOT",   "/omics/odcf/analysis/OE0538_projects/DO-0012")
FCGL_ROOT <- Sys.getenv("FCGL_ROOT", file.path(DO_ROOT, "fcgl_paper/misc/data"))
## ---------------------------------------------------------------------------

raw_dir  <- file.path(FCGL_ROOT, "human/rahman/raw")
soft_file<- file.path(FCGL_ROOT, "human/rahman/GSE210077_family.soft.gz")
out_dir  <- file.path(FCGL_ROOT, "human/rahman")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

f_cells <- file.path(out_dir, "human_rahman_cells.csv.gz")        # per-nucleus calls
f_zpb   <- file.path(out_dir, "human_rahman_zone_pseudobulk.rds") # donor x zone counts
cache_dir <- file.path(out_dir, "hep_cache")                 # per-sample hepatocytes
rebuild <- !all(file.exists(f_cells, f_zpb))   # set TRUE to force PART I
# NOTE: rebuild is TRUE only when f_cells or f_zpb is missing. Changing any
# PART I constant below (KEEP_DISEASE, the QC thresholds, the marker lists,
# HEP_CUT) has no effect while those cached outputs exist: delete them (or set
# rebuild <- TRUE) to recompute. The per-sample cache in hep_cache/ is then
# invalidated automatically by its settings stamp (section 3).

# Only non-diseased donors enter the analysis; the series also contains
# fibrotic livers from the companion spatial paper. The submission batches use
# different words for the same thing - the 2022 samples say "Healthy", the 2024
# ones "Normal" - so both are accepted. Section 1 prints every value it finds
# before filtering, which is where a third spelling would show up.
KEEP_DISEASE <- c("normal", "healthy")

# Nucleus QC. Single-nucleus libraries have low mitochondrial content by
# construction, so a high mito fraction marks cytoplasmic carry-over rather
# than a dying cell, and the cut is therefore tighter than a whole-cell one.
# (Takes effect only when PART I runs - see the note on `rebuild` above.)
MIN_GENES <- 500L
MIN_UMI   <- 1000L
MAX_MITO  <- 0.05

# Hepatocyte call. Both scores are computed on every nucleus and the call is
# made on their difference, so a nucleus must be hepatocyte-like AND not
# non-parenchymal. That second half matters here: ambient RNA in liver is
# overwhelmingly hepatocyte transcript, which inflates the hepatocyte score of
# every nucleus in the library, so a one-sided cut would sweep in NPCs.
HEP_MARKERS <- c("ALB","CPS1","TTR","APOA2","HP","SERPINA1","APOC3","TF",
                 "FGA","FGB","FGG","APOB","HNF4A","ASGR1","TAT","ACSM2A")
NPC_MARKERS <- c("PTPRC","FLT1","PECAM1","STAB2","CD163","MARCO","LYZ","CD5L",
                 "KRT19","EPCAM","SOX9","DCN","COL1A1","COL3A1","RELN","LRAT",
                 "CD3E","NKG7","MS4A1","VWF","CLEC4G","CALCRL")
HEP_CUT <- 0      # on standardised hepatocyte minus NPC score

# Age cohorts as (min, max) on the donor's age band. A banded donor is kept only
# when the WHOLE band sits inside the range, so "41-50" falls in the younger band,
# "51-60" the older band, and no donor can fall on both sides. age_gt50 holds
# 11 women and 11 men, better balanced than age_le50 (9 women, 4 men). It is an
# AGE band, not a menopausal group - the deposit records no menopausal status -
# so treat it as "older donors", among whom the women are predominantly
# post-menopausal, rather than as a post-menopausal cohort.
AGE_SETTINGS       <- list(age_le50 = c(min = 0L,   max = 50L),
                           age_gt50 = c(min = 51L,  max = 200L),
                           all_ages = c(min = 0L,   max = 200L))
MIN_CELLS_SETTINGS <- c(20L, 50L)
MOUSE_SIG_T <- 5.4          # the manuscript's threshold for calling a gene biased

## ---- mouse inputs -----------------------------------------------------------
# Table S3: per-gene t by contrast and cell type. The gonadal column is Testes
# vs Ovaries in hepatocytes (+ = testes); the chromosomal one (XY vs XX) is the
# specificity control. Both sit in the B-K block, which the column audit found
# correct; the sign-inverted columns are L-Z and are not used.
tableS3_file <- file.path(out_dir, "TableS3.csv")
s3_gonadal_col     <- "Testes vs Ovaries_tval_Hepatocytes"
s3_chromosomal_col <- "XY vs XX_tval_Hepatocytes"

# Table S10: a mouse counterpart for each of the seven human contrasts. Signs
# checked against markers: portal_vs_Central is +218 for Cyp2f2 and -89 for
# Cyp2e1 (+ = portal); testes_vs_ova is +9.6 for Elovl3 and -63 for Cyp2b9
# (+ = male). The interaction is the exception - S10 parameterises it as
# (PT-CT)-(PO-CO) while the fit below uses (M.PC-F.PC)-(M.PP-F.PP), its
# negative - so it is flipped on import.
tableS10_file <- file.path(out_dir, "TableS10.csv")
S10_MAP <- list(
  zonation      = list(col = "portal_vs_Central",             sign =  1),
  sex_overall   = list(col = "testes_vs_ova",                  sign =  1),
  zonation_in_f = list(col = "portalova_vs_centralova",        sign =  1),
  zonation_in_m = list(col = "portaltestes_vs_centraltestes",  sign =  1),
  sex_in_pc     = list(col = "centraltestes_vs_centralova",    sign =  1),
  sex_in_pp     = list(col = "portaltestes_vs_portalova",      sign =  1),
  interaction   = list(col = "testes_effect_zonation",         sign = -1))

tableS8_file  <- file.path(out_dir, "TableS8.csv")    # Figure 3 network
tableS14_file <- file.path(out_dir, "TableS14.csv")   # Figures 4-5 networks

## ---- shared helpers ---------------------------------------------------------
# Sex-chromosome genes dominate any human sex contrast and are not what a
# conservation claim is about. The X-linked genes that ESCAPE X-inactivation
# matter as much and are easy to miss because their symbols look autosomal.
X_ESCAPE <- c("KDM5C","ZFX","ZRSR2","PUDP","HDHD1","EDA","OPHN1","JPX","FTX",
              "KDM6A","EIF1AX","DDX3X","USP9X","STS","RPS4X","SMC1A","CA5B",
              "TXLNG","ARSD","ARSL","ARSE","PRKX","NLGN4X","TBL1X","ZBED1",
              "CD99","SHOX","ASMTL","P2RY8","AKAP17A","GTPBP6","PLCXD1","DHRSX",
              "ZFX-AS1","XIST","TSIX")
Y_GENES  <- c("USP9Y","DDX3Y","UTY","KDM5D","EIF1AY","RPS4Y1","RPS4Y2","NLGN4Y",
              "PRKY","TBL1Y","ZFY","TXLNGY","PCDH11Y","TMSB4Y","AMELY","SRY")
is_sex_linked <- function(sym)
  grepl("Y$|^TTTY|^LINC00278$|^ZFY|^UTY$|^PRKY$|^TBL1Y$", sym) |
  sym %in% X_ESCAPE | sym %in% Y_GENES

PAL_SEX <- c(female = "#FF0000", male = "#5771CF")
pal  <- colorRampPalette(c("#2166AC", "#92C5DE", "white", "#F4A582", "#B2182B"))(101)
tcol <- function(x, lim) pal[1 + round(100 * (pmin(pmax(x, -lim), lim) + lim) / (2 * lim))]
star <- function(q) ifelse(is.na(q), "", ifelse(q < 0.001, "***",
                    ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", ""))))

# The streaming packages are required only when PART I will actually run, so
# the analysis half can be re-run anywhere the pseudobulks can be read.
need <- c("edgeR", "limma", if (rebuild) c("Matrix", "UCell"))
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("missing packages: ", paste(miss, collapse = ", "),
                       "\n  BiocManager::install(c(",
                       paste(sprintf('"%s"', miss), collapse = ", "), "))")
if (!requireNamespace("babelgene", quietly = TRUE) &&
    !requireNamespace("homologene", quietly = TRUE))
  message("NOTE: no babelgene/homologene - orthologs fall back to symbol matching.\n",
          "      install.packages('babelgene') is the one-line fix and works offline.")

################################################################################
##            PART I - matrices to hepatocytes to zones to pseudobulks        ##
################################################################################

if (rebuild) {
library(Matrix); library(UCell)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

## ======================== 1. Samples and their metadata ======================
#
# Sex, age band and disease state are per-sample characteristics in the SOFT
# family file, so no table has to be transcribed. Age is banded by decade,
# which is handled in section 6 by requiring the UPPER bound to clear the
# cutoff rather than by taking a midpoint.
parse_soft <- function(f) {
  ln <- readLines(gzfile(f), warn = FALSE)
  gsm <- sub("^\\^SAMPLE = ", "", ln[grepl("^\\^SAMPLE = ", ln)])
  out <- data.frame(gsm = gsm, title = NA_character_, sex = NA_character_,
                    age = NA_character_, disease = NA_character_,
                    stringsAsFactors = FALSE)
  cur <- 0L
  for (l in ln) {
    if (grepl("^\\^SAMPLE = ", l)) { cur <- cur + 1L; next }
    if (cur == 0L) next
    if (grepl("^!Sample_title", l))
      out$title[cur] <- trimws(sub("^[^=]*= *", "", l))
    if (grepl("^!Sample_characteristics_ch1", l)) {
      v <- trimws(sub("^[^=]*= *", "", l))
      k <- tolower(trimws(sub(":.*$", "", v))); x <- trimws(sub("^[^:]*: *", "", v))
      if (k == "sex")           out$sex[cur]     <- tolower(x)
      if (k == "age")           out$age[cur]     <- x
      if (k == "disease state") out$disease[cur] <- tolower(x)
    }
  }
  out
}
stopifnot(file.exists(soft_file))
samples <- parse_soft(soft_file)
samples$sex <- ifelse(samples$sex %in% c("f","female"), "female",
               ifelse(samples$sex %in% c("m","male"),   "male", NA_character_))

cat("=============== samples in the deposit ===============\n")
cat("records: ", nrow(samples), "\n", sep = "")
print(table(samples$disease, samples$sex, useNA = "ifany"))

# Locate the triplet for each GSM. CellRanger names them
# <GSM>_<library>_{barcodes,features,matrix}.*, so the GSM prefix is the key.
trip <- function(gsm, what) {
  f <- list.files(raw_dir, pattern = paste0("^", gsm, "_.*", what), full.names = TRUE)
  if (length(f) != 1L) NA_character_ else f
}
samples$f_bc  <- vapply(samples$gsm, trip, "", what = "barcodes\\.tsv(\\.gz)?$")
samples$f_ft  <- vapply(samples$gsm, trip, "", what = "features\\.tsv(\\.gz)?$")
samples$f_mtx <- vapply(samples$gsm, trip, "", what = "matrix\\.mtx(\\.gz)?$")

keep <- !is.na(samples$sex) & !is.na(samples$f_mtx) &
        (is.na(samples$disease) | samples$disease %in% KEEP_DISEASE)
cat("\nretained: ", sum(keep), " of ", nrow(samples),
    "  (sex known, files present, disease state '",
    paste(KEEP_DISEASE, collapse = "' or '"), "')\n", sep = "")
if (any(!keep)) {
  cat("dropped:\n")
  print(samples[!keep, c("gsm","title","sex","age","disease")], row.names = FALSE)
}
if (sum(keep) < 4)
  stop("only ", sum(keep), " samples retained. Disease states found in the SOFT ",
       "file: ", paste(sprintf("'%s'", sort(unique(samples$disease))), collapse = ", "),
       "; KEEP_DISEASE is set to ",
       paste(sprintf("'%s'", KEEP_DISEASE), collapse = ", "),
       ".\n  Sex values found: ",
       paste(sprintf("'%s'", sort(unique(samples$sex))), collapse = ", "),
       "\n  Samples with no matrix file: ", sum(is.na(samples$f_mtx)))
samples <- samples[keep, ]
cat("\nsex x age band:\n"); print(table(samples$age, samples$sex))
write.csv(samples[c("gsm","title","sex","age","disease")],
          file.path(out_dir, "human_rahman_samples.csv"), row.names = FALSE)

## =================== 2. Gene space shared by every sample ====================
#
# Samples were deposited in three batches against two different references -
# the 10x filtered GRCh38 build (36,601 features) and a full GENCODE annotation
# (62,696) - so the feature files are reconciled rather than assumed identical.
#
# The reconciliation is on ENSEMBL GENE ID, not on symbol. Symbols are renamed
# between annotation releases and the same symbol can appear on several rows,
# so make.unique() assigns ".1"/".2" suffixes in an order that depends on the
# reference; intersecting symbols therefore discards thousands of genes that
# are present in both files under the same Ensembl ID. Both intersections are
# reported below so the cost of the wrong choice stays visible.
#
# Row names come from the LARGEST feature file, whose annotation is the more
# recent of the two, because the ortholog tables downstream are keyed on current
# symbols. Uniquification happens once, after the intersection, so every sample
# ends up with identical row names.
read_features <- function(f) {
  v <- read.delim(f, header = FALSE, stringsAsFactors = FALSE)
  data.frame(ens = sub("\\.\\d+$", "", v[[1]]),            # drop version suffix
             sym = if (ncol(v) >= 2) v[[2]] else v[[1]],
             stringsAsFactors = FALSE)
}
message("\nreading feature files ...")
featlist <- lapply(samples$f_ft, read_features)
n_feat <- vapply(featlist, nrow, 0L)
dup_ens <- vapply(featlist, function(d) sum(duplicated(d$ens)), 0L)
if (any(dup_ens > 0L))
  message("  duplicated Ensembl IDs within a feature file (first row kept): ",
          paste(range(dup_ens[dup_ens > 0L]), collapse = " - "))

common_ens <- Reduce(intersect, lapply(featlist, `[[`, "ens"))
by_symbol  <- length(Reduce(intersect, lapply(featlist, function(d) unique(d$sym))))
cat("features per sample: ", paste(range(n_feat), collapse = " - "),
    "\nshared by all: ", length(common_ens), " on Ensembl ID",
    " (", by_symbol, " on symbol - the difference is annotation drift, not biology)\n", sep = "")
if (length(unique(n_feat)) > 1L)
  message("  feature files differ between samples - using the Ensembl intersection")
stopifnot(length(common_ens) > 10000)

ref     <- which.max(n_feat)
sym_ref <- featlist[[ref]]$sym[match(common_ens, featlist[[ref]]$ens)]
common  <- make.unique(ifelse(is.na(sym_ref) | !nzchar(sym_ref), common_ens, sym_ref))
# Per-sample row index into the shared gene set, resolved once rather than per
# read: feat_idx[[i]][k] is the row of sample i holding common_ens[k].
feat_idx <- lapply(featlist, function(d) match(common_ens, d$ens))
stopifnot(!anyNA(unlist(feat_idx)))
mito <- grepl("^MT-", common)
cat("genes carried forward: ", length(common), " | mitochondrial: ", sum(mito), "\n", sep = "")

## ============ 3. Pass A - QC, hepatocyte calling, marker detection ===========
#
# One sample at a time: read, QC, score, call, cache the hepatocyte submatrix.
# Caching keeps PART I to a single read of the 3.6 Gb deposit while still
# allowing the marker detection filter, which is global, to be applied before
# zonation is scored.
hep_markers <- intersect(HEP_MARKERS, common)
npc_markers <- intersect(NPC_MARKERS, common)
cat("\nhepatocyte markers present: ", length(hep_markers), " of ", length(HEP_MARKERS),
    " | NPC markers: ", length(npc_markers), " of ", length(NPC_MARKERS), "\n", sep = "")
stopifnot(length(hep_markers) >= 5, length(npc_markers) >= 5)

## Human zonation landmark genes.
##
## Yakubovsky et al. 2026 (Nature, doi:10.1038/s41586-026-10377-y), Methods,
## "Human portal-central axis spot annotation": the 20 genes most correlated
## and most anticorrelated with CYP2E1 across Visium spots of healthy live-donor
## liver. Human markers rather than an ortholog mapping of the mouse panel,
## because human zonation is pericentrally shifted and carrying the mouse panel
## across would misplace cells undetectably.
##
## Visium spots are multicellular, so the periportal set carries markers of the
## periportal REGION rather than of periportal hepatocytes - CCL21 (lymphatic
## endothelium), MGP, FBLN1, PTGDS, C7, A2M (stellate/fibroblast/endothelial),
## AQP1 (cholangiocyte/endothelial) - and ALB and SERPINA1 sit near ceiling in
## a pure hepatocyte compartment. The 5-95% detection filter below, the same
## one used in the mouse scripts, strips exactly that class; which genes it
## drops is written out rather than assumed.
pc_markers_all <- c("CYP3A4","ADH1B","CYP1A2","CYP2E1","APOA2","APOC1","ADH4",
                    "ADH1A","APOH","AMBP","GSTA2","ADH1C","SLCO1B3","AOX1",
                    "APOA5","DCXR","RBP4","OAT","CYP2C19","GC")
pp_markers_all <- c("SERPINA1","APOA1","ALB","C7","NNMT","HAMP","ALDOB","ASS1",
                    "CYP2A7","MGP","A2M","FXYD2","CCL21","HAL","IGFBP2","SDS",
                    "AQP1","CYP2A6","FBLN1","PTGDS")
stopifnot(length(intersect(pc_markers_all, pp_markers_all)) == 0)
pc_all <- intersect(pc_markers_all, common); pp_all <- intersect(pp_markers_all, common)

use_dbl <- requireNamespace("scDblFinder", quietly = TRUE)
if (!use_dbl) message("\nNOTE: scDblFinder not installed - doublets are not removed.\n",
                      "      A hepatocyte/NPC doublet scores as a hepatocyte, so this\n",
                      "      inflates the hepatocyte compartment with mixed profiles.")

# Pass A is the expensive step: each sample's matrix holds over a million
# barcodes, so a run that dies or is cancelled part way would otherwise throw
# away every sample it had already done. Each sample is therefore cached as it
# completes and reused on the next run, which makes pass A resumable sample by
# sample rather than all-or-nothing.
#
# The cache is keyed on the settings that produced it. Change a QC threshold,
# the hepatocyte cut, the marker lists, the doublet setting or the gene space,
# and every cache entry is invalidated and recomputed - so a stale cache cannot
# silently survive a change of mind about any of them.
cache_stamp <- list(min_genes = MIN_GENES, min_umi = MIN_UMI, max_mito = MAX_MITO,
                    hep_cut = HEP_CUT, hep_markers = hep_markers,
                    npc_markers = npc_markers, doublets = use_dbl,
                    n_genes = length(common))
cache_file <- function(sid) file.path(cache_dir, paste0(sid, ".rds"))
read_cache <- function(sid) {
  f <- cache_file(sid); if (!file.exists(f)) return(NULL)
  o <- try(readRDS(f), silent = TRUE)
  if (inherits(o, "try-error") || !is.list(o) || !all(c("info", "stamp") %in% names(o)))
    return(NULL)
  if (!identical(o$stamp, cache_stamp)) return(NULL)
  o
}

cellinfo <- list(); det_pc <- det_pp <- NULL; n_hep_total <- 0L
n_reused <- 0L
message("\npass A - QC and hepatocyte calling, ", nrow(samples), " samples ...")
for (i in seq_len(nrow(samples))) {
  sid <- samples$title[i]

  cached <- read_cache(sid)
  if (!is.null(cached)) {
    n_reused <- n_reused + 1L
    if (isTRUE(cached$skipped)) {
      message(sprintf("  %-10s cached: skipped at QC under these settings", sid)); next
    }
    cellinfo[[sid]] <- cached$info
    H <- cached$H
    n_hep_total <- n_hep_total + ncol(H)
    d <- function(g) Matrix::rowSums(H[g, , drop = FALSE] > 0)
    det_pc <- if (is.null(det_pc)) d(pc_all) else det_pc + d(pc_all)
    det_pp <- if (is.null(det_pp)) d(pp_all) else det_pp + d(pp_all)
    message(sprintf("  %-10s cached: %6d hepatocytes of %6d nuclei", sid,
                    ncol(H), nrow(cached$info)))
    rm(H, cached); gc(verbose = FALSE)
    next
  }

  M <- readMM(samples$f_mtx[i])
  colnames(M) <- paste0(sid, "_", readLines(gzfile(samples$f_bc[i]), warn = FALSE))
  # Subset by row POSITION, since this sample's own row order is what the
  # matrix is in; names are applied afterwards and are the shared ones.
  M <- as(M[feat_idx[[i]], , drop = FALSE], "CsparseMatrix")
  rownames(M) <- common

  n_umi   <- Matrix::colSums(M)
  n_gene  <- Matrix::colSums(M > 0)
  mitofr  <- if (any(mito)) Matrix::colSums(M[mito, , drop = FALSE]) / pmax(n_umi, 1)
             else rep(0, ncol(M))
  pass_g <- n_gene >= MIN_GENES; pass_u <- n_umi >= MIN_UMI; pass_m <- mitofr <= MAX_MITO
  ok <- pass_g & pass_u & pass_m
  if (sum(ok) < 50) {
    # Losing a donor silently is worse than losing one loudly. Report which
    # criterion emptied the sample and what its best barcodes look like, so a
    # shallow library, an already-filtered matrix and a mitochondrial outlier
    # are distinguishable without re-reading a 3 Gb file.
    top <- order(n_umi, decreasing = TRUE)[seq_len(min(2000L, length(n_umi)))]
    message(sprintf(paste0(
      "  %-10s only %d of %d barcodes pass QC - SKIPPED\n",
      "             passing each test alone: genes>=%d %d | UMI>=%d %d | mito<=%.2f %d\n",
      "             best 2000 barcodes by UMI: median genes %d, median UMI %d, median mito %.3f"),
      sid, sum(ok), length(ok), MIN_GENES, sum(pass_g), MIN_UMI, sum(pass_u),
      MAX_MITO, sum(pass_m), as.integer(median(n_gene[top])),
      as.integer(median(n_umi[top])), median(mitofr[top])))
    # Record the skip too, so a resumed run does not re-read a 1.2 million
    # barcode matrix only to reject it again. Changing a threshold changes the
    # stamp, which retries it.
    saveRDS(list(info = NULL, skipped = TRUE, stamp = cache_stamp), cache_file(sid))
    next
  }
  M <- M[, ok, drop = FALSE]

  dbl <- rep(FALSE, ncol(M))
  if (use_dbl) {
    # verbose = FALSE: it otherwise prints eight lines of training progress per
    # sample, which buries the per-sample QC summary this loop is reporting.
    sce <- try(suppressMessages(scDblFinder::scDblFinder(
                 SingleCellExperiment::SingleCellExperiment(list(counts = M)),
                 verbose = FALSE)), silent = TRUE)
    if (!inherits(sce, "try-error")) dbl <- sce$scDblFinder.class == "doublet"
  }

  # maxRank per sample for the CALL, which is a comparison of two scores within
  # the same nucleus and so is insensitive to it. The zonation score in pass B,
  # which is quantitative and must match the mouse procedure, uses one global
  # value instead.
  mr <- max(1000L, as.integer(round(stats::median(Matrix::colSums(M > 0)))))
  sc <- ScoreSignatures_UCell(M, features = list(HEP = hep_markers, NPC = npc_markers),
                              maxRank = mr, ncores = 1)
  sc <- sc[match(colnames(M), rownames(sc)), , drop = FALSE]
  z  <- function(x) (x - mean(x)) / stats::sd(x)
  hep_score <- z(sc[, "HEP_UCell"]) - z(sc[, "NPC_UCell"])
  is_hep <- hep_score > HEP_CUT & !dbl

  cellinfo[[sid]] <- data.frame(
    cell_id = colnames(M), donor_id = sid, sex = samples$sex[i], age = samples$age[i],
    n_umi = n_umi[ok], n_gene = n_gene[ok], mito_frac = as.numeric(mitofr)[ok],
    doublet = dbl, hep_ucell = sc[, "HEP_UCell"], npc_ucell = sc[, "NPC_UCell"],
    hep_score = hep_score, is_hep = is_hep, stringsAsFactors = FALSE)

  H <- M[, is_hep, drop = FALSE]
  saveRDS(list(H = H, info = cellinfo[[sid]], skipped = FALSE, stamp = cache_stamp),
          cache_file(sid))
  n_hep_total <- n_hep_total + ncol(H)
  d <- function(g) Matrix::rowSums(H[g, , drop = FALSE] > 0)
  det_pc <- if (is.null(det_pc)) d(pc_all) else det_pc + d(pc_all)
  det_pp <- if (is.null(det_pp)) d(pp_all) else det_pp + d(pp_all)
  message(sprintf("  %-10s %6d nuclei -> %6d pass QC -> %6d hepatocytes (%.0f%%)%s",
                  sid, length(ok), ncol(M), ncol(H), 100 * mean(is_hep),
                  if (use_dbl) sprintf("  [%d doublets]", sum(dbl)) else ""))
  rm(M, H); gc(verbose = FALSE)
}
cells <- do.call(rbind, cellinfo)
con <- gzfile(f_cells, "w"); write.csv(cells, con, row.names = FALSE); close(con)

cat("\n=============== hepatocyte compartment ===============\n")
cat("nuclei passing QC: ", nrow(cells), " | called hepatocyte: ", n_hep_total,
    " (", round(100 * n_hep_total / nrow(cells), 1), "%)\n", sep = "")
cat("\nhepatocyte fraction per donor:\n")
print(summary(tapply(cells$is_hep, cells$donor_id, mean)))
# If the call is working, the markers it was built from separate sharply and
# the two groups differ in complexity the way nuclei of these types do.
cat("\nmedian UCell score by call:\n")
print(round(rbind(HEP = tapply(cells$hep_ucell, cells$is_hep, median),
                  NPC = tapply(cells$npc_ucell, cells$is_hep, median)), 3))
cat("\nmedian genes detected by call:\n")
print(round(tapply(cells$n_gene, cells$is_hep, median)))

## ================= 4. Marker filtering, then pass B - zonation ===============

detection_table <- data.frame(
  gene = c(pc_all, pp_all),
  detection = c(det_pc, det_pp) / max(1L, n_hep_total),
  zone = rep(c("Pericentral", "Periportal"), c(length(pc_all), length(pp_all))),
  stringsAsFactors = FALSE)
detection_table$kept <- detection_table$detection >= 0.05 & detection_table$detection <= 0.95
detection_table <- detection_table[order(detection_table$zone, -detection_table$detection), ]
write.csv(detection_table, file.path(out_dir, "human_rahman_marker_detection.csv"), row.names = FALSE)
pc_markers <- detection_table$gene[detection_table$zone == "Pericentral" & detection_table$kept]
pp_markers <- detection_table$gene[detection_table$zone == "Periportal"  & detection_table$kept]
cat("\n=============== zonation markers ===============\n")
print(detection_table, row.names = FALSE, digits = 3)
cat("\nused: ", length(pc_markers), " pericentral, ", length(pp_markers), " periportal\ndropped: ",
    paste(detection_table$gene[!detection_table$kept], collapse = ", "), "\n", sep = "")
stopifnot(length(pc_markers) >= 3, length(pp_markers) >= 3)

ucell_max_rank <- max(1000L, as.integer(round(stats::median(cells$n_gene[cells$is_hep]))))
cat("UCell maxRank for zonation: ", ucell_max_rank, "\n", sep = "")

if (n_reused) message("\npass A: ", n_reused, " of ", nrow(samples),
                      " samples reused from ", cache_dir,
                      " (delete that folder to force a full recompute)")
message("\npass B - zonation scoring ...")
PC_U <- PP_U <- itz <- numeric(0); nm <- character(0)
# number of pericentral / periportal zonation markers detected per hepatocyte
n_pc_markers_detected <- n_pp_markers_detected <- integer(0)
for (sid in names(cellinfo)) {
  H <- readRDS(cache_file(sid))$H
  if (ncol(H) < 5) next
  sc <- ScoreSignatures_UCell(H, features = list(PC = pc_markers, PP = pp_markers),
                              maxRank = ucell_max_rank, ncores = 1)
  sc <- sc[match(colnames(H), rownames(sc)), , drop = FALSE]
  PC_U <- c(PC_U, sc[, "PC_UCell"]); PP_U <- c(PP_U, sc[, "PP_UCell"])
  nm   <- c(nm, colnames(H))
  # the published ratio score, for an independent cross-check: summed
  # periportal over summed periportal + pericentral. High = periportal, so it
  # runs OPPOSITE to the UCell difference below.
  tot <- Matrix::colSums(H); tot[tot == 0] <- NA_real_
  spc <- Matrix::colSums(H[pc_markers, , drop = FALSE]) / tot
  spp <- Matrix::colSums(H[pp_markers, , drop = FALSE]) / tot
  itz <- c(itz, spp / (spp + spc))
  n_pc_markers_detected <- c(n_pc_markers_detected, Matrix::colSums(H[pc_markers, , drop = FALSE] > 0))
  n_pp_markers_detected <- c(n_pp_markers_detected, Matrix::colSums(H[pp_markers, , drop = FALSE] > 0))
  rm(H); gc(verbose = FALSE)
}

## ====================== 5. Assign, validate, pseudobulk ======================

# A nucleus with no marker signal at one pole cannot be placed and is left
# unassigned rather than pushed to an extreme. Standardise before subtracting so
# neither pole dominates through detection rate, over all hepatocytes.
scorable <- n_pc_markers_detected > 0 & n_pp_markers_detected > 0
st <- function(x) (x - base::mean(x)) / stats::sd(x)
zscore <- st(PC_U) - st(PP_U)
zscore[!scorable] <- NA_real_
# One global cut applied identically to every donor. A per-donor cut would force
# equal zone proportions in each donor and make between-donor comparison
# untestable. Zero is the natural cut on a standardised difference.
ztype <- ifelse(is.na(zscore), NA_character_,
                ifelse(zscore > 0, "Pericentral", "Periportal"))

cat("\n=============== zonation assignment ===============\n")
cat("scorable: ", sum(scorable), " / ", length(scorable), " (",
    round(100 * mean(scorable), 1), "%)\n", sep = "")
cat("pericentral : periportal = ",
    round(sum(ztype == "Pericentral", na.rm = TRUE) /
          sum(ztype == "Periportal", na.rm = TRUE), 2), " : 1\n", sep = "")
ok <- scorable & !is.na(itz)
cat("Spearman(UCell PC-PP, published PP fraction) = ",
    round(cor(zscore[ok], itz[ok], method = "spearman"), 3),
    "   (negative is agreement)\n", sep = "")

mi <- match(nm, cells$cell_id)
cells$zonation_score <- NA_real_;  cells$zonation_score[mi] <- zscore
cells$itz_pp_frac    <- NA_real_;  cells$itz_pp_frac[mi]    <- itz
cells$zonation_type  <- NA_character_; cells$zonation_type[mi] <- ztype
con <- gzfile(f_cells, "w"); write.csv(cells, con, row.names = FALSE); close(con)

# Donor x zone pseudobulk, summed raw counts.
grp_lab <- paste(cells$donor_id, cells$zonation_type, sep = "|")
grp_lab[is.na(cells$zonation_type)] <- NA_character_
names(grp_lab) <- cells$cell_id
lev <- sort(unique(grp_lab[!is.na(grp_lab)]))
zpb <- matrix(0, length(common), length(lev), dimnames = list(common, lev))
message("\nbuilding the donor x zone pseudobulk ...")
for (sid in names(cellinfo)) {
  H <- readRDS(cache_file(sid))$H
  g <- grp_lab[colnames(H)]
  for (lv in unique(g[!is.na(g)]))
    zpb[, lv] <- zpb[, lv] + Matrix::rowSums(H[, which(g == lv), drop = FALSE])
  rm(H); gc(verbose = FALSE)
}
parts <- strsplit(lev, "|", fixed = TRUE)
zmeta <- data.frame(
  group = lev,
  donor_id = vapply(parts, `[`, "", 1L),
  zonation_type = vapply(parts, `[`, "", 2L),
  n_cells = as.integer(table(grp_lab)[lev]), stringsAsFactors = FALSE)
zmeta$sex <- samples$sex[match(zmeta$donor_id, samples$title)]
zmeta$age <- samples$age[match(zmeta$donor_id, samples$title)]

cat("\npseudobulk: ", nrow(zpb), " genes x ", ncol(zpb), " donor x zone profiles\n", sep = "")
cat("cells per profile: "); print(summary(zmeta$n_cells))
cat("zone x sex (profiles):\n"); print(table(zmeta$zonation_type, zmeta$sex))

saveRDS(list(counts = zpb, meta = zmeta, samples = samples,
             markers = list(pericentral = pc_markers, periportal = pp_markers,
                            detection = detection_table, hepatocyte = hep_markers,
                            non_parenchymal = npc_markers,
                            source_paper = "Yakubovsky et al. Nature 2026 (10.1038/s41586-026-10377-y)"),
             qc = list(min_genes = MIN_GENES, min_umi = MIN_UMI, max_mito = MAX_MITO,
                       hep_cut = HEP_CUT, doublets_removed = use_dbl),
             maxRank = ucell_max_rank), f_zpb)
message("\nwritten to ", out_dir)

} else message("outputs present - skipping PART I (set rebuild <- TRUE to redo).")

################################################################################
##                 PART II - mouse tables, orthologs, donor ages              ##
################################################################################

library(edgeR); library(limma)

zobj    <- readRDS(f_zpb)
zcounts <- zobj$counts
zmeta   <- zobj$meta
donors  <- unique(zobj$samples[c("title", "sex", "age")])
names(donors)[1] <- "donor_id"
human_genes <- rownames(zcounts)

## ============================== 6. Donor ages ================================
#
# Ages are banded by decade in the deposit ("31-40"), so a donor is kept only
# when the UPPER bound is within the cutoff: "41-50" is kept, "45-55" would not
# be, because it cannot be placed on one side of the line. Exact ages, where
# present, are parsed as such.
age_bounds <- function(x) {
  s <- tolower(trimws(as.character(x)))
  s[s %in% c("na", "unknown", "", "nan")] <- NA_character_
  lo <- hi <- rep(NA_real_, length(s)); ok <- !is.na(s)
  rng <- ok & grepl("^[0-9]+\\s*[-‒–—]\\s*[0-9]+", s)
  if (any(rng)) {
    nm <- regmatches(s[rng], gregexpr("[0-9]+", s[rng]))
    lo[rng] <- vapply(nm, function(v) as.numeric(v[1]), 0)
    hi[rng] <- vapply(nm, function(v) as.numeric(v[2]), 0)
  }
  lt <- ok & !rng & grepl("^[<≤]\\s*[0-9]+", s)
  if (any(lt)) { lo[lt] <- 0; hi[lt] <- as.numeric(sub("^[^0-9]*([0-9]+).*$", "\\1", s[lt])) }
  gt <- ok & !rng & grepl("^[>≥]\\s*[0-9]+", s)
  if (any(gt)) { lo[gt] <- as.numeric(sub("^[^0-9]*([0-9]+).*$", "\\1", s[gt])); hi[gt] <- Inf }
  one <- ok & !rng & !lt & !gt & grepl("^[0-9]+", s)
  if (any(one)) { v <- as.numeric(sub("^([0-9]+).*$", "\\1", s[one])); lo[one] <- v; hi[one] <- v }
  data.frame(lo = lo, hi = hi)
}
ab <- age_bounds(donors$age)
donors$age_lo <- ab$lo; donors$age_hi <- ab$hi
cat("\n=============== donor ages ===============\n")
cat("exact ", sum(!is.na(donors$age_lo) & donors$age_lo == donors$age_hi),
    " | banded ", sum(!is.na(donors$age_lo) & donors$age_lo != donors$age_hi),
    " | unknown ", sum(is.na(donors$age_lo)), "\n", sep = "")
for (.n in names(AGE_SETTINGS)) {
  .r <- AGE_SETTINGS[[.n]]
  .k <- !is.na(donors$age_lo) & !is.na(donors$age_hi) &
        donors$age_lo >= .r[["min"]] & donors$age_hi <= .r[["max"]]
  cat(.n, " (", .r[["min"]], "-", .r[["max"]], "): kept ", sum(.k),
      ", straddling a bound ",
      sum(!is.na(donors$age_lo) & !.k &
          donors$age_hi >= .r[["min"]] & donors$age_lo <= .r[["max"]]), "\n", sep = "")
  print(table(donors$sex, .k))
}

## ====================== 7. Mouse tables and orthologs ========================

read_mouse <- function(path, label, needed, idcol) {
  if (!file.exists(path)) { message("no ", label, " at ", path, " - that block will be skipped"); return(NULL) }
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  names(d)[1] <- idcol
  m <- setdiff(needed, colnames(d))
  if (length(m)) { warning(label, " lacks: ", paste(m, collapse = ", ")); return(NULL) }
  cat("\n", label, ": ", nrow(d), " genes, ", ncol(d) - 1, " statistic columns\n", sep = "")
  d
}
s3  <- read_mouse(tableS3_file,  "Table S3",  c(s3_gonadal_col, s3_chromosomal_col), "ID")
s10 <- read_mouse(tableS10_file, "Table S10", vapply(S10_MAP, function(m) m$col, ""), "gene")

# The panels are read from the supplementary tables rather than transcribed, so
# they cannot drift from what the figures show. In Table S8 node2 is always the
# gene and node1 is a lipid species (which carries a bracket) or a TF; Table S14
# is already typed. A Table S14 gene can belong to more than one sex x zone
# network, in which case its s14_network label joins them, e.g. "OPC+TPC".
mouse_panel <- data.frame(mouse = character(), role = character(),
                          panel = character(), stringsAsFactors = FALSE)
s14_cat <- character(0)
if (file.exists(tableS8_file)) {
  s8 <- read.csv(tableS8_file, stringsAsFactors = FALSE)
  is_lipid <- grepl("(", s8$node1, fixed = TRUE)
  mouse_panel <- rbind(mouse_panel, data.frame(
    mouse = c(unique(s8$node2), unique(s8$node1[!is_lipid])),
    role  = c(rep("lipid-associated gene", length(unique(s8$node2))),
              rep("transcription factor",  length(unique(s8$node1[!is_lipid])))),
    panel = "Figure 3 (Table S8)", stringsAsFactors = FALSE))
} else warning("Table S8 not found at ", tableS8_file)
if (file.exists(tableS14_file)) {
  s14 <- read.csv(tableS14_file, stringsAsFactors = FALSE)
  gn <- unique(rbind(
    data.frame(gene = s14$node1, type = s14$node1_type, category = s14$category),
    data.frame(gene = s14$node2, type = s14$node2_type, category = s14$category)))
  gn <- unique(gn[gn$type %in% c("gene", "TF"), ])
  mouse_panel <- rbind(mouse_panel, data.frame(
    mouse = gn$gene,
    role  = ifelse(gn$type == "TF", "transcription factor", "lipid-associated gene"),
    panel = "Figures 4-5 (Table S14)", stringsAsFactors = FALSE))
  ncat <- tapply(gn$category, gn$gene, function(x) length(unique(x)))
  cat("Table S14 genes in more than one sex x zone network: ", sum(ncat > 1),
      " of ", length(ncat), "\n", sep = "")
  s14_cat <- tapply(gn$category, gn$gene, function(x) paste(sort(unique(x)), collapse = "+"))
} else warning("Table S14 not found at ", tableS14_file)
mouse_panel <- unique(mouse_panel)

# Sources in decreasing order of trust, each recording how the call was made.
# The panels contain rodent-specific paralogues (the Cyp2b/2c/2d/3a/4a clusters,
# the Mup family, Hsd3b5) with no one-to-one human ortholog; those must be
# reported as absent, not collapsed onto the nearest human family member.
resolve_orthologs <- function(ms) {
  res <- data.frame(mouse = ms, human = NA_character_, method = NA_character_,
                    n_human = NA_integer_, stringsAsFactors = FALSE)
  take <- function(res, map, label) {
    todo <- is.na(res$human)
    if (!any(todo) || is.null(map) || !nrow(map)) return(res)
    n <- tapply(map$human, map$mouse, function(x) length(unique(x)))
    i <- match(res$mouse, names(n))
    fill <- is.na(res$n_human) & !is.na(i)
    res$n_human[fill] <- as.integer(n[i][fill])
    ok <- todo & !is.na(i) & !is.na(n[i]) & n[i] == 1
    res$human[ok]  <- map$human[match(res$mouse[ok], map$mouse)]
    res$method[ok] <- label
    message("  orthologs: ", label, " resolved ", sum(ok))
    res
  }
  f <- file.path(out_dir, "mouse_human_orthologs.tsv")
  if (file.exists(f)) {
    tb <- read.delim(f, stringsAsFactors = FALSE)
    if (all(c("mouse_symbol", "human_symbol") %in% colnames(tb)))
      res <- take(res, data.frame(mouse = tb$mouse_symbol, human = tb$human_symbol),
                  "supplied table")
  }
  if (any(is.na(res$human)) && requireNamespace("babelgene", quietly = TRUE)) {
    # human = FALSE because the INPUT symbols are mouse; TRUE would ask
    # babelgene to read Cyp2b9 as a human symbol and return nothing.
    ob <- try(babelgene::orthologs(genes = res$mouse[is.na(res$human)],
                                   species = "mouse", human = FALSE), silent = TRUE)
    if (!inherits(ob, "try-error") && nrow(ob))
      res <- take(res, data.frame(mouse = ob$symbol, human = ob$human_symbol), "babelgene 1:1")
  }
  if (any(is.na(res$human)) && requireNamespace("homologene", quietly = TRUE)) {
    hg <- try(homologene::homologene(res$mouse[is.na(res$human)], inTax = 10090,
                                     outTax = 9606), silent = TRUE)
    if (!inherits(hg, "try-error") && nrow(hg))
      res <- take(res, data.frame(mouse = hg[[1]], human = hg[[2]]), "homologene 1:1")
  }
  # Last resort, accepted only when the uppercased symbol is itself a gene in
  # this dataset - which is what stops Cyp2b9 -> "CYP2B9" being invented. Still
  # flagged, because symbol identity is not evidence of orthology.
  todo <- is.na(res$human)
  if (any(todo)) {
    up <- toupper(res$mouse[todo]); ok <- up %in% human_genes
    res$human[which(todo)[ok]]  <- up[ok]
    res$method[which(todo)[ok]] <- "symbol match (unverified)"
    message("  orthologs: symbol match resolved ", sum(ok))
  }
  res$in_data <- !is.na(res$human) & res$human %in% human_genes
  res
}

universe <- unique(c(mouse_panel$mouse, if (!is.null(s3)) s3$ID, if (!is.null(s10)) s10$gene))
message("\nresolving orthologs for ", length(universe), " mouse genes ...")
orth <- resolve_orthologs(universe)

# n_human == 1 only establishes that a MOUSE gene maps to one human gene. The
# reverse is where the rodent expansions live: eight Cyp2d genes map to CYP2D6,
# five Cyp2b genes to CYP2B6. Without this check they all pass as one-to-one and
# the same human gene is compared against several mouse statistics. The
# collision set is computed over the WHOLE universe, not the panel.
collisions <- local({ tb <- table(orth$human[!is.na(orth$human)]); names(tb)[tb > 1] })
orth$reciprocal <- !is.na(orth$human) & !(orth$human %in% collisions)

mouse_panel <- merge(mouse_panel, orth, by = "mouse", all.x = TRUE)
mouse_panel$s14_network <- unname(s14_cat[mouse_panel$mouse])
mouse_panel$ortholog_class <- ifelse(is.na(mouse_panel$human), "no ortholog",
                              ifelse(!mouse_panel$reciprocal, "many-to-one", "reciprocal 1:1"))
cat("\n=============== orthologs ===============\n")
cat("human genes receiving >1 mouse gene: ", length(collisions), " (",
    sum(orth$human %in% collisions, na.rm = TRUE), " mouse genes involved)\n", sep = "")
cat("\npanel genes by class:\n"); print(table(mouse_panel$panel, mouse_panel$ortholog_class))
write.csv(mouse_panel, file.path(out_dir, "human_rahman_panel_orthologs.csv"), row.names = FALSE)
write.csv(orth, file.path(out_dir, "human_rahman_orthologs_resolved.csv"), row.names = FALSE)

# Everything mouse-to-human downstream goes through this one map.
o1s <- orth[!is.na(orth$human) & orth$in_data & orth$reciprocal, c("mouse", "human")]
o1s <- o1s[!duplicated(o1s$human) & !duplicated(o1s$mouse), ]
to_human <- function(mouse_sym, value, autosomal = TRUE) {
  i <- match(mouse_sym, o1s$mouse)
  k <- !is.na(i) & !is.na(value)
  h <- o1s$human[i[k]]; v <- value[k]
  if (autosomal) { a <- !is_sex_linked(h); h <- h[a]; v <- v[a] }
  setNames(v, h)
}

################################################################################
##                        PART III - the per-run analysis                      ##
################################################################################

# Direction agreement among the genes the MOUSE calls biased. This is the test
# that does not depend on human power: an underpowered but real shared effect
# still tilts the sign distribution away from 50%, because significance is not
# needed for direction to carry information. A result at chance is therefore
# evidence of absence, not absence of evidence.
sign_test <- function(mouse_t, human_t, thr = MOUSE_SIG_T) {
  k <- abs(mouse_t) > thr & !is.na(human_t); n <- sum(k)
  if (n < 10) return(list(n = n, agree = NA_real_, p = NA_real_))
  a <- sum(sign(mouse_t[k]) == sign(human_t[k]))
  list(n = n, agree = a / n, p = stats::binom.test(a, n, 0.5)$p.value)
}

# decoupler's univariate linear model, implemented directly rather than through
# decoupleR so the result cannot depend on which version is installed: for each
# sample, regress its expression across ALL genes on the signature weights (zero
# outside the signature) and return the slope's t. Verified against lm() below.
ulm_score <- function(mat, w_named) {
  w <- w_named[rownames(mat)]; w[is.na(w)] <- 0
  n <- length(w); wc <- w - mean(w); sxx <- sum(wc * wc)
  if (sxx == 0 || n < 3) return(rep(NA_real_, ncol(mat)))
  apply(mat, 2, function(y) {
    yc <- y - mean(y); b <- sum(wc * yc) / sxx
    rss <- sum((yc - b * wc)^2)
    if (rss <= 0) NA_real_ else b / sqrt(rss / (n - 2) / sxx)
  })
}

# With a few tens of donors the Mann-Whitney p saturates at its floor
# (1/choose(n,k)) as soon as separation is clean and so cannot rank signatures
# against each other; AUC does not saturate and is the number to quote beside it.
group_test <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (length(a) < 3 || length(b) < 3)
    return(data.frame(n_a = length(a), n_b = length(b), delta = NA_real_,
                      auc = NA_real_, p = NA_real_))
  data.frame(n_a = length(a), n_b = length(b),
             delta = median(b) - median(a),
             auc = mean(outer(b, a, ">")) + 0.5 * mean(outer(b, a, "==")),
             p = suppressWarnings(wilcox.test(b, a)$p.value))
}

summary_rows <- list(); ulm_rows <- list()

for (age_tag in names(AGE_SETTINGS)) {
for (min_cells in MIN_CELLS_SETTINGS) {

AGE_MIN <- AGE_SETTINGS[[age_tag]][["min"]]
MAX_AGE <- AGE_SETTINGS[[age_tag]][["max"]]; MIN_CELLS <- min_cells
run_tag <- paste0(age_tag, "_min", MIN_CELLS)
sfx <- function(f) sub("\\.([^.]+)$", paste0("_", run_tag, ".\\1"), f)
cat("\n\n################################################################\n")
cat("###  RUN: ", run_tag, "   (age ", AGE_MIN, "-", MAX_AGE, ", >= ", MIN_CELLS,
    " zoned hepatocytes per profile)\n###############################################################\n", sep = "")

## ======================= 8. The cohort and the model =========================

keep_donor <- donors$donor_id[!is.na(donors$age_lo) & !is.na(donors$age_hi) &
                              donors$age_lo >= AGE_MIN & donors$age_hi <= MAX_AGE]
sel <- zmeta$n_cells >= MIN_CELLS & !is.na(zmeta$sex) &
       zmeta$sex %in% c("female", "male") & zmeta$donor_id %in% keep_donor

md <- zmeta[sel, , drop = FALSE]
md$zn  <- ifelse(md$zonation_type == "Pericentral", "PC", "PP")
md$sx  <- ifelse(md$sex == "male", "M", "F")
md$grp <- factor(paste0(md$sx, ".", md$zn), levels = c("F.PC", "F.PP", "M.PC", "M.PP"))

cat("\nprofiles: ", sum(sel), " of ", nrow(zmeta), "\n", sep = "")
print(table(md$grp))
cat("\ndonors per sex:\n"); print(table(unique(md[c("donor_id", "sex")])$sex))
# One protocol and one centre throughout, so there is no suspension type or
# study term to fit and no aliasing to report: donor is the only nuisance
# structure, and it enters as a blocking factor.

.g <- table(droplevels(md$grp))
if (length(.g) < 4 || any(.g < 3)) {
  cat("SKIPPED - fewer than 3 profiles in some sex x zone group\n"); next
}

y <- DGEList(counts = zcounts[, sel, drop = FALSE], samples = md)
y <- y[filterByExpr(y, group = md$grp), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
cat("genes retained: ", nrow(y), " of ", nrow(zcounts), "\n", sep = "")

design <- model.matrix(~ 0 + grp, data = md)
colnames(design) <- make.names(sub("^grp", "", colnames(design)))

# Two profiles per donor, so donor is a blocking factor.
v   <- voom(y, design, adaptive.span = FALSE)
dc  <- duplicateCorrelation(v, design, block = md$donor_id)
v   <- voom(y, design, block = md$donor_id, correlation = dc$consensus.correlation, adaptive.span = FALSE)
dc  <- duplicateCorrelation(v, design, block = md$donor_id)
cat("within-donor correlation: ", round(dc$consensus.correlation, 3), "\n", sep = "")
fit <- lmFit(v, design, block = md$donor_id, correlation = dc$consensus.correlation)

# Mirrors the mouse contrasts with the mouse sign conventions: a POSITIVE sex
# statistic is male-biased, a POSITIVE zonation statistic is periportal.
ctr <- makeContrasts(
  sex_overall   = (M.PC + M.PP)/2 - (F.PC + F.PP)/2,
  sex_in_pc     =  M.PC - F.PC,
  sex_in_pp     =  M.PP - F.PP,
  interaction   = (M.PC - F.PC) - (M.PP - F.PP),
  zonation      = (M.PP + F.PP)/2 - (M.PC + F.PC)/2,
  zonation_in_m =  M.PP - M.PC,
  zonation_in_f =  F.PP - F.PC,
  levels = design)
fit2 <- eBayes(contrasts.fit(fit, ctr))

res <- do.call(rbind, lapply(colnames(ctr), function(cn) {
  tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "none")
  data.frame(gene = rownames(tt), contrast = cn, logFC = tt$logFC, t = tt$t,
             P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, stringsAsFactors = FALSE)
}))
write.csv(res, file.path(out_dir, sfx("human_rahman_limma_all_contrasts.csv")), row.names = FALSE)
cat("\nsignificant genes (FDR < 0.05):\n"); print(table(res$contrast[res$adj.P.Val < 0.05]))

tmat <- function(field) {
  m <- reshape(res[c("gene", "contrast", field)], idvar = "gene",
               timevar = "contrast", direction = "wide")
  rownames(m) <- m$gene; m$gene <- NULL
  colnames(m) <- sub(paste0("^", gsub(".", "\\.", field, fixed = TRUE), "\\."), "", colnames(m))
  as.matrix(m)
}
Tmat <- tmat("t"); Q <- tmat("adj.P.Val")

pdf(file.path(out_dir, sfx("human_rahman_figures.pdf")), width = 9, height = 10)

## ============ 9. Mouse versus human, gene by gene (Tables S10, S3) ===========
#
# Two statistics per contrast. rho is a Spearman over all reciprocal one-to-one
# orthologs and is sensitive to power, since a real but noisy human estimate
# attenuates it; agree is direction agreement among the genes the mouse calls
# biased and does not require the human estimates to reach significance.
# Sex-linked genes are removed throughout: a correlation carried by Y genes and
# XIST says only that the model can identify male donors.
compare_contrast <- function(mouse_sym, mouse_t, human_contrast, label, write_as = NULL) {
  w <- to_human(mouse_sym, mouse_t, autosomal = TRUE)
  d <- data.frame(human = names(w), mouse_t = as.numeric(w), stringsAsFactors = FALSE)
  d$human_t <- Tmat[match(d$human, rownames(Tmat)), human_contrast]
  d$human_q <- Q[match(d$human, rownames(Q)), human_contrast]
  d <- d[complete.cases(d[c("mouse_t", "human_t")]), ]
  if (nrow(d) < 50) return(NULL)
  st <- sign_test(d$mouse_t, d$human_t)
  if (!is.null(write_as)) write.csv(d, file.path(out_dir, sfx(write_as)), row.names = FALSE)
  list(d = d, row = data.frame(
    contrast = label, n = nrow(d),
    rho = cor(d$mouse_t, d$human_t, method = "spearman"),
    n_mouse_sig = st$n, agree = st$agree, agree_p = st$p,
    human_sig = sum(d$human_q < 0.05, na.rm = TRUE), stringsAsFactors = FALSE))
}

s10res <- NULL
if (!is.null(s10)) {
  got <- lapply(names(S10_MAP), function(cn) {
    if (!cn %in% colnames(Tmat)) return(NULL)
    m <- S10_MAP[[cn]]
    compare_contrast(s10$gene, m$sign * s10[[m$col]], cn, cn,
                     paste0("human_rahman_mousehuman_", cn, ".csv"))
  })
  got <- got[!vapply(got, is.null, logical(1))]
  if (length(got)) {
    s10res <- do.call(rbind, lapply(got, `[[`, "row"))
    cat("\n=============== mouse vs human, contrast by contrast ===============\n")
    cat("autosomal, reciprocal 1:1 only. `agree` = direction agreement among mouse\n")
    cat("genes at |t| > ", MOUSE_SIG_T, "; 50% is a positive finding of no shared\n", sep = "")
    cat("signal, not a power failure.\n\n")
    print(s10res, row.names = FALSE, digits = 3)
    op <- par(mfrow = c(3, 3), mar = c(4, 4, 3.2, 1))
    for (i in seq_along(got)) {
      d <- got[[i]]$d; r <- got[[i]]$row
      plot(d$mouse_t, d$human_t, pch = 16, cex = .25, col = "#00000028",
           xlab = "mouse t", ylab = "human t",
           xlim = quantile(d$mouse_t, c(.002, .998), na.rm = TRUE),
           main = sprintf("%s\nrho = %+.3f  agree = %.0f%%", r$contrast, r$rho, 100 * r$agree))
      abline(h = 0, v = 0, col = "grey70"); abline(lm(human_t ~ mouse_t, d), col = "#B2182B", lwd = 2)
    }
    par(op)
  }
}

# Table S3 carries the chromosomal contrast, which Table S10 does not: human
# donors are not FCG, so their sex difference confounds gonadal and chromosomal
# sex, and a correlation clearly stronger with gonadal than with chromosomal is
# the same argument used for the Surma lipidomic replication.
gon <- chr <- NULL
if (!is.null(s3)) {
  gon <- compare_contrast(s3$ID, s3[[s3_gonadal_col]],     "sex_overall", "gonadal",
                          "human_rahman_mouse_human_sexbias.csv")
  chr <- compare_contrast(s3$ID, s3[[s3_chromosomal_col]], "sex_overall", "chromosomal")
  if (!is.null(gon)) {
    cat("\n=============== mouse gonadal vs chromosomal, in human ===============\n")
    print(rbind(gon$row, chr$row), row.names = FALSE, digits = 3)
    nsig <- sum(gon$d$human_q < 0.05, na.rm = TRUE)
    if (nsig > 0 && nsig <= 40)
      cat("significant autosomal genes in human: ",
          paste(gon$d$human[which(gon$d$human_q < 0.05)], collapse = ", "), "\n", sep = "")
    op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 4, 1))
    for (z in list(gon, chr)) {
      plot(z$d$mouse_t, z$d$human_t, pch = 16, cex = .3, col = "#00000030",
           xlab = paste("mouse t,", z$row$contrast), ylab = "human t, sex bias (+ = male)",
           main = sprintf("%s\nrho = %+.3f over %d orthologs",
                          z$row$contrast, z$row$rho, z$row$n))
      abline(h = 0, v = 0, col = "grey70")
      abline(lm(z$d$human_t ~ z$d$mouse_t), col = "#B2182B", lwd = 2)
    }
    par(op)
  }
}

## ================= 10. The figure panels, gene by gene =======================

pan <- mouse_panel[mouse_panel$in_data & mouse_panel$reciprocal &
                   mouse_panel$human %in% rownames(Tmat), ]
pan <- pan[!duplicated(pan[c("mouse", "panel")]), ]
for (cn in colnames(Tmat)) {
  pan[[paste0("t_", cn)]] <- Tmat[pan$human, cn]
  pan[[paste0("q_", cn)]] <- Q[pan$human, cn]
}
write.csv(pan, file.path(out_dir, sfx("human_rahman_panel_results.csv")), row.names = FALSE)
cat("\n=============== panel genes testable in human ===============\n")
print(table(pan$panel, pan$role))

## --- Figure 3 analogue: sex bias of the lipid-associated genes --------------
p3 <- pan[pan$panel == "Figure 3 (Table S8)", ]
p3 <- p3[order(p3$t_sex_overall), ]
if (nrow(p3) > 0) {
  op <- par(mar = c(5, 8, 4, 2)); n <- nrow(p3)
  lim <- max(3, max(abs(p3$t_sex_overall), na.rm = TRUE))
  plot(p3$t_sex_overall, seq_len(n), type = "n", yaxt = "n", bty = "n",
       xlim = c(-lim, lim), ylim = c(0.5, n + 0.5),
       xlab = "sex bias in human hepatocytes  (t; + = male)", ylab = "",
       main = sprintf("Figure 3 panel\n%d of %d genes, donors <= %d y", n,
                      sum(mouse_panel$panel == "Figure 3 (Table S8)"), MAX_AGE))
  abline(v = 0, col = "grey60"); abline(v = c(-2, 2), col = "grey85", lty = 3)
  segments(0, seq_len(n), p3$t_sex_overall, seq_len(n), col = "grey70")
  points(p3$t_sex_overall, seq_len(n), pch = 21, cex = 1.5, bg = tcol(p3$t_sex_overall, lim))
  axis(2, seq_len(n), paste0(p3$mouse, " / ", p3$human), las = 2, cex.axis = 0.65, tick = FALSE)
  text(p3$t_sex_overall, seq_len(n), star(p3$q_sex_overall), pos = 4, cex = 0.7)
  par(op)
}

## --- Figures 4-5 analogue: sex x zonation -----------------------------------
p5 <- pan[pan$panel == "Figures 4-5 (Table S14)" & !is.na(pan$s14_network), ]
if (nrow(p5) > 0) {
  cols <- c("t_sex_in_pc", "t_sex_in_pp", "t_interaction", "t_zonation")
  labs <- c("sex within\npericentral", "sex within\nperiportal",
            "sex x zone\ninteraction", "zonation\n(+ = periportal)")
  p5 <- p5[order(p5$s14_network, p5$t_sex_in_pc), ]
  M <- as.matrix(p5[cols]); lim <- max(3, max(abs(M), na.rm = TRUE))
  op <- par(mar = c(7, 9, 4, 4))
  plot(NA, xlim = c(0.5, length(cols) + 0.5), ylim = c(0.5, nrow(p5) + 0.5),
       xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "",
       main = sprintf("Figures 4-5 panel\n%d of %d genes with 1:1 orthologs",
                      nrow(p5), sum(mouse_panel$panel == "Figures 4-5 (Table S14)")))
  for (j in seq_along(cols)) for (i in seq_len(nrow(p5))) {
    rect(j - .5, i - .5, j + .5, i + .5, col = tcol(M[i, j], lim), border = "white")
    s <- star(p5[[sub("^t_", "q_", cols[j])]][i]); if (nzchar(s)) text(j, i, s, cex = 0.6)
  }
  axis(1, seq_along(cols), labs, las = 2, cex.axis = 0.7, tick = FALSE)
  axis(2, seq_len(nrow(p5)), paste0(p5$mouse, " / ", p5$human), las = 2, cex.axis = 0.5, tick = FALSE)
  axis(4, seq_len(nrow(p5)), p5$s14_network, las = 2, cex.axis = 0.5, tick = FALSE)
  par(op)

  # Each mouse sex x zone network (OPC, OPP, TPC, TPP) carries a directional
  # prediction: with the male-positive convention genes of the testicular
  # network (T) should sit ABOVE those of the ovarian one (O) in the matching
  # zone. This is the gene-level test of whether the architecture is conserved.
  # A gene can belong to more than one network (s14_network e.g. "OPC+TPC"), so
  # membership is matched on whole "+"-separated components; a gene in BOTH
  # T<zone> and O<zone> carries no directional prediction for that zone and is
  # left out of that zone's test.
  if (length(unique(p5$s14_network)) > 1) {
    op <- par(mfrow = c(1, 2), mar = c(6, 4, 4, 1))
    for (k in 1:2) {
      f <- c("t_sex_in_pc", "t_sex_in_pp")[k]; zz <- c("PC", "PP")[k]
      grp <- factor(p5$s14_network)
      boxplot(p5[[f]] ~ grp, outline = FALSE, las = 2, col = "grey92", xlab = "",
              ylab = "human sex bias (t; + = male)",
              main = paste0("Mouse network vs human\nsex bias within ", zz),
              ylim = range(c(p5[[f]], 0), na.rm = TRUE))
      abline(h = 0, col = "grey60", lty = 2)
      set.seed(1); points(jitter(as.integer(grp), 0.6), p5[[f]], pch = 16, cex = .7, col = "#00000066")
      in_t <- grepl(paste0("(^|\\+)T", zz, "($|\\+)"), p5$s14_network)
      in_o <- grepl(paste0("(^|\\+)O", zz, "($|\\+)"), p5$s14_network)
      a <- p5[[f]][in_t & !in_o]
      b <- p5[[f]][in_o & !in_t]
      if (length(a) >= 3 && length(b) >= 3) {
        pw <- suppressWarnings(wilcox.test(a, b)$p.value)
        mtext(sprintf("T%s n=%d med %+.2f vs O%s n=%d med %+.2f, p = %.3g", zz,
                      length(a), median(a, na.rm = TRUE), zz, length(b),
                      median(b, na.rm = TRUE), pw), side = 1, line = 4.3, cex = 0.6)
        cat(sprintf("S14 network test, sex bias within %s: T n=%d med %+.2f | O n=%d med %+.2f | p = %.3g\n",
                    zz, length(a), median(a, na.rm = TRUE), length(b),
                    median(b, na.rm = TRUE), pw))
      }
    }
    par(op)
  }
}

## ============ 11. Signature scores per donor - the ULM analysis ==============
#
# The bulk-cohort analysis already in the paper, at the three levels the figures
# are organised around, and computed on HEPATOCYTE pseudobulk rather than whole
# liver so that a sex difference in cell composition cannot masquerade as a
# difference in hepatocyte state.
#
#   LEVEL A (Figure 3)  one score per donor over all hepatocytes; male vs female
#   LEVEL B (Figure 4)  one score per donor x zone; male vs female WITHIN a zone
#   LEVEL C (Figure 5)  the within-donor zone difference (PP - PC); male vs female
#
# Level C is the one worth watching. The per-gene interaction contrast tends to
# carry no signal at all, because moderation plus donor blocking shrink it below
# the null, which leaves Figures 4-5 without a human verdict. The score is a
# different instrument: computed on log-CPM without shrinkage, pooling the whole
# signature into one number per donor, with the zone difference taken WITHIN a
# donor so donor-level effects cancel by construction.
#
# The FCG design supplies controls a human cohort cannot provide on its own.
# Gonadal and chromosomal sex are decoupled in the mouse, so the gonadal
# signature carries essentially no sex-chromosome information (Table S3
# hepatocytes: Xist 0.00, Uty -0.19, Ddx3y -0.26) while the chromosomal
# signature carries all of it (Xist -116.6, Uty +100.2). Scored in human, where
# the two are confounded, they separate "the sexes differ" from "the sexes
# differ in the way gonadal sex acts in mouse".

if (!is.null(s3)) {

# Level A needs a bulk-equivalent hepatocyte sample per donor: sum the retained
# zone profiles within the donor. The donor set is exactly the one in the model
# above, so the score and the differential expression describe the same cohort.
zc   <- zcounts[, sel, drop = FALSE]
dons <- unique(md$donor_id)
dmat <- vapply(dons, function(d) rowSums(zc[, md$donor_id == d, drop = FALSE]),
               numeric(nrow(zc)))
colnames(dmat) <- dons
dmeta <- data.frame(donor_id = dons, sex = md$sex[match(dons, md$donor_id)],
                    stringsAsFactors = FALSE)
dmeta$age_hi  <- donors$age_hi[match(dmeta$donor_id, donors$donor_id)]
dmeta$n_zones <- as.integer(table(md$donor_id)[dmeta$donor_id])

dy <- DGEList(counts = dmat, samples = dmeta)
dy <- calcNormFactors(dy[filterByExpr(dy, group = dmeta$sex), , keep.lib.sizes = FALSE])
lcpm_donor <- edgeR::cpm(dy, log = TRUE, prior.count = 1)
lcpm_zone  <- edgeR::cpm(y,  log = TRUE, prior.count = 1)

cat("\n=============== 11. signature scores (ULM) ===============\n")
cat("donors: ", ncol(lcpm_donor), " (", sum(dmeta$sex == "female"), "F / ",
    sum(dmeta$sex == "male"), "M); only one zone for ", sum(dmeta$n_zones == 1),
    " of them\n", sep = "")

SIGS <- list(
  gonadal               = to_human(s3$ID, s3[[s3_gonadal_col]],     autosomal = TRUE),
  gonadal_sexlinked     = to_human(s3$ID, s3[[s3_gonadal_col]],     autosomal = FALSE),
  chromosomal           = to_human(s3$ID, s3[[s3_chromosomal_col]], autosomal = TRUE),
  chromosomal_sexlinked = to_human(s3$ID, s3[[s3_chromosomal_col]], autosomal = FALSE))
if (!is.null(s10)) for (cn in c("sex_in_pc", "sex_in_pp", "zonation", "interaction"))
  SIGS[[paste0("s10_", cn)]] <-
    to_human(s10$gene, S10_MAP[[cn]]$sign * s10[[S10_MAP[[cn]]$col]], autosomal = TRUE)

# A silent departure here would invalidate every number below, and the check is
# free.
.chk <- local({
  w <- SIGS$gonadal[rownames(lcpm_donor)]; w[is.na(w)] <- 0
  abs(summary(lm(lcpm_donor[, 1] ~ w))$coefficients["w", "t value"] -
      ulm_score(lcpm_donor[, 1, drop = FALSE], SIGS$gonadal)[1])
})
if (!is.finite(.chk) || .chk > 1e-8) stop("ULM does not match lm(): ", .chk)

## ---- LEVEL A: all hepatocytes (Figure 3) ------------------------------------
for (nm in names(SIGS)) dmeta[[nm]] <- ulm_score(lcpm_donor, SIGS[[nm]])
lvlA <- do.call(rbind, lapply(names(SIGS), function(nm)
  cbind(level = "A all hepatocytes", signature = nm, n_genes = length(SIGS[[nm]]),
        group_test(dmeta[[nm]][dmeta$sex == "female"], dmeta[[nm]][dmeta$sex == "male"]))))

## ---- LEVEL B: within each zone (Figure 4) -----------------------------------
zs <- data.frame(donor_id = md$donor_id, sex = md$sex, zn = md$zn, stringsAsFactors = FALSE)
for (nm in names(SIGS)) zs[[nm]] <- ulm_score(lcpm_zone, SIGS[[nm]])
# the sex_in_pc / sex_in_pp signatures are scored in their OWN zone only
lvlB <- do.call(rbind, lapply(c("PC", "PP"), function(z) {
  k <- zs$zn == z
  use <- names(SIGS)
  use <- use[!grepl("^s10_sex_in_", use) | use == paste0("s10_sex_in_", tolower(z))]
  do.call(rbind, lapply(use, function(nm)
    cbind(level = paste("B within", z), signature = nm, n_genes = length(SIGS[[nm]]),
          group_test(zs[[nm]][k & zs$sex == "female"], zs[[nm]][k & zs$sex == "male"]))))
}))

## ---- LEVEL C: the within-donor zone difference (Figure 5) -------------------
both <- names(which(table(zs$donor_id) == 2))
lvlC <- NULL
if (length(both) >= 6) {
  dz <- data.frame(donor_id = both, sex = zs$sex[match(both, zs$donor_id)],
                   stringsAsFactors = FALSE)
  for (nm in names(SIGS)) {
    key <- paste0(zs$donor_id, zs$zn)
    dz[[nm]] <- zs[[nm]][match(paste0(both, "PP"), key)] -
                zs[[nm]][match(paste0(both, "PC"), key)]
  }
  lvlC <- do.call(rbind, lapply(names(SIGS), function(nm) {
    # one-sample tests: is the zonal difference non-zero within each sex? For
    # the zonation signature this must be strongly non-zero in both, which is
    # the positive control for the whole level.
    w1 <- function(s) { x <- dz[[nm]][dz$sex == s]; x <- x[!is.na(x)]
      if (length(x) < 3) NA_real_ else suppressWarnings(wilcox.test(x)$p.value) }
    cbind(level = "C zone difference", signature = nm, n_genes = length(SIGS[[nm]]),
          group_test(dz[[nm]][dz$sex == "female"], dz[[nm]][dz$sex == "male"]),
          p_nonzero_f = w1("female"), p_nonzero_m = w1("male"))
  }))
  write.csv(dz, file.path(out_dir, sfx("human_rahman_ulm_zone_difference.csv")), row.names = FALSE)
} else cat("fewer than 6 donors with both zones - level C skipped\n")

ulm_stats <- cbind(run = run_tag, do.call(rbind, c(
  list(cbind(lvlA, p_nonzero_f = NA_real_, p_nonzero_m = NA_real_),
       cbind(lvlB, p_nonzero_f = NA_real_, p_nonzero_m = NA_real_)),
  if (!is.null(lvlC)) list(lvlC))))
names(ulm_stats)[names(ulm_stats) == "delta"] <- "male_minus_female"

cat("\n-- signature score, male vs female --\n")
print(ulm_stats[c("level","signature","n_genes","male_minus_female","auc","p")],
      row.names = FALSE, digits = 3)
if (!is.null(lvlC)) {
  cat("\n-- level C, is the zonal difference non-zero within each sex? --\n")
  print(ulm_stats[ulm_stats$level == "C zone difference",
                  c("signature","p_nonzero_f","p_nonzero_m")], row.names = FALSE, digits = 3)
}
cat("\nread as a block, not row by row:\n")
cat("  chromosomal_sexlinked MUST separate at every level - it contains XIST and\n")
cat("    the Y genes, so a null there means the scoring, not the biology, failed.\n")
cat("  chromosomal (autosomal) is the specificity control and should be null.\n")
cat("  level C, s10_zonation should be strongly non-zero in BOTH sexes; that is\n")
cat("    the positive control for level C.\n")
cat("  level C, s10_interaction is the test the gene-level contrast cannot run.\n")
cat("  p saturates near its floor at this donor count, so read AUC beside it.\n")

write.csv(dmeta,     file.path(out_dir, sfx("human_rahman_ulm_scores_donor.csv")), row.names = FALSE)
write.csv(zs,        file.path(out_dir, sfx("human_rahman_ulm_scores_zone.csv")),  row.names = FALSE)
write.csv(ulm_stats, file.path(out_dir, sfx("human_rahman_ulm_stats.csv")),        row.names = FALSE)

boxes <- function(score, grp, ttl, sub) {
  gp <- factor(grp, levels = c("female", "male"))
  k <- !is.na(score) & !is.na(gp); score <- score[k]; gp <- droplevels(gp[k])
  if (nlevels(gp) < 2) return(invisible())
  rg <- range(score); pad <- 0.25 * diff(rg) + 1e-9
  boxplot(score ~ gp, col = "white", border = PAL_SEX[levels(gp)], outline = FALSE,
          ylim = c(rg[1] - 0.1 * pad, rg[2] + pad),
          names = c("Female", "Male")[seq_len(nlevels(gp))],
          xlab = "", ylab = "signature enrichment (ULM t)", main = ttl, cex.main = 0.8)
  set.seed(1)
  points(jitter(as.integer(gp), 0.6), score, pch = 21, cex = 1.1,
         bg = paste0(PAL_SEX[as.character(gp)], "80"), col = PAL_SEX[as.character(gp)])
  abline(h = 0, col = "grey75", lty = 2)
  mtext(sub, side = 3, line = 0.1, cex = 0.55, col = "grey30")
}
show <- intersect(c("gonadal", "chromosomal", "chromosomal_sexlinked", "s10_sex_in_pc",
                    "s10_sex_in_pp", "s10_zonation", "s10_interaction"), names(SIGS))

op <- par(mfrow = c(2, 2), mar = c(4, 4.5, 4, 1))
for (nm in intersect(c("gonadal", "chromosomal", "chromosomal_sexlinked"), show)) {
  r <- ulm_stats[ulm_stats$level == "A all hepatocytes" & ulm_stats$signature == nm, ]
  boxes(dmeta[[nm]], dmeta$sex, paste("A. all hepatocytes -", nm),
        sprintf("%d genes   AUC %.2f   p %.3g", r$n_genes, r$auc, r$p))
}
par(op)

op <- par(mfrow = c(2, 3), mar = c(4, 4.5, 4, 1))
for (z in c("PC", "PP")) for (nm in intersect(c("gonadal", "s10_sex_in_pc", "s10_sex_in_pp"), show)) {
  if (grepl("^s10_sex_in_", nm) && !grepl(tolower(z), nm)) next
  k <- zs$zn == z
  r <- ulm_stats[ulm_stats$level == paste("B within", z) & ulm_stats$signature == nm, ]
  boxes(zs[[nm]][k], zs$sex[k], paste0("B. within ", z, " - ", nm),
        if (nrow(r)) sprintf("AUC %.2f   p %.3g", r$auc, r$p) else "")
}
par(op)

if (!is.null(lvlC)) {
  op <- par(mfrow = c(2, 2), mar = c(4, 4.5, 4, 1))
  for (nm in intersect(c("s10_zonation", "s10_interaction", "gonadal", "chromosomal"), show)) {
    r <- lvlC[lvlC$signature == nm, ]
    boxes(dz[[nm]], dz$sex, paste("C. PP - PC difference -", nm),
          sprintf("AUC %.2f   p %.3g   non-zero F %.3g / M %.3g",
                  r$auc, r$p, r$p_nonzero_f, r$p_nonzero_m))
  }
  par(op)
}

## ---- concordant genes, as in the published bulk dot plot --------------------
# Mouse significance is |t|, since Table S3 carries t-values only; the human
# side keeps its FDR. Both columns are t-statistics, which is what makes them
# comparable at all.
if (!is.null(gon)) {
  d <- gon$d; cq <- 0.05
  pick_cc <- function(q) d[abs(d$mouse_t) > MOUSE_SIG_T & !is.na(d$human_q) &
                           d$human_q < q & sign(d$mouse_t) == sign(d$human_t), ]
  # Data-dependent threshold: if fewer than 4 genes pass at human FDR < 0.05
  # the cut is relaxed to 0.10, so the FDR used can differ between runs. The
  # value actually used is printed below and shown in the figure title.
  cc <- pick_cc(cq); if (nrow(cc) < 4) { cq <- 0.10; cc <- pick_cc(cq) }
  cat("\nconcordant autosomal genes (mouse |t| > ", MOUSE_SIG_T, ", human FDR < ",
      cq, ", same sign): ", nrow(cc), "\n", sep = "")
  if (nrow(cc) >= 1) {
    cc$rank_score <- rank(-abs(cc$mouse_t)) + rank(-abs(cc$human_t))
    top <- rbind(head(cc[cc$mouse_t > 0, ][order(cc$rank_score[cc$mouse_t > 0]), ], 8),
                 head(cc[cc$mouse_t < 0, ][order(cc$rank_score[cc$mouse_t < 0]), ], 8))
    top <- top[order(top$mouse_t), ]
    cat("they are: ", paste(top$human, collapse = ", "), "\n", sep = "")
    write.csv(cc[order(cc$rank_score), ],
              file.path(out_dir, sfx("human_rahman_concordant_genes.csv")), row.names = FALSE)
    op <- par(mar = c(4, 7, 4, 2), mfrow = c(1, 1)); n <- nrow(top)
    plot(NA, xlim = c(0.5, 2.5), ylim = c(0.5, n + 0.5), axes = FALSE, xlab = "", ylab = "",
         main = sprintf("concordant gonadal sex bias, %s\nmouse |t| > %.1f and human FDR < %.2f",
                        run_tag, MOUSE_SIG_T, cq), cex.main = 0.9)
    axis(3, at = 1:2, labels = c("mouse", "human"), tick = FALSE, line = -0.8)
    axis(2, at = 1:n, labels = top$human, las = 2, tick = FALSE, line = -0.5, cex.axis = 0.8)
    points(rep(1, n), 1:n, pch = 21, cex = 3.2, bg = tcol(top$mouse_t, max(abs(top$mouse_t))), col = "grey30")
    points(rep(2, n), 1:n, pch = 21, cex = 3.2, bg = tcol(top$human_t, max(abs(top$human_t))), col = "grey30")
    text(rep(1, n), 1:n, sprintf("%.0f", top$mouse_t), cex = 0.5)
    text(rep(2, n), 1:n, sprintf("%.1f", top$human_t), cex = 0.5)
    mtext("colour = t within each column (scales differ); red male, blue female",
          side = 1, line = 1, cex = 0.7, col = "grey40")
    par(op)
  }
}

pick <- function(lv, sg, fld) {
  r <- ulm_stats[[fld]][ulm_stats$level == lv & ulm_stats$signature == sg]
  if (length(r)) r[1] else NA_real_
}
ulm_rows[[run_tag]] <- data.frame(
  run = run_tag,
  ulmA_gonadal_auc     = pick("A all hepatocytes", "gonadal", "auc"),
  ulmA_gonadal_p       = pick("A all hepatocytes", "gonadal", "p"),
  ulmB_pc_auc          = pick("B within PC", "gonadal", "auc"),
  ulmB_pp_auc          = pick("B within PP", "gonadal", "auc"),
  ulmC_interaction_auc = pick("C zone difference", "s10_interaction", "auc"),
  ulmC_interaction_p   = pick("C zone difference", "s10_interaction", "p"),
  ctrl_pos_p = pick("A all hepatocytes", "chromosomal_sexlinked", "p"),
  ctrl_neg_p = pick("A all hepatocytes", "chromosomal", "p"),
  stringsAsFactors = FALSE)

}   # end of the ULM block

dev.off()

summary_rows[[run_tag]] <- data.frame(
  run = run_tag, age_setting = age_tag, min_age = AGE_MIN, max_age = MAX_AGE, min_cells = MIN_CELLS,
  donors        = length(unique(md$donor_id)),
  donors_female = length(unique(md$donor_id[md$sex == "female"])),
  donors_male   = length(unique(md$donor_id[md$sex == "male"])),
  genes_tested  = nrow(y),
  sig_zonation    = sum(Q[, "zonation"]    < 0.05, na.rm = TRUE),
  sig_sex         = sum(Q[, "sex_overall"] < 0.05, na.rm = TRUE),
  sig_interaction = sum(Q[, "interaction"] < 0.05, na.rm = TRUE),
  rho_gonadal     = if (!is.null(gon)) gon$row$rho   else NA_real_,
  rho_chromosomal = if (!is.null(chr)) chr$row$rho   else NA_real_,
  agree_gonadal   = if (!is.null(gon)) gon$row$agree else NA_real_,
  s10_rho_zonation   = if (!is.null(s10res)) s10res$rho[s10res$contrast == "zonation"][1] else NA_real_,
  s10_agree_zonation = if (!is.null(s10res)) s10res$agree[s10res$contrast == "zonation"][1] else NA_real_,
  s10_rho_sex        = if (!is.null(s10res)) s10res$rho[s10res$contrast == "sex_overall"][1] else NA_real_,
  s10_agree_sex      = if (!is.null(s10res)) s10res$agree[s10res$contrast == "sex_overall"][1] else NA_real_,
  stringsAsFactors = FALSE)

}   # end of the MIN_CELLS loop
}   # end of the age-setting loop

################################################################################
##                      PART IV - the runs side by side                        ##
################################################################################
#
# Zonation and sex are not comparably powered and must not be read as though
# they were: zonation is a WITHIN-donor contrast and so carries none of the
# between-donor variance, while sex is between-donor and carries all of it.

if (length(summary_rows)) {
  smry <- do.call(rbind, summary_rows)
  if (length(ulm_rows)) smry <- merge(smry, do.call(rbind, ulm_rows), by = "run", all.x = TRUE)
  cat("\n\n################################################################\n")
  cat("###  SUMMARY ACROSS RUNS\n################################################################\n\n")
  cat("-- design and power --\n")
  print(smry[c("run","donors","donors_female","donors_male","genes_tested",
               "sig_zonation","sig_sex","sig_interaction")], row.names = FALSE, digits = 3)
  cat("\n-- gene-level agreement, autosomal (Tables S10, S3) --\n")
  print(smry[c("run","s10_rho_zonation","s10_agree_zonation","s10_rho_sex",
               "s10_agree_sex","rho_gonadal","rho_chromosomal")],
        row.names = FALSE, digits = 3)
  if ("ulmA_gonadal_auc" %in% colnames(smry)) {
    cat("\n-- signature scores (AUC = P(male donor scores higher)) --\n")
    print(smry[c("run","ulmA_gonadal_auc","ulmA_gonadal_p","ulmB_pc_auc","ulmB_pp_auc",
                 "ulmC_interaction_auc","ulmC_interaction_p","ctrl_pos_p","ctrl_neg_p")],
          row.names = FALSE, digits = 3)
    cat("   ctrl_pos_p must be small and ctrl_neg_p must not be, or the scores\n")
    cat("   are not measuring what they are meant to.\n")
  }
  # record the ortholog-mapping package version alongside the results
  smry$babelgene_version <- if (requireNamespace("babelgene", quietly = TRUE))
    as.character(utils::packageVersion("babelgene")) else NA_character_
  write.csv(smry, file.path(out_dir, "human_rahman_run_summary.csv"), row.names = FALSE)
}

message("\noutputs in ", out_dir, " (one set per run, suffixed _<age>_min<N>):")
message("  human_rahman_samples.csv                 donors, sex, age band, disease state")
message("  human_rahman_cells.csv.gz                per-nucleus QC, hepatocyte call, zone")
message("  human_rahman_marker_detection.csv        zonation markers and what was dropped")
message("  human_rahman_zone_pseudobulk.rds         donor x zone counts")
message("  human_rahman_orthologs_resolved.csv      every mouse gene, how it resolved")
message("  human_rahman_panel_orthologs.csv         the two panels, ortholog class")
message("  human_rahman_limma_all_contrasts_*.csv   all 7 contrasts, genome-wide")
message("  human_rahman_mousehuman_<contrast>_*.csv per-ortholog mouse and human t")
message("  human_rahman_panel_results_*.csv         the panels with human statistics")
message("  human_rahman_ulm_scores_donor_*.csv      level A scores, one row per donor")
message("  human_rahman_ulm_scores_zone_*.csv       level B scores, one row per profile")
message("  human_rahman_ulm_zone_difference_*.csv   level C, PP - PC per donor")
message("  human_rahman_ulm_stats_*.csv             every level x signature test")
message("  human_rahman_concordant_genes_*.csv      biased in both species, same direction")
message("  human_rahman_figures_*.pdf               all figures for the run")
message("  human_rahman_run_summary.csv             the runs side by side")
