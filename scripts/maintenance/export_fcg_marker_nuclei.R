#!/usr/bin/env Rscript
# Export the zonation marker genes of the FCG hepatocyte nuclei from the scored Seurat object.
#
# The zonation score ranks every gene within a nucleus, so the marker counts alone do not rebuild it.
# Two tables carry what the score, its sensitivity analyses and the marker dot plot need:
#   zonation_marker_counts_per_nucleus.csv.gz   UMI count of each candidate marker, with the genes
#                                               and UMIs of the whole count layer (genes_detected,
#                                               umis)
#   zonation_marker_ranks_per_nucleus.csv.gz    rank of each candidate marker among all genes of the
#                                               nucleus (UCell::StoreRankings_UCell, ties averaged);
#                                               empty where the rank exceeds the cohort's maxRank
# One row per nucleus of the 43 FCG mice, in the order of zonation_score_per_nucleus.csv.gz.
# Reader: scripts/core/fcg_marker_nuclei.R.
#
#   Rscript scripts/maintenance/export_fcg_marker_nuclei.R --object=PATH/pcppheps_score.rds --output=FRESH_DIR
#
# The object is written by scripts/workflows/00b_fcg_zonation_preprocessing.R. About 40 GB of memory.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
args <- commandArgs(TRUE)
if (length(args) != 2L || !all(grepl("^--(object|output)=.+$", args))) stop("See the usage line at the top of this script.")
option <- function(name) sub("^[^=]*=", "", grep(paste0("^--", name, "="), args, value = TRUE))
output <- option("output")
if (file.exists(output)) stop("Choose a fresh output directory: ", output)
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix) })
source("scripts/core/fcg_marker_nuclei.R")

scores <- utils::read.csv(FMN_SCORES, check.names = FALSE)
names(scores)[1L] <- "cell"
scores <- scores[scores$group != "XYT-WT", ]
genes <- utils::read.csv("data/RNA/zonation/current/Zonation_Genes.csv", check.names = FALSE)[["Gene name"]]

object <- readRDS(option("object"))
if (sum(grepl("^counts", Layers(object, assay = "RNA"))) > 1L) object <- JoinLayers(object, assay = "RNA")
counts <- LayerData(object, assay = "RNA", layer = "counts")
data <- LayerData(object, assay = "RNA", layer = "data", features = intersect(genes, rownames(counts)))
rm(object)
stopifnot(inherits(counts, "dgCMatrix"), all(scores$cell %in% colnames(counts)))
counts <- counts[, scores$cell]
data <- data[, scores$cell]
genes <- intersect(genes, rownames(counts))
detected <- diff(counts@p)
umis <- unname(Matrix::colSums(counts))
max_rank <- max(1000L, round(stats::median(detected)))
stopifnot(all(counts@x > 0), all(umis <= scores$nCount_RNA), max_rank == FMN_MAX_RANK)

ranks <- do.call(cbind, lapply(split(seq_len(ncol(counts)), ceiling(seq_len(ncol(counts)) / 4000)), function(i) {
  UCell::StoreRankings_UCell(counts[, i, drop = FALSE], maxRank = max_rank,
    BPPARAM = BiocParallel::SerialParam())[genes, , drop = FALSE]
}))
stopifnot(identical(colnames(ranks), scores$cell))
normalised <- log1p(t(t(as.matrix(counts[genes, ])) / umis * 1e4))
stopifnot(max(abs(normalised - as.matrix(data[genes, ]))) < 1e-10)

dir.create(output, recursive = TRUE)
write <- function(x, file) {
  con <- gzfile(file.path(output, file), "wb", compression = 9)
  utils::write.table(x, con, sep = ",", row.names = FALSE, na = "", quote = FALSE)
  close(con)
}
write(data.frame(cell = scores$cell, genes_detected = detected, umis = umis, as.matrix(t(counts[genes, ])), check.names = FALSE),
  basename(FMN_COUNTS))
table <- as.matrix(t(ranks))
table[table == 0] <- NA
write(data.frame(cell = scores$cell, table, check.names = FALSE), basename(FMN_RANKS))
back <- fmn_read(output)
stopifnot(all(back$counts == counts[genes, ]), all(back$ranks == ranks), all(back$genes_detected == detected), all(back$umis == umis))
print(file.size(file.path(output, basename(c(FMN_COUNTS, FMN_RANKS)))))
