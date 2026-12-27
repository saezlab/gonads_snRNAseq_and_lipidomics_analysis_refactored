#!/usr/bin/env Rscript
# Independent processing of the CF453 nuclei, from counts to zone pseudobulks, without the
# upstream scANVI cell-type labels. Source of the hepatocytes in Figure 6 since 16 December 2026 (workflow 00d plan,
# "Independent reprocessing").
#
# 1. Nucleus QC. Four thresholds, inherited unchanged from the upstream preprocessing of this
#    cohort (J. Lee) and applied here in full, so this script does not depend on it:
#      at least 500 counts per nucleus
#      at least 200 genes per nucleus
#      under 5% mitochondrial counts
#      a mitochondrial gene score of at most 0
#    There is no upper count limit. The score follows scanpy's score_genes: the mean of the 11
#    chrM genes minus the mean of 50 expression-matched control genes per bin, over 24 bins, on
#    counts normalised to 1e4 per nucleus and log1p-transformed. The control genes are drawn from
#    the pool in data/cohorts/cf453/mt_score_genes.csv; that file's README row says what the pool
#    is and why it has 28,857 genes.
# 2. Seurat steps of workflows 00b, 00c and 00f (2,000 variable genes, 20 PCs, no integration).
# 3. Doublets and low-quality nuclei removed as whole clusters (resolution 1), then re-clustering
#    at 0.03. Rules use marker genes and gene number only:
#      doublet    markers of two or more lineages (share of nuclei: Hnf4a 30%, Ptprc 30%, Clec4g 20%, Lrat 15%)
#      low genes  median below 300 genes per nucleus
#    scDblFinder calls are written to cluster_filter.csv but not used to remove nuclei.
# 4. Hepatocyte extraction, then the zonation section of workflow 00d, run unchanged.
#
# The thresholds were set on this data set after looking at the clusters. An earlier rule (genes per
# count below 0.5) was rejected because it falls with sequencing depth and removed good hepatocytes.
#
# Usage: Rscript scripts/reports/cf453_reprocessing.R --imported=PATH/imported.rds --output=FRESH_DIR
#          [--nuclei=FILE]   nucleus names, one per line, instead of the QC in step 1
# Needs about 120 GB of memory and 3 hours. Workflow 00d reads the marker list data/RNA/zonation/current/Zonation_Genes.csv.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})
args <- commandArgs(TRUE)
if (!all(grepl("^--(imported|output|nuclei)=.+$", args))) stop("See the usage lines at the top of this script.", call. = FALSE)
option <- function(name) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]+=", "", hit[[1L]]) else NULL
}
output <- analysis_assert_not_approved_output(option("output"))
imported <- option("imported")
FCGL_ROOT <- output
directory <- file.path(output, "wdsd_sci")
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

select_nuclei <- function(x) {
  x <- subset(x, cells = colnames(x)[x$nCount_RNA >= 500])
  meta <- x[[]]
  features <- x[["RNA"]][[]]
  counts <- do.call(cbind, lapply(Layers(x[["RNA"]]), function(l) LayerData(x, layer = l)))[, rownames(meta)]
  mito <- features$gene_name[features$gene_chr == "chrM"]
  meta$pct_mt <- 100 * Matrix::colSums(counts[mito, ]) / Matrix::colSums(counts)
  keep <- meta$nFeature_RNA >= 200 & meta$pct_mt < 5
  meta <- meta[keep, ]
  counts <- counts[, keep]
  say("count, gene and mitochondrial-percentage filters:", nrow(meta), "nuclei")
  counts@x <- log1p(counts@x * rep(1e4 / Matrix::colSums(counts), diff(counts@p)))
  # The gene universe the expression-matched control genes are drawn from, so that this score is
  # computed over the same pool as the upstream preprocessing (data/cohorts/cf453/README.md).
  ids <- utils::read.csv("data/cohorts/cf453/mt_score_genes.csv")$gene_id
  pool <- features$gene_name[sub("\\..*", "", features$gene_id) %in% sub("\\..*", "", ids)]
  mito <- intersect(mito, pool)
  stopifnot(length(mito) == 11L)
  set.seed(1)
  average <- Matrix::rowMeans(counts[union(pool, mito), ])
  bin <- rank(average, ties.method = "min") %/% round(length(average) / 24)
  control <- unique(unlist(lapply(unique(bin[mito]), function(b) {
    genes <- setdiff(names(average)[bin == b], mito)
    sample(genes, min(50L, length(genes)))
  })))
  meta$mt_score <- Matrix::colMeans(counts[mito, ]) - Matrix::colMeans(counts[control, ])
  say("mitochondrial gene score at most 0:", sum(meta$mt_score <= 0), "nuclei")
  rownames(meta)[meta$mt_score <= 0]
}

detection <- function(x, cluster, genes) {
  counts <- GetAssayData(x, layer = "counts")[genes, ]
  sapply(levels(cluster), function(k) Matrix::rowMeans(counts[, cluster == k, drop = FALSE] > 0))
}
standard_steps <- function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x)
  x <- ScaleData(x)
  x <- RunPCA(x, verbose = FALSE)
  FindNeighbors(x, dims = 1:20, reduction = "pca")
}

if (is.null(imported) || !file.exists(imported)) stop("Give --imported=PATH/imported.rds", call. = FALSE)
if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
if (!file.exists("data/RNA/zonation/current/Zonation_Genes.csv")) stop("Zonation_Genes.csv not found. Run this script from the repository root.", call. = FALSE)
dir.create(directory, recursive = TRUE)
x <- readRDS(imported)
nuclei <- if (is.null(option("nuclei"))) select_nuclei(x) else readLines(option("nuclei"))
invisible(gc())
set.seed(123)
x <- subset(x, cells = nuclei)
x <- JoinLayers(x, assay = "RNA")
stopifnot(ncol(x) == length(nuclei), !anyDuplicated(colnames(x)))
invisible(gc())

x <- standard_steps(x)
for (r in c(0.03, 1)) x <- FindClusters(x, resolution = r, cluster.name = paste0("res", r), verbose = FALSE)
set.seed(123)
doublets <- scDblFinder::scDblFinder(GetAssayData(x, layer = "counts"), dbr = 0.02, clusters = x$res0.03)
x$scDblFinder.class <- doublets$scDblFinder.class
rm(doublets)

cluster <- droplevels(x$res1)
lineage <- c(Hepatocytes = "Hnf4a", "Immune cells" = "Ptprc", "Endothelial cells" = "Clec4g", "Stellate cells" = "Lrat")
share <- detection(x, cluster, lineage)
rule <- data.frame(cluster = levels(cluster), n = as.integer(table(cluster)), t(round(share, 3)),
  median_genes = as.numeric(tapply(x$nFeature_RNA, cluster, stats::median)),
  lineages = colSums(share >= c(0.30, 0.30, 0.20, 0.15)),
  scDblFinder = round(as.numeric(tapply(x$scDblFinder.class == "doublet", cluster, mean)), 3))
rule$removed <- ifelse(rule$lineages >= 2, "doublet", ifelse(rule$median_genes < 300, "low genes", ""))
utils::write.csv(rule, file.path(directory, "cluster_filter.csv"), row.names = FALSE)
print(rule[rule$removed != "", ], row.names = FALSE)
x <- subset(x, cells = colnames(x)[cluster %in% rule$cluster[rule$removed == ""]])
say("after cluster removal:", ncol(x), "nuclei")
invisible(gc())

set.seed(123)
x <- standard_steps(DietSeurat(x, layers = "counts"))
x <- FindClusters(x, resolution = 0.03, cluster.name = "clusters_0.03", verbose = FALSE)
x <- RunUMAP(x, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated", verbose = FALSE)
cluster <- x$clusters_0.03
share <- detection(x, cluster, c("Alb", "Apoa2", "Hnf4a", "Ptprc", "Vsig4", "Adgre1", "Btnl9", "Clec4g", "Pecam1", "Lrat",
  "Des", "Reln", "Krt19", "Ankrd1", "Epcam"))
type <- apply(share, 2, function(d) {
  if (d["Ptprc"] >= 0.30) return("Immune cells")
  if (d["Clec4g"] >= 0.20) return("Endothelial cells")
  if (d["Lrat"] >= 0.15) return("Stellate cells")
  if (d["Epcam"] >= 0.05 && d["Hnf4a"] < 0.20) return("Cholangiocytes")
  if (d["Alb"] >= 0.80) "Hepatocytes" else "Unassigned"
})
annotation <- data.frame(cluster = levels(cluster), n = as.integer(table(cluster)), cell_type = type,
  run43035 = round(as.numeric(tapply(x$sequencing_run == "43035", cluster, mean)), 2), round(t(share), 3))
utils::write.csv(annotation, file.path(directory, "cluster_annotation.csv"), row.names = FALSE)
print(annotation[1:4], row.names = FALSE)
x$cell_type <- unname(type[as.character(cluster)])
for (g in c("cell_type", "clusters_0.03", "sequencing_run", "group")) {
  ggplot2::ggsave(file.path(directory, paste0("dimplot_", g, ".pdf")),
    DimPlot(x, group.by = g, reduction = "umap.unintegrated", raster = TRUE), width = 8, height = 7)
}
saveRDS(cbind(x[[]], Embeddings(x, "umap.unintegrated")), file.path(directory, "nuclei_annotated.rds"))

heps <- DietSeurat(subset(x, cells = colnames(x)[x$cell_type == "Hepatocytes"]), layers = c("counts", "data"))
rm(x)
heps$cf453_id <- gsub("_", "-", heps$cf453_id)
saveRDS(heps, file.path(directory, "wdsd_heps.rds"))
saveRDS(AggregateExpression(heps, assays = "RNA", return.seurat = TRUE, group.by = c("cf453_id", "group")),
  file.path(directory, "wdsd_hep_pseudobulks.rds"))
say("hepatocytes:", ncol(heps))
rm(heps)
invisible(gc())

code <- readLines("scripts/workflows/00d_wdsd_zonation_preprocessing.R")
start <- grep("^## Score-based hepatocyte zonation assignment", code)
stopifnot(length(start) == 1L)
eval(parse(text = code[start:length(code)]), envir = globalenv())
say("done")
