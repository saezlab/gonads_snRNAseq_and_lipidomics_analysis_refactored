#!/usr/bin/env Rscript
# Independent processing of the CF453 nuclei, from counts to zone pseudobulks, without the
# collaborator's cell-type labels. Source of the hepatocytes in Figure 6 since 16 December 2026 (workflow 00d plan,
# "Independent reprocessing").
#
# 1. Nucleus QC of the collaborator's scripts (scripts/core/cf453_scanvi_labels/00-01): at least
#    500 counts, at least 200 genes, under 5% mitochondrial counts and a mitochondrial gene score
#    of at most 0. The score follows scanpy's score_genes: mean of 11 mitochondrial genes minus the
#    mean of 50 control genes per expression bin. There is no upper count limit.
# 2. Seurat steps of workflows 00b, 00c and 00f (2,000 variable genes, 20 PCs, no integration).
# 3. Doublets and low-quality nuclei removed as whole clusters (resolution 1), then re-clustering
#    at 0.03. Rules use marker genes and gene number only:
#      doublet    markers of two or more lineages (share of nuclei: Hnf4a 30%, Ptprc 30%, Clec4g 20%, Lrat 15%)
#      low genes  median below 300 genes per nucleus
#    scDblFinder calls are written to cluster_filter.csv but not used to remove nuclei.
# 4. Hepatocyte extraction, then the zonation section of workflow 00d, run unchanged.
# 5. Comparison with the published labels, zones and pseudobulks in this repository.
#
# The thresholds were set on this data set after looking at the clusters. An earlier rule (genes per
# count below 0.5) was rejected because it falls with sequencing depth and removed good hepatocytes.
#
# Usage: Rscript scripts/reports/cf453_reprocessing.R --imported=PATH/imported.rds --output=FRESH_DIR
#          [--nuclei=FILE]   nucleus names, one per line, instead of the QC in step 1
#          [--compare-only]  step 5 on an existing output
# Needs about 120 GB of memory and 3 hours. DO_ROOT locates james_misc/gene_lists/Zonation_Genes.csv.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})
args <- commandArgs(TRUE)
if (!all(grepl("^--((imported|output|nuclei)=.+|compare-only)$", args))) stop("See the usage lines at the top of this script.", call. = FALSE)
option <- function(name) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]+=", "", hit[[1L]]) else NULL
}
compare_only <- "--compare-only" %in% args
output <- analysis_assert_not_approved_output(option("output"))
imported <- option("imported")
DO_ROOT <- Sys.getenv("DO_ROOT", "/omics/odcf/analysis/OE0538_projects/DO-0012")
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

if (!compare_only) {
  if (is.null(imported) || !file.exists(imported)) stop("Give --imported=PATH/imported.rds", call. = FALSE)
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  if (!file.exists(file.path(DO_ROOT, "james_misc/gene_lists/Zonation_Genes.csv"))) stop("Zonation_Genes.csv not found under DO_ROOT.", call. = FALSE)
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
}

# 5. Comparison with the published nuclei (matched by sample and barcode) and pseudobulks.
read_scores <- function(path) {
  d <- utils::read.csv(gzfile(path), row.names = 1, stringsAsFactors = FALSE)
  pattern <- "[A-Z][0-9]{2}_[A-Z][0-9]{2}_LIG[0-9]+_P[0-9]+-[A-Z][0-9]+$"
  rownames(d) <- paste0(d$sample_name, "|", regmatches(rownames(d), regexpr(pattern, rownames(d))))
  d
}
new <- read_scores(file.path(directory, "zonation_score_per_nucleus.csv.gz"))
old <- read_scores("data/cohorts/cf453/zonation_score_per_nucleus.csv.gz")
both <- intersect(rownames(new), rownames(old))
zone <- cbind(new = new[both, "zonation_type_score"], old = old[both, "zonation_type_score"])
zone <- zone[stats::complete.cases(zone), ]
mice <- sort(unique(old$sample_name))
per_mouse <- function(d) as.numeric(table(factor(d$sample_name, mice)))
pericentral <- function(d) as.numeric(tapply(d$zonation_type_score == "Pericentral", factor(d$sample_name, mice), mean, na.rm = TRUE))
source("scripts/core/wdsd_intake.R")
zone_profiles <- function(...) {
  zones <- suppressMessages(wp2_load_inputs(...))$rna_data
  do.call(cbind, lapply(names(zones), function(z) {
    values <- as.matrix(zones[[z]])
    colnames(values) <- paste(z, colnames(values))
    values
  }))
}
zones_old <- zone_profiles(input_hepatocytes = analysis_path("published_labels_wdsd_hepatocytes_transport"),
  input_zonation = analysis_path("published_labels_wdsd_zonation_transport"))
zones_new <- zone_profiles(input_zonation = file.path(directory, "wdsd_zonation_pseudobulks_score.rds"))
zones_new <- zones_new[rownames(zones_old), colnames(zones_old)]
expressed <- rowMeans(zones_old) > 0.1
by_profile <- sapply(colnames(zones_old), function(i) stats::cor(zones_new[expressed, i], zones_old[expressed, i]))
by_gene <- sapply(which(expressed), function(i) stats::cor(zones_new[i, ], zones_old[i, ]))
comparison <- c(
  hepatocytes_new = nrow(new), hepatocytes_published = nrow(old), shared = length(both),
  shared_percent_of_published = round(100 * length(both) / nrow(old), 1), shared_percent_of_new = round(100 * length(both) / nrow(new), 1),
  jaccard = round(length(both) / (nrow(new) + nrow(old) - length(both)), 3),
  pericentral_new = sum(new$zonation_type_score %in% "Pericentral"), periportal_new = sum(new$zonation_type_score %in% "Periportal"),
  zone_agreement_percent = round(100 * mean(zone[, "new"] == zone[, "old"]), 1),
  zonation_score_correlation = round(stats::cor(new[both, "zonation_score"], old[both, "zonation_score"], use = "complete.obs"), 4),
  hepatocytes_per_mouse_correlation = round(stats::cor(per_mouse(new), per_mouse(old)), 3),
  pericentral_share_per_mouse_correlation = round(stats::cor(pericentral(new), pericentral(old)), 3),
  pseudobulk_profile_correlation_minimum = round(min(by_profile), 4), pseudobulk_gene_correlation_median = round(stats::median(by_gene, na.rm = TRUE), 3))
comparison <- data.frame(measure = names(comparison), value = unname(comparison))
utils::write.csv(comparison, file.path(directory, "comparison_with_published.csv"), row.names = FALSE)
print(comparison, row.names = FALSE)
say("done")
