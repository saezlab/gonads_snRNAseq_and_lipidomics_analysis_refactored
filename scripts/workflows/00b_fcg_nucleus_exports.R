#!/usr/bin/env Rscript
# Compact all-nucleus exports of the annotated FCG object for Workflow 19 --cohort=atlas
# (Figures S4A–E, S5A, S5C and S6A). Run from the repository root on a node with about
# 100 GB of memory; the object holds 466,412 nuclei and needs about 43 GB once loaded, and
# FindAllMarkers works on a subset copy (the 9 December 2026 run peaked at 84 GB in 43 minutes).
#
#   Rscript scripts/workflows/00b_fcg_nucleus_exports.R --object=PATH/annotated.rds \
#     --markers=PATH/FigS5C_celltype_markers.csv --genes-y=PATH/genes_Y.csv \
#     [--check-executed-markers] --output=FRESH_DIRECTORY
#
# --validate-only reads and checks everything and writes nothing. annotated.rds is
# doubletless.rds with a cell_type column added: the nuclei, metadata, counts and normalised
# data are identical (checked 9 December 2026), so the S4 metrics that figure_s4.R took from
# doubletless.rds are the same here. All 466,412 nuclei are exported, including the five
# XYT-WT reference males, and Workflow 19 draws the 43 FCG mice. Primary analyses use only
# those 43 mice, so the S5C markers are recomputed on them with figure_s5.R's FindAllMarkers
# settings. --markers names the executed all-nuclei table, kept for comparison;
# --check-executed-markers also reruns it on all nuclei to confirm the method reproduces it.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
})

fcg_export_usage <- paste(
  "Rscript scripts/workflows/00b_fcg_nucleus_exports.R --object=annotated.rds",
  "--markers=FigS5C_celltype_markers.csv --genes-y=genes_Y.csv [--check-executed-markers]",
  "--output=FRESH_DIRECTORY | --validate-only")

fcg_export_options <- function(args) {
  validate <- "--validate-only" %in% args
  check_markers <- "--check-executed-markers" %in% args
  args <- setdiff(args, c("--validate-only", "--check-executed-markers"))
  keys <- sub("=.*$", "", sub("^--", "", args))
  if (!length(args) || any(!grepl("^--[a-z-]+=.+$", args)) || anyDuplicated(keys) ||
    !all(c("object", "markers", "genes-y") %in% keys) || any(!keys %in% c("object", "markers", "genes-y", "output")) ||
    (validate == ("output" %in% keys))) stop(fcg_export_usage, call. = FALSE)
  options <- as.list(stats::setNames(sub("^[^=]*=", "", args), keys))
  for (key in c("object", "markers", "genes-y")) {
    if (!file.exists(options[[key]])) stop("Missing input: ", options[[key]], call. = FALSE)
  }
  if (!validate) {
    options$output <- analysis_assert_not_approved_output(options$output)
    if (file.exists(options$output)) stop("Choose a fresh output directory: ", options$output, call. = FALSE)
  }
  options$validate <- validate
  options$check_markers <- check_markers
  options
}

# FindAllMarkers exactly as figure_s5.R ran it (positive markers, Wilcoxon, at most 10,000
# nuclei per cell type, random.seed = 1), restricted to the given nuclei.
fcg_find_markers <- function(object, cells) {
  object <- subset(object, cells = cells)
  SeuratObject::Idents(object) <- "cell_type"
  markers <- Seurat::FindAllMarkers(object, only.pos = TRUE, max.cells.per.ident = 10000, random.seed = 1)
  stopifnot(nrow(markers) > 0L, all(c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj") %in% names(markers)))
  markers$cluster <- as.character(markers$cluster)
  markers
}

# The 25 genes S5C draws: the five largest avg_log2FC per cell type among positive markers
# with avg_log2FC > 1 detected in at least half of that cell type's nuclei.
fcg_marker_top <- function(markers) {
  top <- markers[markers$avg_log2FC > 1 & markers$pct.1 >= .5, ]
  top <- top[order(top$cluster, -top$avg_log2FC), ]
  do.call(rbind, lapply(split(top, top$cluster), utils::head, 5L))
}

# Compares two marker tables row by row (cell type x gene) and by the S5C selection.
fcg_marker_comparison <- function(label, recomputed, reference) {
  key <- function(m) paste(m$cluster, m$gene, sep = "\t")
  both <- merge(recomputed, reference, by = c("cluster", "gene"), suffixes = c("", ".ref"))
  top_new <- fcg_marker_top(recomputed)
  top_ref <- fcg_marker_top(reference)
  data.frame(comparison = label, rows = nrow(recomputed), reference_rows = nrow(reference),
    shared_rows = nrow(both), only_recomputed = length(setdiff(key(recomputed), key(reference))),
    only_reference = length(setdiff(key(reference), key(recomputed))),
    max_abs_diff_avg_log2FC = if (nrow(both)) max(abs(both$avg_log2FC - both$avg_log2FC.ref)) else NA_real_,
    max_abs_diff_pct.1 = if (nrow(both)) max(abs(both$pct.1 - both$pct.1.ref)) else NA_real_,
    s5c_genes_shared = length(intersect(top_new$gene, top_ref$gene)),
    s5c_selection_identical = identical(paste(top_new$cluster, top_new$gene), paste(top_ref$cluster, top_ref$gene)),
    s5c_genes_added = paste(setdiff(top_new$gene, top_ref$gene), collapse = ";"),
    s5c_genes_dropped = paste(setdiff(top_ref$gene, top_new$gene), collapse = ";"))
}

# Every gene that can enter the S5C dot plot: Workflow 19 keeps the five strongest per cell
# type among positive markers with avg_log2FC > 1 detected in at least half of its nuclei.
fcg_marker_candidates <- function(markers) {
  stopifnot(all(c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj") %in% names(markers)),
    !anyNA(markers[c("cluster", "gene", "avg_log2FC", "pct.1")]))
  unique(markers$gene[markers$avg_log2FC > 1 & markers$pct.1 >= .5])
}

fcg_nucleus_table <- function(object, genes_y_executed) {
  md <- object[[]]
  needed <- c("sample_name", "group", "gonadal_type", "allosome_type", "nCount_RNA", "nFeature_RNA", "cell_type")
  stopifnot(all(needed %in% names(md)), !anyNA(md[needed]))
  counts <- SeuratObject::LayerData(object[["RNA"]], layer = "counts")
  # nCount_RNA and nFeature_RNA were computed before genes were filtered to the 20,123 kept, so the
  # matrix can only hold fewer. figure_s4.R plots the metadata values and PercentageFeatureSet divides
  # by nCount_RNA; both are kept, and the shortfall is reported in count_matrix_check.csv.
  matrix_umis <- Matrix::colSums(counts)
  matrix_genes <- Matrix::colSums(counts > 0)
  stopifnot(identical(colnames(counts), rownames(md)), all(matrix_umis <= md$nCount_RNA),
    all(matrix_genes <= md$nFeature_RNA))
  matrix_check <- data.frame(metric = c("nuclei", "genes_in_matrix", "nuclei_umis_below_metadata",
      "nuclei_genes_below_metadata", "median_fraction_umis_in_matrix", "min_fraction_umis_in_matrix"),
    value = c(ncol(counts), nrow(counts), sum(matrix_umis < md$nCount_RNA), sum(matrix_genes < md$nFeature_RNA),
      stats::median(matrix_umis / md$nCount_RNA), min(matrix_umis / md$nCount_RNA)))
  features <- object[["RNA"]][[]]
  stopifnot(identical(rownames(features), rownames(counts)), identical(features$gene_name, rownames(counts)))
  # figure_s4.R: chrY genes other than Sry and Erdr1y; PercentageFeatureSet(pattern = "^mt-").
  genes_y <- features$gene_name[features$gene_chr %in% "chrY" & !features$gene_name %in% c("Sry", "Erdr1y")]
  if (!identical(genes_y, genes_y_executed)) stop("The Y-linked gene list differs from the executed genes_Y.csv.")
  mito <- grep("^mt-", rownames(counts), value = TRUE)
  stopifnot(length(mito) == 13L, all(c("Xist", "Sry") %in% rownames(counts)))
  umap <- SeuratObject::Embeddings(object, "umap.unintegrated")
  stopifnot(identical(rownames(umap), rownames(md)))
  list(genes_y = genes_y, mito = mito, matrix_check = matrix_check, nuclei = data.frame(cell = rownames(md),
    sample_name = md$sample_name, group = md$group, gonadal_type = md$gonadal_type,
    allosome_type = md$allosome_type, cell_type = as.character(md$cell_type),
    nCount_RNA = md$nCount_RNA, nFeature_RNA = md$nFeature_RNA,
    percent_mt = 100 * Matrix::colSums(counts[mito, , drop = FALSE]) / md$nCount_RNA,
    xist_counts = as.numeric(counts["Xist", ]), chrY_counts = Matrix::colSums(counts[genes_y, , drop = FALSE]),
    sry_counts = as.numeric(counts["Sry", ]), umap_1 = umap[, 1L], umap_2 = umap[, 2L], row.names = NULL))
}

# Per mouse and cell type, the sums Seurat::DotPlot averages: expm1 of the normalised data and
# the number of nuclei with data > 0. Every gene x mouse x cell type combination is written.
fcg_marker_expression <- function(object, nuclei, genes) {
  data <- SeuratObject::LayerData(object[["RNA"]], layer = "data")
  stopifnot(all(genes %in% rownames(data)), identical(colnames(data), nuclei$cell))
  data <- data[genes, , drop = FALSE]
  key <- factor(paste(nuclei$sample_name, nuclei$cell_type, sep = "\t"))
  membership <- Matrix::t(Matrix::fac2sparse(key))
  expm <- data
  expm@x <- expm1(expm@x)
  detected <- data
  detected@x <- as.numeric(detected@x > 0)
  sums <- as.matrix(expm %*% membership)
  hits <- as.matrix(detected %*% membership)
  parts <- do.call(rbind, strsplit(levels(key), "\t", fixed = TRUE))
  data.frame(gene = rep(genes, times = nlevels(key)), sample_name = rep(parts[, 1L], each = length(genes)),
    cell_type = rep(parts[, 2L], each = length(genes)),
    n_nuclei = rep(as.integer(table(key)[levels(key)]), each = length(genes)),
    n_detected = as.integer(as.vector(hits)), sum_expm1 = as.vector(sums))
}

# Checks the summed export against Seurat::DotPlot over the same nuclei (all 466,412, as
# DotPlot sees the object) for the 25 genes that S5C draws.
fcg_dotplot_check <- function(object, markers, expression) {
  genes <- fcg_marker_top(markers)$gene
  seurat <- Seurat::DotPlot(object, features = genes, group.by = "cell_type")$data
  pooled <- stats::aggregate(cbind(n_nuclei, n_detected, sum_expm1) ~ gene + cell_type,
    data = expression[expression$gene %in% genes, ], FUN = sum)
  pooled$avg_exp <- pooled$sum_expm1 / pooled$n_nuclei
  pooled$pct_exp <- 100 * pooled$n_detected / pooled$n_nuclei
  both <- merge(pooled, data.frame(gene = as.character(seurat$features.plot), cell_type = as.character(seurat$id),
    seurat_avg_exp = seurat$avg.exp, seurat_pct_exp = seurat$pct.exp), by = c("gene", "cell_type"))
  stopifnot(nrow(both) == 5L * length(genes),
    isTRUE(all.equal(both$avg_exp, both$seurat_avg_exp, tolerance = 1e-10)),
    isTRUE(all.equal(both$pct_exp, both$seurat_pct_exp, tolerance = 1e-10)))
  both
}

fcg_write_gz <- function(data, path) {
  connection <- gzfile(path, "w")
  on.exit(close(connection))
  utils::write.csv(data, connection, row.names = FALSE)
}

run_fcg_nucleus_exports <- function(args = commandArgs(TRUE)) {
  if (identical(args, "--help")) return(invisible(cat(fcg_export_usage, "\n")))
  options <- fcg_export_options(args)
  provenance <- analysis_provenance(c(object = options$object, markers = options$markers, genes_y = options[["genes-y"]]))
  provenance$role <- c("annotated FCG Seurat object", "executed all-nuclei FindAllMarkers table (reference for S5C)",
    "executed Y-linked gene list (S4E)")
  executed <- utils::read.csv(options$markers, check.names = FALSE)
  genes_y_executed <- utils::read.csv(options[["genes-y"]])[[1L]]
  message("Reading ", options$object)
  object <- readRDS(options$object)
  stopifnot(inherits(object, "Seurat"))
  if ("scale.data" %in% SeuratObject::Layers(object[["RNA"]])) object[["RNA"]]$scale.data <- NULL
  table <- fcg_nucleus_table(object, genes_y_executed)
  # Primary analyses use the 43 FCG mice only; the five XYT-WT males are kept for the
  # dedicated XYT versus XYT-WT comparison. The S5C markers are therefore recomputed here.
  fcg <- table$nuclei$group != "XYT-WT"
  stopifnot(length(unique(table$nuclei$sample_name[fcg])) == 43L)
  message("FindAllMarkers on the ", sum(fcg), " nuclei of the 43 FCG mice")
  markers <- fcg_find_markers(object, table$nuclei$cell[fcg])
  marker_check <- fcg_marker_comparison("43 FCG mice versus executed all-nuclei table", markers, executed)
  if (options$check_markers) {
    message("FindAllMarkers on all ", nrow(table$nuclei), " nuclei, to check the method against the executed table")
    rerun <- fcg_find_markers(object, table$nuclei$cell)
    marker_check <- rbind(fcg_marker_comparison("All nuclei recomputed versus executed table", rerun, executed), marker_check)
  }
  print(marker_check)
  candidates <- fcg_marker_candidates(markers)
  expression <- fcg_marker_expression(object, table$nuclei, candidates)
  check <- fcg_dotplot_check(object, markers, expression)
  message(nrow(table$nuclei), " nuclei from ", length(unique(table$nuclei$sample_name)), " mice; ",
    length(candidates), " candidate marker genes; Seurat::DotPlot agrees for ", length(unique(check$gene)), " genes")
  if (options$validate) return(invisible(table))
  staging <- tempfile(paste0(".", basename(options$output), "-"), tmpdir = dirname(options$output))
  dir.create(staging, recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  fcg_write_gz(table$nuclei, file.path(staging, "fcg_all_nuclei.csv.gz"))
  fcg_write_gz(expression, file.path(staging, "fcg_marker_expression_by_mouse.csv.gz"))
  utils::write.csv(data.frame(x = table$genes_y), file.path(staging, "genes_Y.csv"), row.names = FALSE)
  utils::write.csv(markers, file.path(staging, "FigS5C_celltype_markers.csv"), row.names = FALSE)
  stopifnot(file.copy(options$markers, file.path(staging, "FigS5C_celltype_markers_executed_all_nuclei.csv")))
  utils::write.csv(marker_check, file.path(staging, "marker_check.csv"), row.names = FALSE)
  utils::write.csv(check, file.path(staging, "dotplot_check.csv"), row.names = FALSE)
  utils::write.csv(table$matrix_check, file.path(staging, "count_matrix_check.csv"), row.names = FALSE)
  utils::write.csv(provenance, file.path(staging, "input_sha256.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "sessionInfo.txt"))
  writeLines(c("# FCG all-nucleus exports", "",
    paste("Written by scripts/workflows/00b_fcg_nucleus_exports.R at repository commit",
      tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE), error = function(e) "unknown")), "",
    "- `fcg_all_nuclei.csv.gz`: one row per nucleus (466,412, XYT-WT included): mouse, group, cell type,",
    "  UMIs, genes, % mitochondrial reads (13 mt- genes), Xist, summed Y-linked and Sry counts, unintegrated UMAP.",
    "- `fcg_marker_expression_by_mouse.csv.gz`: per candidate S5C gene, mouse and cell type, the nuclei,",
    "  the nuclei with expression and the summed expm1 of the normalised data.",
    "- `genes_Y.csv`: the Y-linked genes summed for S4E; identical to the executed list.",
    "- `FigS5C_celltype_markers.csv`: FindAllMarkers on the 43 FCG mice, with figure_s5.R's settings.",
    "- `FigS5C_celltype_markers_executed_all_nuclei.csv`: the executed all-nuclei table, copied unchanged.",
    "- `marker_check.csv`: the S5C selection and marker rows compared with the executed table.",
    "- `dotplot_check.csv`: the summed export against Seurat::DotPlot for the 25 genes S5C draws.",
    "- `count_matrix_check.csv`: how far the filtered count matrix falls short of the object's nCount_RNA and",
    "  nFeature_RNA, which the export keeps (as figure_s4.R plotted them).",
    "- `input_sha256.csv`: the three inputs."), file.path(staging, "README.md"))
  if (!file.rename(staging, options$output)) stop("Could not publish to ", options$output)
  message("Wrote ", options$output)
}

if (sys.nframe() == 0L) run_fcg_nucleus_exports()
