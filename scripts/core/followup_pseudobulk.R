# Hepatocyte inputs and the common limma-voom calculation used in Figure S8.
followup_hepatocyte_counts <- function(path) {
  object <- readRDS(path)
  meta <- object[[]]
  stopifnot(all(c("sample_name", "cell_type") %in% names(meta)), !anyNA(meta$cell_type))
  meta <- meta[meta$cell_type == "Hepatocytes", , drop = FALSE]
  counts <- SeuratObject::LayerData(object[["RNA"]], layer = "counts")
  stopifnot(nrow(meta) > 0L, !anyDuplicated(meta$sample_name), !anyNA(meta$sample_name),
    all(rownames(meta) %in% colnames(counts)), !anyDuplicated(rownames(counts)))
  counts <- as.matrix(counts[, rownames(meta), drop = FALSE])
  stopifnot(identical(colnames(counts), rownames(meta)), all(is.finite(counts) & counts >= 0 & counts == floor(counts)),
    all(colSums(counts) > 0))
  message(basename(path), ": ", nrow(counts), " features × ", ncol(counts), " hepatocyte samples (",
    paste(utils::head(meta$sample_name, 4L), collapse = ", "), ", …)")
  list(counts = counts, metadata = meta)
}

followup_cell_design <- function(group) {
  stopifnot(is.factor(group), !anyNA(group), all(table(group) > 0L))
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  design
}

followup_voom <- function(counts, group, design) {
  stopifnot(ncol(counts) == length(group), ncol(counts) == nrow(design),
    !anyNA(group), qr(design)$rank == ncol(design))
  y <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(y, group = group)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  limma::lmFit(limma::voom(y, design), design)
}

followup_fit_table <- function(fit, term, feature = "gene") {
  tt <- limma::topTable(fit, coef = term, number = Inf, sort.by = "none")
  data <- data.frame(feature_id = rownames(tt), tt[c("logFC", "t", "P.Value", "adj.P.Val")], row.names = NULL)
  names(data)[1L] <- feature
  data
}
