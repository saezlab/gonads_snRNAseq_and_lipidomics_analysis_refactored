source("scripts/core/cell_type_counts.R", local = TRUE)
# Hepatocyte inputs and shared limma-voom models for the follow-up panels.
followup_hepatocyte_counts <- function(path) {
  object <- ctc_counts_and_metadata(path)
  meta <- object$metadata
  stopifnot(all(c("sample_name", "cell_type") %in% names(meta)), !anyNA(meta$cell_type))
  meta <- meta[meta$cell_type == "Hepatocytes", , drop = FALSE]
  counts <- object$counts
  stopifnot(nrow(meta) > 0L, !anyDuplicated(meta$sample_name), !anyNA(meta$sample_name),
    all(rownames(meta) %in% colnames(counts)), !anyDuplicated(rownames(counts)))
  counts <- counts[, rownames(meta), drop = FALSE]
  stopifnot(identical(colnames(counts), rownames(meta)), all(is.finite(counts) & counts >= 0 & counts == floor(counts)),
    all(colSums(counts) > 0))
  message(basename(if (basename(path) == "counts.csv") dirname(path) else path), ": ", nrow(counts), " features × ", ncol(counts), " hepatocyte samples (",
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
  limma::lmFit(limma::voom(y, design, adaptive.span = FALSE), design)
}

followup_fit_table <- function(fit, term, feature = "gene") {
  tt <- limma::topTable(fit, coef = term, number = Inf, sort.by = "none")
  data <- data.frame(feature_id = rownames(tt), tt[c("logFC", "t", "P.Value", "adj.P.Val")], row.names = NULL)
  names(data)[1L] <- feature
  data
}

followup_adult_liver_fits <- function(fcg, gdx) {
  gonad <- factor(fcg$metadata$gonadal_type, levels = c("Ovaries", "Testes"))
  surgery <- factor(gsub("-", "_", gdx$metadata$group), levels = c("f_g_v", "f_s_v", "m_g_v", "m_s_v"))
  stopifnot(ncol(fcg$counts) == 43L, ncol(gdx$counts) == 22L,
    identical(as.integer(table(gonad)), c(21L, 22L)),
    identical(as.integer(table(surgery)), c(5L, 6L, 5L, 6L)))
  design <- stats::model.matrix(~ gonad)
  adult <- limma::eBayes(followup_voom(fcg$counts, gonad, design))
  design <- followup_cell_design(surgery)
  contrast <- limma::makeContrasts(gdx = m_g_v - m_s_v, levels = design)
  surgery_fit <- followup_voom(gdx$counts, surgery, design)
  gdx_fit <- limma::eBayes(limma::contrasts.fit(surgery_fit, contrast))
  list(fcg = followup_fit_table(adult, "gonadTestes"), gdx = followup_fit_table(gdx_fit, "gdx"))
}
