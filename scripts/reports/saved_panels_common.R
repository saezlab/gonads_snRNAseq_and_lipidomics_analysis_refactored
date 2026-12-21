# Readers and source tracking for the saved-result manuscript panels.
msp_readers <- function() {
  cache <- new.env(parent = emptyenv())
  hashes <- character()
  panel_paths <- character()
  hash <- function(path) digest::digest(path, file = TRUE, algo = "sha256")
  read <- function(paths, reader, key) {
    paths <- normalizePath(paths, winslash = "/", mustWork = TRUE)
    panel_paths <<- union(panel_paths, paths)
    missing <- setdiff(paths, names(hashes))
    if (length(missing)) hashes[missing] <<- vapply(missing, hash, character(1L))
    id <- paste(c(key, paths), collapse = "\n")
    if (!exists(id, envir = cache, inherits = FALSE)) assign(id, reader(paths), envir = cache)
    get(id, envir = cache, inherits = FALSE)
  }
  list(
    read = read,
    csv = function(path) read(path, function(p) utils::read.csv(p, check.names = FALSE,
      na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM"), "CSV"),
    rdata = function(path, object) read(path, function(p) {
      env <- new.env(parent = emptyenv())
      load(p, envir = env)
      get(object, envir = env, inherits = FALSE)
    }, object),
    sheet = function(path, sheet) read(path, function(p) as.data.frame(readxl::read_excel(p, sheet = sheet)),
      paste("Excel", sheet)),
    panel_paths = function() {
      files <- panel_paths
      panel_paths <<- character()
      files
    },
    hashes = function() {
      stopifnot(identical(unname(hashes), unname(vapply(names(hashes), hash, character(1L)))))
      hashes
    }
  )
}

msp_file_paths <- function(root, sections) {
  section <- function(id, path) file.path(root, sections[[id]], path)
  list(
    lipid = section("01", "lipidomic"), lipid_tables = section("01", "supplementary_tables"),
    rna = section("02", "pseudobulk"),
    xenium = section("02", "xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_hepatocytes_results.xlsx"),
    # These ids spent part of 20 December 2026 one higher, while a lipid Figure 3 had a section
    # of its own. That figure became Supplementary Figure S10 the same evening and the section
    # went with it, so the ids are 03-06 again. The folders these entries read never changed.
    mofa = section("03", "mofa"), mofa_tables = section("03", "supplementary_tables"),
    global = section("03", "in_vitro_validation/fig3fg_matched"),
    vivo = section("03", "cyp2c38_in_vivo/ulm_followup"),
    zone_counts = section("04", "fcg_zonation/Figure4C_gene_counts.csv"),
    zone = section("05", "fcg05"), zonal_validation = section("05", "fcg07"),
    diet = section("06", "cf453_direct_diet/tables/lipid_results.csv"),
    fcg_matrix = "data/lipidomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv",
    overview = "data/Suppl_Table_1_OverviewData.xlsx", rna_meta = "data/RNA/meta_data_df.csv",
    xenium_panel = "support/FCGL_Xenium_Panel.csv"
  )
}

msp_pca <- function(matrix) {
  stopifnot(!anyDuplicated(colnames(matrix)), ncol(matrix) > 2L)
  fit <- stats::prcomp(t(matrix[stats::complete.cases(matrix), , drop = FALSE]), rank. = 2L)
  list(points = data.frame(sample = row.names(fit$x), fit$x, row.names = NULL),
    variance = data.frame(PC = c("PC1", "PC2"), percent = 100 * fit$sdev[1:2]^2 / sum(fit$sdev^2)))
}

msp_lipid_effects <- function(io, paths, contrast) {
  result <- io$rdata(file.path(paths$lipid, "ttop_full_list.RData"), "ttop_full_list")[[contrast]][[contrast]]
  msp_require(result, c("logFC", "t", "P.Value", "adj.P.Val"), "ID")
  result
}

msp_rna_effects <- function(io, paths, contrast) {
  result <- io$rdata(file.path(paths$rna, "ttop_full_list.RData"), "ttop_full_list")[[contrast]][["Hepatocytes"]]
  msp_require(result, c("logFC", "t_Hepatocytes", "P.Value", "adj.P.Val"), "ID")
  result$t <- result$t_Hepatocytes
  result
}

msp_format_p <- function(x, digits = 2) formatC(x, digits = digits, format = "g")

# The curved display gate is the one used by volcano_nice(). The input p or
# q family stays as saved, including for plots restricted to an assay panel.
msp_volcano <- function(data, x_title, colours, probability = "adj.P.Val", direction = 1,
                        curved = TRUE, labels = 0L, label_ids = NULL, cap = Inf, rotated = FALSE, italic = FALSE) {
  msp_require(data, c("ID", "logFC", probability), "ID")
  data <- data[is.finite(data$logFC) & is.finite(data[[probability]]), ]
  stopifnot(nrow(data) > 0, all(data[[probability]] >= 0 & data[[probability]] <= 1))
  data$plot_effect <- direction * data$logFC
  data$plot_logp <- pmin(cap, -log10(pmax(data[[probability]], .Machine$double.xmin)))
  x_limit <- max(1, ceiling(max(abs(data$plot_effect))))
  threshold <- -log10(.05)
  minimum <- x_limit / 10
  gate <- function(x) abs(threshold - 1 + abs(x) / (abs(x) - minimum))
  highlighted <- if (curved) abs(data$plot_effect) > minimum & data$plot_logp > gate(data$plot_effect) else
    data[[probability]] < .05
  data$display_group <- ifelse(highlighted, ifelse(data$plot_effect > 0, names(colours)[2L], names(colours)[1L]), "Other")
  best <- head(order(data[[probability]], seq_len(nrow(data))), labels)
  data$labelled <- if (is.null(label_ids)) seq_len(nrow(data)) %in% best & highlighted else data$ID %in% label_ids
  data <- data[order(data$display_group != "Other"), ]
  y_limit <- max(threshold, data$plot_logp) * 1.16
  y_title <- if (probability == "P.Value") expression(-log[10](italic(p))) else expression(-log[10](BH~italic(q)))
  p <- ggplot2::ggplot(data, ggplot2::aes(plot_effect, plot_logp))
  if (curved) {
    xs <- seq(minimum + .001, x_limit, length.out = 500L)
    curves <- data.frame(x = c(-rev(xs), xs), y = c(gate(rev(xs)), gate(xs)), side = rep(c("left", "right"), each = length(xs)))
    p <- p + ggplot2::geom_line(data = subset(curves, y <= y_limit), ggplot2::aes(x, y, group = side),
      inherit.aes = FALSE, linetype = "dashed", colour = "grey46", linewidth = .22)
  } else {
    p <- p + ggplot2::geom_hline(yintercept = threshold, linetype = "dashed", colour = "grey42", linewidth = .25)
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(colour = display_group), size = .72, stroke = 0) +
    ggplot2::scale_colour_manual(values = c(colours, Other = "#BDBDBD"), breaks = names(colours), name = NULL) +
    ggplot2::labs(x = x_title, y = y_title) + msp_theme() + ggplot2::theme(legend.position = "top")
  if (any(data$labelled)) {
    p <- p + msp_labels(transform(data, display_label = ifelse(labelled, ID, "")),
      ggplot2::aes(plot_effect, plot_logp, label = display_label, colour = display_group), italic = italic)
  }
  limits <- if (rotated) ggplot2::coord_flip(xlim = c(-x_limit, x_limit), ylim = c(0, y_limit)) else
    ggplot2::coord_cartesian(xlim = c(-x_limit, x_limit), ylim = c(0, y_limit))
  list(plot = p + limits, data = data)
}
