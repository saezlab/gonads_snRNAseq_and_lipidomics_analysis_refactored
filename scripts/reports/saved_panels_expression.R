# December cell-type PCA, pseudobulk, proteomics comparison and Xenium layouts.
msp_cell_types <- c(Hepatocytes = "Hep", `Endothelial cells` = "End", `Immune cells` = "Imm",
  `Stellate cells` = "Ste", Cholangiocytes = "Cho")
msp_zonal_colours <- stats::setNames(unname(ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")]),
  c("Ovaries PC", "Ovaries PP", "Testes PC", "Testes PP"))

msp_rna_pca <- function(io, paths, pooled) {
  files <- c(paths$overview, paths$rna_meta, file.path("data/RNA", paste0("scaled_RNA_", 1:3, ".csv")))
  data <- io$read(files, function(p) {
    list(matrix = load_rna_data(data_dir = dirname(p[3L]), verbose = FALSE),
      roster = load_metadata(overview_file = p[1L], rna_metadata_file = p[2L], verbose = FALSE))
  }, "scaled FCG pseudobulks with mouse metadata")
  io$read(files, function(p) {
    roster <- data$roster
    matrix <- data$matrix
    stopifnot(!anyDuplicated(roster$sample), setequal(roster$sample, colnames(matrix)))
    if (pooled) {
      fit <- msp_pca(matrix)
      fit$points <- dplyr::left_join(fit$points, roster, by = "sample")
      return(fit)
    }
    do.call(rbind, lapply(names(msp_cell_types), function(cell_type) {
      meta <- roster[roster$cell_type == cell_type, ]
      fit <- msp_pca(matrix[, colnames(matrix) %in% meta$sample, drop = FALSE])
      dplyr::left_join(fit$points, meta, by = "sample")
    }))
  }, if (pooled) "pooled FCG pseudobulk PCA" else "per-cell-type FCG pseudobulk PCA")
}

msp_expression_pca <- function(panel, io, paths) {
  if (panel == "S4G") {
    fit <- msp_rna_pca(io, paths, pooled = TRUE)
    points <- fit$points
    centres <- stats::aggregate(cbind(PC1, PC2) ~ cell_type, data = points, FUN = mean)
    centres$label <- unname(msp_cell_types[centres$cell_type])
    p <- ggplot2::ggplot(points, ggplot2::aes(PC1, PC2, colour = cell_type)) +
      ggplot2::geom_point(size = 1, alpha = .66) + msp_labels(centres, ggplot2::aes(PC1, PC2, label = label, colour = cell_type)) +
      ggplot2::scale_colour_manual(values = CELLTYPE_COLORS, guide = "none") +
      ggplot2::labs(x = sprintf("PC1 (%.0f%%)", fit$variance$percent[1L]),
        y = sprintf("PC2 (%.0f%%)", fit$variance$percent[2L])) + msp_theme()
    return(msp_panel(p, list(points = points, variance = fit$variance), 88, 62))
  }
  chromosome <- panel == "2B"
  colour <- if (chromosome) ALLOSOME_COLORS else GONADAL_COLORS
  contrast <- if (chromosome) "XY vs XX" else "Testes vs Ovaries"
  d <- msp_rna_pca(io, paths, pooled = FALSE)
  d$group <- if (chromosome) d$allosome_type else d$gonadal_type
  stopifnot(all(d$group %in% names(colour)))
  d$cell <- factor(msp_cell_types[d$cell_type], levels = rev(msp_cell_types))
  ridges <- ggplot2::ggplot(d, ggplot2::aes(PC1, cell, fill = group)) +
    ggridges::geom_density_ridges(scale = .9, alpha = .72, colour = NA) +
    ggplot2::scale_fill_manual(values = colour, name = NULL) + ggplot2::labs(x = "PC1 score", y = NULL) +
    msp_theme() + ggplot2::theme(legend.position = "top", panel.grid.major.y = ggplot2::element_line(linewidth = .24))
  genes <- if (chromosome) c("Xist", "Tsix", "Kdm6a", "Kdm5d", "Uty", "Ddx3y") else
    c("Cyp2b13", "Cyp2b9", "Stambpl1", "Mup20", "Slco1a1", "Cyp2d9")
  volcano <- msp_volcano(msp_rna_effects(io, paths, contrast), "Hepatocyte log2FC", colour,
    probability = "P.Value", label_ids = genes, cap = 25, italic = TRUE)
  p <- patchwork::wrap_plots(ridges, volcano$plot + ggplot2::theme(legend.position = "none"), ncol = 1)
  msp_panel(p, list(PC1 = d, volcano = volcano$data), 59, 103)
}

msp_expression_agreement <- function(panel, io, paths) {
  gdx <- panel == "2D"
  label_genes <- c("Cyp2b9", "Cyp2b13", "Stambpl1", "Cyp2d9", "Slco1a1", "Mup20")
  if (gdx) {
    f <- io$csv(file.path(paths$rna, "tval_full_df.csv"))
    g <- io$csv(file.path(paths$rna, "gdxrh/gdhxr_groups_tval_df.csv"))
    msp_require(f, "Testes vs Ovaries_tval_Hepatocytes", "ID")
    msp_require(g, "testes_gonadosectomy", "ID")
    d <- merge(data.frame(ID = f$ID, RNA = f[["Testes vs Ovaries_tval_Hepatocytes"]]),
      data.frame(ID = g$ID, reference = g$testes_gonadosectomy), by = "ID")
  } else {
    d <- io$csv(file.path(paths$rna, "proteomics_rna_concordance.csv"))
    msp_require(d, c("RNA", "proteo"), "ID")
    d$reference <- d$proteo
  }
  d <- d[stats::complete.cases(d[c("RNA", "reference")]), ]
  cor <- stats::cor.test(d$RNA, d$reference)
  summary <- data.frame(n = nrow(d), r = unname(cor$estimate), p = cor$p.value)
  d$plot_x <- if (gdx) d$RNA else pmax(-25, pmin(25, d$RNA))
  cap <- if (gdx) 10 else 30
  d$plot_y <- pmax(-cap, pmin(cap, d$reference))
  d$group <- ifelse(d$RNA < 0, "Ovaries", "Testes")
  d$labelled <- gdx & d$ID %in% label_genes
  p <- ggplot2::ggplot(d, ggplot2::aes(plot_x, plot_y)) +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = .62, stroke = 0, alpha = .60) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey65", linewidth = .38) +
    ggplot2::annotate("text", x = -Inf, y = Inf, label = sprintf("Pearson r = %.2f", summary$r),
      hjust = -.1, vjust = 1.3, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::labs(x = "FCG hepatocyte gonadal sex bias (t)",
      y = if (gdx) "Male gonadectomy vs intact (t)" else "Bulk-liver protein sex bias (t)") + msp_theme()
  if (gdx) {
    # Keep all plotted points. A representative subset of background points is enough for label repulsion.
    labels <- d[d$labelled | seq_len(nrow(d)) %% 20L == 0L, ]
    labels$label <- ifelse(labels$labelled, labels$ID, "")
    p <- p + msp_labels(labels, ggplot2::aes(plot_x, plot_y, label = label, colour = group), italic = TRUE)
    p <- p + ggplot2::coord_cartesian(xlim = c(-26, 26), ylim = c(-10.6, 10.6))
    d$in_display_range <- abs(d$plot_x) <= 26
  }
  msp_panel(p, list(points = d, correlation = summary), if (gdx) 70 else 62, 58)
}

msp_pathway_heatmap <- function(io, paths) {
  terms <- c(GOCC_RIBOSOMAL_SUBUNIT = "Ribosome", GOBP_REGULATION_OF_IMMUNE_RESPONSE = "Immune response",
    GOMF_ESTROGEN_2_HYDROXYLASE_ACTIVITY = "Estrogen 2 hydroxylase",
    GOMF_TESTOSTERONE_16_ALPHA_HYDROXYLASE_ACTIVITY = "Testosterone 16α hydroxylase",
    GOMF_TESTOSTERONE_16_BETA_HYDROXYLASE_ACTIVITY = "Testosterone 16β hydroxylase")
  prefix <- "Testes vs Ovaries_tval_"
  d <- as.data.frame(io$rdata(file.path(paths$rna, "pathways/pathway_scores_df_all.RData"), "pathway_results"))
  d <- d[d$source %in% names(terms) & startsWith(d$condition, prefix), ]
  d$cell_type <- substring(d$condition, nchar(prefix) + 1L)
  stopifnot(nrow(d) == length(terms) * length(msp_cell_types), !anyDuplicated(d[c("source", "cell_type")]),
    setequal(d$cell_type, names(msp_cell_types)), all(is.finite(d$score)))
  d$cell <- factor(msp_cell_types[d$cell_type], levels = msp_cell_types)
  d$pathway <- factor(terms[d$source], levels = rev(terms))
  d$display_score <- pmax(-20, pmin(20, d$score))
  p <- ggplot2::ggplot(d, ggplot2::aes(cell, pathway, fill = display_score)) +
    ggplot2::geom_tile(colour = "grey82", linewidth = .24) +
    ggplot2::scale_y_discrete(position = "right") +
    ggplot2::scale_fill_gradient2(low = GONADAL_COLORS[["Ovaries"]], high = GONADAL_COLORS[["Testes"]],
      mid = "white", limits = c(-20, 20), breaks = c(-20, 0, 20), name = "ULM score",
      guide = ggplot2::guide_colourbar(display = "rectangles")) +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
  msp_panel(p, d, 112, 41)
}

msp_xenium <- function(panel, io, paths) {
  sex_file <- file.path(dirname(paths$xenium), "Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx")
  sex <- io$sheet(sex_file, "All_Hepatocytes_Sex")
  panel_genes <- io$csv(paths$xenium_panel)
  genes <- unique(panel_genes$Gene[panel_genes$Reason == "gdg"])
  msp_require(sex, c("logfoldchanges", "pvals_adj"), "names")
  d <- subset(sex, names %in% genes)
  names(d)[names(d) == "names"] <- "gene"
  msp_require(d, "logfoldchanges", "gene")
  stopifnot(all(is.finite(d$logfoldchanges)), all(is.finite(d$pvals_adj) & d$pvals_adj >= 0 & d$pvals_adj <= 1))
  threshold <- .5
  if (panel == "2F") {
    d$plot_effect <- pmax(-5, pmin(5, d$logfoldchanges))
    d$plot_logq <- pmin(200, -log10(pmax(d$pvals_adj, .Machine$double.xmin)))
    d$group <- ifelse(d$pvals_adj < .05 & abs(d$logfoldchanges) > threshold,
      ifelse(d$logfoldchanges < 0, "Ovaries", "Testes"), "Other")
    examples <- d[d$group != "Other", ]
    examples$label_effect <- numeric(nrow(examples))
    if (nrow(examples)) {
      examples <- do.call(rbind, lapply(split(examples, examples$group), function(x) {
        x <- head(x[order(-abs(x$logfoldchanges)), ], 5L)
        x <- x[order(x$logfoldchanges), ]
        limits <- if (x$group[1L] == "Ovaries") c(-4.85, -2.6) else c(1.85, 4)
        x$label_effect <- seq(limits[1L], limits[2L], length.out = nrow(x))
        x
      }))
    }
    d$labelled <- d$gene %in% examples$gene
    d <- d[order(d$group != "Other"), ]
    gate <- data.frame(x = rep(c(206, -log10(.05), -log10(.05)), 2L), y = c(-threshold, -threshold, -5.1, threshold, threshold, 5.1),
      side = rep(c("Ovaries", "Testes"), each = 3L))
    # Bold: the genes whose Xenium images are shown in Figure 2G.
    examples$face <- ifelse(examples$gene %in% c("Cyp2b9", "Nipal1", "C8a", "Slco1a1"), "bold.italic", "italic")
    p <- ggplot2::ggplot(d, ggplot2::aes(plot_logq, plot_effect, colour = group)) +
      # Solid outline of the two significant regions, drawn exactly at the cut-offs (|logFC| > 0.5, q < 0.05).
      ggplot2::geom_path(data = gate, ggplot2::aes(x, y, group = side), inherit.aes = FALSE, colour = "grey20", linewidth = .25) +
      ggplot2::geom_point(size = 1.1) +
      ggplot2::geom_segment(data = examples, ggplot2::aes(x = 145, y = label_effect, xend = plot_logq, yend = plot_effect), linewidth = .23) +
      ggplot2::geom_text(data = examples, ggplot2::aes(x = 141, y = label_effect, label = gene, fontface = face), size = 7,
        size.unit = "pt", hjust = 1, family = manuscript_panel_font, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = c(GONADAL_COLORS, Other = "grey60"), guide = "none") +
      msp_sex_symbol("female", grid::unit(-7.5, "mm"), grid::unit(.80, "npc"), GONADAL_COLORS[["Ovaries"]]) +
      msp_sex_symbol("male", grid::unit(-7.5, "mm"), grid::unit(.20, "npc"), GONADAL_COLORS[["Testes"]]) +
      ggplot2::scale_x_continuous(position = "top", breaks = seq(0, 200, 50), labels = msp_sparse_labels(c(0, 100, 200))) +
      ggplot2::scale_y_reverse(breaks = seq(-5, 5, 2.5), labels = msp_sparse_labels(c(-5, 0, 5))) +
      ggplot2::coord_cartesian(xlim = c(-5, 210), ylim = c(5.1, -5.1), expand = FALSE, clip = "off") +
      ggplot2::labs(x = "\u2212log10(adjusted p)", y = "logFC") +
      msp_theme() + ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"))
    return(msp_panel(p, list(points = d, labels = examples[names(examples) != "face"]), 42, 62))
  }
  zone <- io$sheet(paths$xenium, "Portal_vs_Central")
  msp_require(zone, c("logfoldchanges", "pvals_adj"), "names")
  d <- dplyr::inner_join(d, data.frame(gene = zone$names, zonation_logfc = zone$logfoldchanges,
    zonation_q = zone$pvals_adj), by = "gene")
  d$sex_logfc <- -d$logfoldchanges
  zone_class <- ifelse(abs(d$zonation_logfc) > threshold, ifelse(d$zonation_logfc > 0, "PP", "PC"), "")
  sex_class <- ifelse(abs(d$sex_logfc) > threshold, ifelse(d$sex_logfc > 0, "Ovaries", "Testes"), "")
  d$category <- ifelse(zone_class != "" & sex_class != "", paste(sex_class, zone_class),
    ifelse(zone_class != "" | sex_class != "", paste0(zone_class, sex_class, " only"), "Other"))
  d$labelled <- FALSE
  for (context in names(msp_zonal_colours)) {
    ix <- which(d$category == context)
    d$labelled[head(ix[order(-abs(d$zonation_logfc[ix]) - abs(d$sex_logfc[ix]))], 3L)] <- TRUE
  }
  # Fixed label positions, clear of the points and threshold lines.
  placement <- data.frame(
    gene = c("Tafa2", "Slc22a27", "Cyp2c38", "Nipal1", "Sybu", "Stambpl1", "Lama3", "Abcg2", "Slco1a1", "Ncam2", "Col5a3", "Chrm3"),
    label_x = c(-2.5, -1.28, -4.35, 1.02, .92, 3.5, -1.5, -2.02, -2.04, 2.77, 1.12, 2.92),
    label_y = c(4.97, 4.06, 1.11, 4.85, 3.95, 3.25, -.98, -1.67, -2.45, -1.05, -2.2, -2.98),
    hjust = c(1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1),
    lead_x = c(NA, NA, NA, NA, NA, 2.3, NA, NA, NA, NA, NA, NA), lead_y = c(NA, NA, NA, NA, NA, 2.9, NA, NA, NA, NA, NA, NA))
  stopifnot(setequal(placement$gene, d$gene[d$labelled]))
  colours <- c(Other = "#DEDEDE", `PP only` = "#D3D3D3", `PC only` = "#C3C3C3",
    `Ovaries only` = "#EABDB9", `Testes only` = "#BBCAF0", msp_zonal_colours)
  d <- d[order(match(d$category, names(colours))), ]
  p <- ggplot2::ggplot(d, ggplot2::aes(zonation_logfc, sex_logfc, colour = category)) +
    ggplot2::geom_vline(xintercept = c(-threshold, threshold), linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_hline(yintercept = c(-threshold, threshold), linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::geom_point(size = 1.05) +
    msp_placed_labels(d, placement, "gene", "zonation_logfc", "sex_logfc", colours, gap = .06, size = 7, face = "italic") +
    # First-submission corner labels: they name the end of the zonation axis each corner belongs to,
    # red above the sex-bias threshold (ovaries) and blue below it (testes).
    msp_zone_corner_labels() +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    # Each axis is symmetric about 0, as in 4H (James, 21 Dec).
    ggplot2::scale_x_continuous(breaks = seq(-4, 4, 2), labels = msp_sparse_labels(c(-4, 0, 4))) +
    ggplot2::scale_y_continuous(breaks = seq(-8, 8, 2), labels = msp_sparse_labels(c(-8, -4, 0, 4, 8))) +
    ggplot2::coord_cartesian(xlim = c(-1, 1) * max(abs(d$zonation_logfc)), ylim = c(-1, 1) * max(abs(d$sex_logfc))) +
    ggplot2::labs(x = msp_axis_title("Zonation", "bias (logFC)"), y = msp_axis_title("Sex", "bias (logFC)")) + msp_theme()
  # The heading names the assay, 12 pt bold like SCI-RNA-SEQ over 4C; the plot keeps the 181 x 172 pt of its own page.
  heading <- msp_page_text("XENIUM", 67.17, 10.51, 12, face = "bold")
  msp_panel(msp_page(181, 194, list(heading), p, c(0, 22, 181, 172)), d, msp_page_mm(181), msp_page_mm(194), "transparent")
}

msp_expression <- function(panel, io, paths) {
  if (panel %in% c("2B", "2C", "S4G")) return(msp_expression_pca(panel, io, paths))
  if (panel %in% c("2D", "S6A")) return(msp_expression_agreement(panel, io, paths))
  if (panel %in% c("2F", "4D")) return(msp_xenium(panel, io, paths))
  if (panel == "S5B") return(msp_pathway_heatmap(io, paths))
  if (panel == "S6B") {
    result <- msp_volcano(msp_rna_effects(io, paths, "XXT vs XXO"), "Hepatocyte log2FC (XXT vs XXO)",
      stats::setNames(unname(GONADAL_COLORS), c("XXO", "XXT")), probability = "P.Value", cap = 25)
  } else {
    genes <- io$csv(paths$xenium_panel)
    effects <- msp_rna_effects(io, paths, "Testes vs Ovaries")
    effects <- effects[effects$ID %in% genes$Gene[genes$Reason != "cell type marker"], ]
    result <- msp_volcano(effects, "FCG hepatocyte log2FC", GONADAL_COLORS, probability = "P.Value",
      label_ids = c("Slco1a1", "C8a", "Nipal1", "Cyp2b9"), rotated = TRUE, italic = TRUE)
  }
  msp_panel(result$plot, result$data, 60, 53)
}
