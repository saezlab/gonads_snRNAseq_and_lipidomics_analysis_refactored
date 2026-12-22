# December FCG zonation and selected gene programmes from the expanded-marker release.
msp_zonation_contrasts <- function(io, paths) {
  io$csv(file.path(paths$zone, "ttop_full_long.csv"))
}

# The published threshold, |sex x zone interaction t| > 4.4 (Workflow 05), which must lie on the
# plateau of the combined score, within 1% of its maximum.
msp_selected_threshold <- function(metrics, threshold = 4.4) {
  row <- which(abs(metrics$threshold - threshold) < 1e-9)
  stopifnot(length(row) == 1L, metrics$combined_score[row] >= .99 * max(metrics$combined_score, na.rm = TRUE))
  metrics$threshold[row]
}

msp_zone_scatter <- function(panel, io, paths) {
  if (panel == "4C") {
    contrasts <- msp_zonation_contrasts(io, paths)
    x <- subset(contrasts, contrast == "portal_vs_Central")
    y <- subset(contrasts, contrast == "testes_vs_ova")
    d <- merge(data.frame(gene = x$gene, x = x$t, q_x = x$adj.P.Val),
      data.frame(gene = y$gene, y = -y$t, q_y = y$adj.P.Val), by = "gene")
    xy <- d$q_x <= .05 & d$q_y <= .05
    d$category <- ifelse(xy, paste(ifelse(d$y > 0, "Ovaries", "Testes"), ifelse(d$x > 0, "PP", "PC")), "Other")
    counts <- io$csv(paths$zone_counts)
    stopifnot(nrow(counts) == 1L, setequal(x$gene, y$gene), sum(d$q_y <= .05) == counts$sex_biased,
      sum(xy) == counts$dual_bias, sum(xy & d$x < 0) == counts$PC, sum(xy & d$x > 0) == counts$PP)
    boundary <- function(t, q) mean(c(max(abs(t[q > .05])), min(abs(t[q <= .05]))))
    counts$zonation_boundary_t <- boundary(d$x, d$q_x)
    counts$sex_boundary_t <- boundary(d$y, d$q_y)
    low <- 20
    genes <- c("Tox", "Tafa2", "Cyp2c38", "Stambpl1", "Nipal1", "Setbp1", "Unc13b", "Snhg11", "Ces3a", "Ppp1r9a", "Trhde", "C9")
    stopifnot(all(d$category[match(genes, d$gene)] != "Other"))
    annotations <- list(
      ggplot2::geom_vline(xintercept = c(-1, 1) * counts$zonation_boundary_t, linetype = "dashed", linewidth = .23, colour = "grey36"),
      ggplot2::geom_hline(yintercept = c(-1, 1) * counts$sex_boundary_t, linetype = "dashed", linewidth = .23, colour = "grey36"))
    axis_names <- list(msp_axis_title("Zonation", "bias (t-value)"), msp_axis_title("Gonadal sex", "bias (t-value)"))
    output_tables <- list(counts = counts)
  } else {
    data <- io$csv(file.path(paths$zone, "t_table_zonation.csv"))
    selected <- io$csv(file.path(paths$zone, "sex_specific_zonation_genes_summary.csv"))
    threshold <- msp_selected_threshold(io$csv(file.path(paths$zone, "optimal_threshold_metrics.csv")))
    msp_require(selected, c("category", "interaction_t", "zonation_ovaries_t", "zonation_testes_t"), "gene")
    index <- match(selected$gene, data$gene)
    stopifnot(!anyNA(index), all(abs(selected$interaction_t) > threshold),
      all(abs(selected$zonation_ovaries_t - data$portalova_vs_centralova[index]) < 1e-12),
      all(abs(selected$zonation_testes_t - data$portaltestes_vs_centraltestes[index]) < 1e-12),
      all(abs(ifelse(startsWith(selected$category, "Ovaries"), selected$zonation_testes_t, selected$zonation_ovaries_t)) < 1))
    category <- sub("pericentral$", "PC", sub("periportal$", "PP", selected$category))
    match_selection <- match(data$gene, selected$gene)
    d <- data.frame(gene = data$gene, x = data$portalova_vs_centralova, y = data$portaltestes_vs_centraltestes,
      category = ifelse(is.na(match_selection), "Other", category[match_selection]), interaction_t = data$testes_effect_zonation)
    low <- 15
    genes <- c("Cyp2b13", "Sult3a1", "Rnf170", "Setbp1", "Fmo3", "Stambpl1", "Elovl3", "Kitl", "Esco2",
      "Cyp2u1", "Grm8", "Mtmr11", "Aox3")
    annotations <- list(
      # Faint bands with dotted edges, so the background genes stay visible underneath (first submission).
      ggplot2::annotate("rect", xmin = -16, xmax = 16, ymin = -1, ymax = 1, fill = ZONATION_GONAD_COLORS[["OPP"]], alpha = .16),
      ggplot2::annotate("rect", xmin = -1, xmax = 1, ymin = -16, ymax = 16, fill = ZONATION_GONAD_COLORS[["TPP"]], alpha = .16),
      ggplot2::geom_hline(yintercept = c(-1, 1), linetype = "dotted", linewidth = .2, colour = ZONATION_GONAD_COLORS[["OPC"]]),
      ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dotted", linewidth = .2, colour = ZONATION_GONAD_COLORS[["TPC"]]))
    axis_names <- list(msp_axis_title("Female", "zonation bias (t-value)"), msp_axis_title("Male", "zonation bias (t-value)"))
    output_tables <- list(selected = selected, threshold = data.frame(interaction_t = threshold, opposing_abs_t = 1))
  }
  msp_require(d, c("x", "y", "category"), "gene")
  stopifnot(all(is.finite(d$x) & is.finite(d$y)), all(d$category %in% c(names(msp_zonal_colours), "Other")))
  d$plot_x <- pmax(-low, pmin(low, d$x))
  d$plot_y <- pmax(-low, pmin(low, d$y))
  d$labelled <- d$gene %in% genes
  bg <- subset(d, category == "Other")
  foreground <- subset(d, category != "Other")
  # Fixed label positions in the order of genes, as laid out in the first submission: 5A clear of both bands,
  # 4C clear of the points, with two labels above the capped genes at the top.
  placement <- if (panel == "5A") data.frame(gene = genes,
    # The three gonadal female pericentral labels (Cyp2b13, Sult3a1, Rnf170) share one left edge to the right
    # of their points, connectors drawn from that edge (James, 21 Dec: "move the three dark red labels to the
    # right so the connectors are nicely aligned").
    label_x = c(-12.6, -12.6, -12.6, 15.4, 12.4, 15.4, -2.2, 2, -2.2, 2.2, -2.2, -2.2, -10.2),
    label_y = c(2.6, -2.6, -4.4, 3.9, 2.2, -2.8, -10.2, -13.6, -12.6, 12.4, 14.2, 10.6, 14.7),
    hjust = c(0, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1, 1, 0),
    lead_x = c(NA, NA, NA, 15, NA, 15, NA, NA, NA, NA, NA, NA, NA), lead_y = c(NA, NA, NA, 3.1, NA, -2, NA, NA, NA, NA, NA, NA, NA)) else
    data.frame(gene = genes,
      label_x = c(-18.7, -16.4, -18.7, 19, 14.6, 16.9, -10, -20.3, -17.4, 19.7, 15, 20.4),
      label_y = c(20.7, 18.5, 15.2, 21.9, 20, 17.3, -18.2, -20.3, -18.2, -18.2, -14, -20.2),
      hjust = c(0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 1),
      lead_x = c(NA, NA, NA, 19.3, NA, NA, NA, -20, -16.7, 18.7, NA, 20), lead_y = c(NA, NA, NA, 21.5, NA, NA, NA, -19.3, -17.5, -17, NA, -19))
  bounds <- c(-1, 1) * (low + .8)
  plot <- ggplot2::ggplot(d, ggplot2::aes(plot_x, plot_y)) +
    ggplot2::geom_point(data = bg, colour = "#CECECE", size = if (panel == "5A") .7 else .51, stroke = 0) + annotations +
    ggplot2::geom_point(data = foreground, ggplot2::aes(colour = category), size = if (panel == "5A") 1.05 else .65, stroke = 0) +
    msp_placed_labels(d, placement, "gene", "plot_x", "plot_y", c(msp_zonal_colours, Other = "grey60"), gap = .25, size = 7, face = "italic") +
    ggplot2::scale_colour_manual(values = c(msp_zonal_colours, Other = "#666666"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = c(-1, -.5, 0, .5, 1) * low, labels = msp_sparse_labels(c(-low, 0, low))) +
    ggplot2::scale_y_continuous(breaks = c(-1, -.5, 0, .5, 1) * low, labels = msp_sparse_labels(c(-low, 0, low))) +
    ggplot2::coord_fixed(xlim = bounds, ylim = if (panel == "4C") c(-21.8, 22.9) else bounds, expand = FALSE) +
    ggplot2::labs(x = axis_names[[1L]], y = axis_names[[2L]]) + msp_theme() +
    # 5A only (James, 21 Dec: "the y axis is too far from the axis, copy x axis"): the y-axis
    # title sat ~0.25 mm further from its tick labels than the x-axis title does, because the
    # rotated glyph box clears the widest label. Trim the right margin so the two gaps match.
    (if (panel == "5A") ggplot2::theme(axis.title.y = ggplot2::element_text(
      margin = ggplot2::margin(r = 1.3))) else NULL)
  msp_panel(plot, c(list(points = d), output_tables), if (panel == "4C") 70 else 62, 68)
}

msp_zone_counts <- function(io, paths) {
  counts <- subset(io$csv(file.path(paths$zone, "panel_source_data/Fig5B_selected_gene_counts.csv")), version == "revised_reoptimized")
  genes <- io$csv(file.path(paths$zone, "sex_specific_zonation_genes_summary.csv"))
  cats <- c(OPP = "Ovaries periportal", OPC = "Ovaries pericentral", TPC = "Testes pericentral", TPP = "Testes periportal")
  stopifnot(nrow(counts) == length(cats), setequal(counts$context, names(cats)),
    all(counts$n_genes == table(genes$category)[cats[counts$context]]))
  counts$context <- factor(counts$context, levels = rev(names(cats)))
  # Display only; the OPP/OPC/TPC/TPP keys and the `cats` names above are unchanged.
  # Spelled "Gonadal", not plain "male"/"female": this paper's whole point is the
  # gonadal/chromosomal distinction, so a bare "Female PC" could be read as XX.
  labels <- c(OPP = "Gonadal female PP", OPC = "Gonadal female PC",
    TPC = "Gonadal male PC", TPP = "Gonadal male PP")
  p <- ggplot2::ggplot(counts, ggplot2::aes(n_genes, context, fill = context)) +
    ggplot2::geom_col(width = .62) +
    ggplot2::geom_text(ggplot2::aes(label = n_genes), hjust = -.22, size = 7, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_fill_manual(values = ZONATION_GONAD_COLORS, guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .19))) + ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::labs(x = "Selected genes", y = NULL) + msp_theme(7.5) + ggplot2::theme(axis.ticks.y = ggplot2::element_blank())
  msp_panel(p, counts, 42, 58)
}

msp_zone_classes <- function(io, paths) {
  class_order <- io$csv(file.path(paths$lipid, "enrichment/lipid_class_enrichment_gonadal.csv"))$lipid_class
  proportions <- subset(io$csv(file.path(paths$zone, "panel_source_data/Fig5C_faithful_butterfly_proportions.csv")), version == "revised")
  species <- subset(io$csv(file.path(paths$zone, "panel_source_data/Fig5C_lipid_species_membership.csv")), version == "revised")
  msp_require(species, c("lipid_class", "gonad_bias", "zonation"), "lipid")
  msp_require(proportions, c("count", "total", "proportion"), c("lipid_class", "gonad_bias", "zonation"))
  tally <- stats::aggregate(lipid ~ lipid_class + gonad_bias + zonation, data = species, FUN = length)
  checked <- merge(proportions, tally, by = c("lipid_class", "gonad_bias", "zonation"), all = TRUE)
  checked$lipid[is.na(checked$lipid)] <- 0
  stopifnot(all(checked$count == checked$lipid), sum(proportions$count) == nrow(species),
    all(abs(proportions$proportion - proportions$count / proportions$total) < 1e-9))
  p <- subset(proportions, lipid_class %in% class_order)
  d <- subset(species, lipid_class %in% class_order)
  effects <- msp_lipid_effects(io, paths, "Testes vs Ovaries")
  d$lipid_sex_t <- -effects$t[match(d$lipid, effects$ID)]
  stopifnot(all((d$lipid_sex_t > 0) == (d$gonad_bias == "Ovaries")))
  d$plot_t <- pmax(-20, pmin(20, d$lipid_sex_t))
  d$lipid_class <- factor(d$lipid_class, levels = class_order)
  p$lipid_class <- factor(p$lipid_class, levels = class_order)
  p$zonation <- factor(p$zonation, levels = c("no_association", "both", "periportal", "pericentral"))
  p$key <- paste(p$gonad_bias, p$zonation, sep = ".")
  cols <- c(Ovaries.pericentral = ZONATION_GONAD_COLORS[["OPC"]], Ovaries.periportal = ZONATION_GONAD_COLORS[["OPP"]],
    Testes.pericentral = ZONATION_GONAD_COLORS[["TPC"]], Testes.periportal = ZONATION_GONAD_COLORS[["TPP"]],
    Ovaries.both = "grey74", Testes.both = "grey74", Ovaries.no_association = "white", Testes.no_association = "white")
  # First-submission layout: 0-1 axes on the right under one shared title, sex-bias strip axis on the left,
  # and a key for the two fills that carry no sex or zone colour.
  bars <- function(gonad) {
    top <- gonad == "Ovaries"
    data <- p[p$gonad_bias == gonad, ]
    scale <- if (top) ggplot2::scale_y_continuous else ggplot2::scale_y_reverse
    axis <- scale(breaks = c(0, 1), expand = c(0, 0), position = "right")
    theme <- if (top) ggplot2::theme(axis.text.x.top = ggplot2::element_text(angle = 90, hjust = 0, vjust = .5, size = 8)) else
      ggplot2::theme(axis.text.x = ggplot2::element_blank())
    ggplot2::ggplot(data, ggplot2::aes(lipid_class, proportion, fill = key, group = zonation)) +
      ggplot2::geom_col(width = .76, colour = "black", linewidth = .2) +
      ggplot2::scale_fill_manual(values = cols, guide = "none") + axis +
      ggplot2::scale_x_discrete(position = if (top) "top" else "bottom", drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL) + msp_theme() + theme +
      ggplot2::theme(plot.margin = ggplot2::margin(0, 1, 0, 2, "mm"), axis.ticks.x = ggplot2::element_blank(),
        axis.line.x = ggplot2::element_blank())
  }
  strip <- ggplot2::ggplot(d, ggplot2::aes(lipid_class, plot_t, colour = gonad_bias)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .22, height = 0, seed = 1), size = .7, stroke = 0) +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = c(-20, 20), labels = msp_sparse_labels(c(-20, 20)),
      sec.axis = ggplot2::sec_axis(~ ., breaks = NULL, name = "Proportion of lipid species")) +
    ggplot2::labs(x = NULL, y = "Gonadal\nsex bias") + msp_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(), axis.line.x = ggplot2::element_blank(),
      axis.line.y.right = ggplot2::element_blank(), plot.margin = ggplot2::margin(1, 1, 1, 2, "mm"))
  legend <- data.frame(x = c(.10, .62), fill = c("grey74", "white"), label = c("PC- and PP-associated", "No association"))
  key <- ggplot2::ggplot(legend) +
    ggplot2::geom_tile(ggplot2::aes(x, 0, fill = fill), width = .03, height = .75, colour = "black", linewidth = .2) +
    ggplot2::geom_text(ggplot2::aes(x + .025, 0, label = label), hjust = 0, family = manuscript_panel_font, size = 7.5, size.unit = "pt") +
    ggplot2::scale_fill_identity() + ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(-.7, .7), expand = FALSE) + ggplot2::theme_void()
  plot <- patchwork::wrap_plots(bars("Ovaries"), strip, bars("Testes"), key, ncol = 1, heights = c(1, .6, 1, .16))
  msp_panel(plot, list(proportions = p, species = d), 92, 72)
}

msp_zonal_boxes <- function(io, paths) {
  genes <- data.frame(gene = c("Fmo3", "Mtmr11", "Sult3a1", "Kitl"), context = c("OPP", "TPP", "OPC", "TPC"),
    x = c(22.6, 69.4, 22.6, 69.4), y = c(52.6, 52.6, 25.2, 25.2))  # mm; rows 4 mm apart (James, 21 Dec; was 9.6 mm for lobule wedges)
  genes$fill <- unname(ZONATION_GONAD_COLORS[genes$context])
  genes$text <- "white"
  wrap <- function(s) {
    if (nchar(s) <= 11L) return(s)
    p <- gregexpr("[;_/]", s)[[1L]]
    p <- max(c(0, p[p <= 11L & p > 2L]))
    if (!p) p <- 11L
    paste0(substr(s, 1L, p), "\n", substring(s, p + 1L))
  }
  nodes <- do.call(rbind, lapply(seq_len(nrow(genes)), function(i) {
    g <- genes[i, ]
    data <- io$csv(file.path(paths$zone, "panel_source_data", sprintf("Fig5D_%s_%s.csv", g$gene, g$context)))
    msp_require(data, c("r_new", "n_animals"), "lipid")
    stopifnot(nrow(data) <= 6, all(data$gene == g$gene & data$context == g$context & abs(data$r_new) >= .65),
      length(unique(data$n_animals)) == 1L)
    data <- data[order(-abs(data$r_new)), ]
    k <- seq_len(nrow(data))
    data$box_x <- g$x + c(-1, 0, 1, -1, 0, 1)[k] * 15.1
    data$box_y <- g$y - 10.6 - c(0, 0, 0, 1, 1, 1)[k] * 7
    data$gene_x <- g$x
    data$gene_y <- g$y
    data$fill <- g$fill
    data$text <- g$text
    data$display_label <- vapply(data$lipid, wrap, character(1L))
    data$correlation_sign <- ifelse(data$r_new >= 0, "Positive r", "Negative r")
    data
  }))
  key <- data.frame(x = c(.5, 27), xend = c(6.5, 33), y = 1.6, correlation_sign = c("Positive r", "Negative r"))
  boxes <- msp_round_box(transform(nodes, x = box_x, y = box_y), width = 14.4, height = 6.2, radius = 1)
  plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = nodes, ggplot2::aes(gene_x, gene_y - 2.6, xend = box_x, yend = box_y + 3.1, linetype = correlation_sign), linewidth = .25) +
    ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = box, fill = fill), colour = "black", linewidth = .15) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(box_x, box_y, label = display_label, colour = text),
      size = 6.5, size.unit = "pt", lineheight = .88, family = manuscript_panel_font) +
    ggplot2::geom_polygon(data = msp_ellipse(genes, 7.6, 2.7), ggplot2::aes(x, y, group = gene, fill = fill), colour = "black", linewidth = .25) +
    ggplot2::geom_text(data = genes, ggplot2::aes(x, y, label = gene, colour = text),
      size = 8, size.unit = "pt", fontface = "italic", family = manuscript_panel_font) +
    ggplot2::geom_segment(data = key, ggplot2::aes(x, y, xend = xend, yend = y, linetype = correlation_sign), linewidth = .25) +
    ggplot2::geom_text(data = key, ggplot2::aes(xend + 1, y, label = correlation_sign), hjust = 0,
      size = 7, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_linetype_manual(values = c(`Positive r` = "solid", `Negative r` = "22"), guide = "none") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::coord_fixed(xlim = c(0, 92), ylim = c(0, 55.9), expand = FALSE) + ggplot2::theme_void(base_family = manuscript_panel_font)
  msp_panel(plot, list(pairs = nodes, representative_genes = genes), 92, 55.9)
}

msp_zonal_heatmap <- function(panel, io, paths) {
  markers <- panel == "S20C"
  if (markers) {
    def <- io$csv("data/RNA/zonation/current/Zonation_Genes.csv")
    names(def)[1:2] <- c("gene", "set")
    def <- subset(def, set %in% c("Pericentral", "Periportal"))
  } else {
    def <- data.frame(gene = c("Glul", "Axin2", "Lgr5", "Znrf3", "Epas1", "Vegfa", "Bnip3", "Vhl"),
      set = rep(c("Wnt/β-catenin", "HIF2α–VHL"), each = 4))
  }
  msp_require(def, "set", "gene")
  labels <- c(whole = "Whole\nhepatocyte", centraltestes_vs_centralova = "Within\nPC", portaltestes_vs_portalova = "Within\nPP")
  whole <- msp_rna_effects(io, paths, "Testes vs Ovaries")
  zone <- subset(msp_zonation_contrasts(io, paths), contrast %in% names(labels)[-1L])
  data <- rbind(data.frame(gene = whole$ID, contrast = "whole", t = whole$t, q = whole$adj.P.Val),
    data.frame(gene = zone$gene, contrast = zone$contrast, t = zone$t, q = zone$adj.P.Val))
  d <- dplyr::inner_join(def, data, by = "gene")
  stopifnot(nrow(d) == nrow(def) * length(labels), !anyDuplicated(d[c("gene", "contrast")]), all(is.finite(d$t) & is.finite(d$q)))
  gene_order <- if (markers) with(subset(d, contrast == "whole"), gene[order(set, t)]) else def$gene
  d$gene <- factor(d$gene, levels = rev(gene_order))
  d$set <- factor(d$set, levels = unique(def$set))
  d$context <- factor(labels[d$contrast], levels = labels)
  d$label <- paste0(sub("^-", "\u2212", sprintf(if (markers) "%.1f" else "%.2f", d$t)), ifelse(d$q < .05, "*", ""))
  d$display_t <- pmax(-8, pmin(8, d$t))
  facet <- if (markers) ggplot2::facet_wrap(~set, scales = "free_y", nrow = 1) else
    ggplot2::facet_grid(set ~ ., scales = "free_y", space = "free_y")
  p <- ggplot2::ggplot(d, ggplot2::aes(context, gene, fill = display_t)) +
    ggplot2::geom_tile(colour = "white", linewidth = .27) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = abs(t) > 5), size = 6.5, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey14"), guide = "none") + facet +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::scale_fill_gradient2(low = GONADAL_COLORS[["Ovaries"]], high = GONADAL_COLORS[["Testes"]],
      mid = "white", limits = c(-8, 8), name = "Sex effect (t) · * BH q < 0.05",
      guide = ggplot2::guide_colourbar(display = "rectangles", title.position = "top", barwidth = grid::unit(23, "mm"))) +
    ggplot2::labs(x = NULL, y = NULL) + msp_theme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(face = "italic"), strip.background = ggplot2::element_blank(), legend.position = "bottom")
  msp_panel(p, d, if (markers) 141 else 84, if (markers) 86 else 58)
}

msp_zone_threshold <- function(io, paths) {
  metric <- io$csv(file.path(paths$zone, "optimal_threshold_metrics.csv"))
  thresholds <- io$csv(file.path(paths$zone, "threshold_sensitivity_total.csv"))
  msp_require(thresholds, c("count", "total"), c("threshold", "zonation"))
  selected <- msp_selected_threshold(metric)
  totals <- stats::aggregate(count ~ threshold, thresholds, sum)
  stopifnot(all(thresholds$total == totals$count[match(thresholds$threshold, totals$threshold)]), any(abs(thresholds$threshold - selected) < 1e-9))
  d <- tidyr::complete(thresholds[c("threshold", "zonation", "count")], threshold, zonation, fill = list(count = 0))
  d$total <- totals$count[match(d$threshold, totals$threshold)]
  d$proportion <- d$count / d$total
  fills <- c(periportal = "#A0A0A0", both = "#606060", pericentral = "#303030", no_association = "white")
  d$zonation <- factor(d$zonation, levels = names(fills))
  p <- ggplot2::ggplot(d, ggplot2::aes(threshold, proportion, fill = zonation)) +
    ggplot2::geom_area(stat = "identity", colour = "black", linewidth = .18) +
    ggplot2::geom_vline(xintercept = selected, linetype = "dashed", colour = "#B72626", linewidth = .42) +
    ggplot2::annotate("text", x = selected + .22, y = .40, label = paste("Selected", selected), hjust = 0,
      colour = "#B72626", family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_fill_manual(values = fills, labels = c("Periportal", "Both", "Pericentral", "No association"), name = NULL) +
    ggplot2::scale_y_continuous(labels = scales::label_percent()) +
    ggplot2::labs(x = "Absolute interaction t threshold", y = "Share of lipid species") + msp_theme() +
    ggplot2::theme(legend.position = "top")
  msp_panel(p, list(proportions = d, optimization = metric, selected = metric[abs(metric$threshold - selected) < 1e-9, ]), 102, 61)
}

msp_zonation <- function(panel, io, paths) {
  switch(panel,
    `4C` = msp_zone_scatter(panel, io, paths), `5A` = msp_zone_scatter(panel, io, paths),
    `5B` = msp_zone_counts(io, paths), `5C` = msp_zone_classes(io, paths), `5D` = msp_zonal_boxes(io, paths),
    S20C = msp_zonal_heatmap(panel, io, paths), S19A = msp_zonal_heatmap(panel, io, paths), S24A = msp_zone_threshold(io, paths))
}
