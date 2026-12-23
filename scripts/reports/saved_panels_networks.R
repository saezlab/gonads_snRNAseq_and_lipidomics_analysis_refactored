# December MOFA and validation panels from Workflow 04, Workflow 07 and Workflow 11.
msp_mofa_variance <- function(model) {
  if (requireNamespace("rhdf5", quietly = TRUE)) {
    matrix <- rhdf5::h5read(model, "variance_explained/r2_per_factor/single_group")
    views <- as.character(rhdf5::h5read(model, "views/views"))
    samples <- as.character(rhdf5::h5read(model, "samples/single_group"))
    stopifnot(ncol(matrix) == length(views), !anyDuplicated(views), !anyDuplicated(samples))
    return(data.frame(view = rep(views, each = nrow(matrix)),
      factor = paste0("Factor", seq_len(nrow(matrix))), variance_percent = as.vector(matrix), n_samples = length(samples)))
  }
  python <- Sys.getenv("FCG_PANEL_PYTHON", "python3")
  script <- "scripts/reports/read_mofa_panel_source.py"
  text <- suppressWarnings(system2(python, c(shQuote(script), shQuote(model)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(text, "status"))) {
    stop("Figure 3A needs R rhdf5 or an FCG_PANEL_PYTHON interpreter with h5py.\n", paste(text, collapse = "\n"), call. = FALSE)
  }
  utils::read.csv(text = paste(text, collapse = "\n"))
}

msp_mofa_factors <- function(io, paths) {
  d <- io$read(file.path(paths$mofa, "RNA/mofa_res_12factor.hdf5"), msp_mofa_variance, "MOFA variance")
  enrichment <- io$rdata(file.path(paths$mofa, "factor_analysis/factor_enrichment_gonadal.RData"), "factor_enrichment")
  views <- c(Hepatocytes = "Hep RNA", `Endothelial cells` = "End RNA", `Immune cells` = "Imm RNA",
    `Stellate cells` = "Ste RNA", Cholangiocytes = "Cho RNA", lipidomic = "Lipids")
  msp_require(d, c("variance_percent", "n_samples"), c("view", "factor"))
  msp_require(enrichment, c("r_squared", "p_value"), "factor")
  n <- unique(d$n_samples)
  stopifnot(length(n) == 1L, n > 2L, setequal(d$view, names(views)), setequal(d$factor, enrichment$factor),
    nrow(d) == length(views) * nrow(enrichment), all(is.finite(d$variance_percent) & d$variance_percent >= 0),
    all(enrichment$r_squared >= 0 & enrichment$r_squared < 1))
  factors <- rev(enrichment$factor[order(as.integer(sub("^Factor", "", enrichment$factor)))])
  # For a binary predictor with an intercept, this is the absolute t of the
  # saved gonadal enrichment fit; the two gonad indicators have opposite signs.
  enrichment$absolute_ULM <- sqrt((n - 2L) * enrichment$r_squared / (1 - enrichment$r_squared))
  enrichment$n_samples <- n
  stopifnot(all(abs(2 * stats::pt(-enrichment$absolute_ULM, df = n - 2L) - enrichment$p_value) < 1e-10))
  d$view <- factor(d$view, levels = names(views))
  d$factor <- factor(d$factor, levels = factors)
  bars <- rbind(transform(enrichment, gonad = "Ovaries"), transform(enrichment, gonad = "Testes"))
  bars$factor <- factor(bars$factor, levels = factors)
  heat <- ggplot2::ggplot(d, ggplot2::aes(view, factor, fill = variance_percent)) +
    ggplot2::geom_tile(colour = "grey62", linewidth = .2) +
    ggplot2::scale_fill_gradientn(colours = c("white", "grey70", "black"), name = "Variance (%)",
      values = scales::rescale(c(min(d$variance_percent), stats::median(d$variance_percent), max(d$variance_percent))),
      guide = ggplot2::guide_colourbar(display = "rectangles", barwidth = grid::unit(16, "mm"))) +
    ggplot2::scale_x_discrete(labels = views, position = "top") + ggplot2::labs(x = NULL, y = NULL) +
    msp_theme(7) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 0),
      axis.ticks = ggplot2::element_blank(), legend.position = "bottom")
  gain <- ggplot2::ggplot(bars, ggplot2::aes(absolute_ULM, factor, fill = gonad)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = .65), width = .57, colour = "grey22", linewidth = .17) +
    ggplot2::scale_fill_manual(values = GONADAL_COLORS, labels = gonad_labels, name = NULL,
      guide = ggplot2::guide_legend(nrow = 2)) + ggplot2::scale_x_continuous(position = "top") +
    ggplot2::labs(x = "Gonadal enrichment (|ULM|)", y = NULL) + msp_theme(7) +
    # The legend sits under this subplot, which is only 1/2.45 of the 92 mm panel
    # (about 106 pt). Side by side the two entries need about 115 pt, so "Gonadal male"
    # ran off the page edge and printed as "Gonadal ma". Stacking them (nrow = 2 above)
    # needs only the wider entry, about 62 pt, and keeps both labels whole at the 7 pt
    # floor; the keys come down a little to pay for the second row
    # (James, 23 December 2026).
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), legend.position = "bottom",
      legend.key.size = grid::unit(2.4, "mm"), legend.key.spacing.y = grid::unit(0.4, "mm"),
      legend.text = ggplot2::element_text(hjust = 0, margin = ggplot2::margin(l = 2)))  # aligned, clear of the keys
  msp_panel(patchwork::wrap_plots(heat, gain, widths = c(1.45, 1)), list(variance = d, gonadal_enrichment = enrichment), 92, 63)
}

msp_cytoscape_full_layout <- function(session) {
  members <- utils::unzip(session, list = TRUE)$Name
  stem <- "hepatocyte_TF_gene_lipid_network_full_SIF\\.csv\\.xgmml$"
  read_xgmml <- function(prefix) {
    member <- grep(paste0(prefix, stem), members, value = TRUE)
    if (length(member) != 1L) stop("Expected one full-network Cytoscape member matching ", prefix)
    input <- unz(session, member, open = "rb")
    on.exit(close(input))
    xml2::xml_ns_strip(xml2::read_xml(input))
  }
  view <- read_xgmml("/views/[0-9]+-[0-9]+-")
  network_id <- xml2::xml_attr(view, "cy:networkId", ns = c(cy = "http://www.cytoscape.org"))
  stopifnot(!is.na(network_id), grepl("^[0-9]+$", network_id))
  network <- read_xgmml("/networks/[0-9]+-")
  graph <- xml2::xml_find_all(network, sprintf(".//graph[@id='%s']", network_id))
  stopifnot(length(graph) == 1L)
  nodes <- xml2::xml_find_all(graph, "./node")
  ids <- xml2::xml_attr(nodes, "id")
  labels <- xml2::xml_attr(nodes, "label")
  points <- xml2::xml_find_all(view, "./node")
  point_ids <- xml2::xml_attr(points, "cy:nodeId", ns = c(cy = "http://www.cytoscape.org"))
  at <- match(point_ids, ids)
  stopifnot(!anyDuplicated(ids), !anyDuplicated(labels), !anyDuplicated(point_ids),
    setequal(point_ids, ids), identical(labels[at], xml2::xml_attr(points, "label")))
  xy <- xml2::xml_find_first(points, "./graphics")
  edges <- xml2::xml_find_all(graph, "./edge")
  list(nodes = data.frame(node = labels[at],
      cytoscape_x = as.numeric(xml2::xml_attr(xy, "x")),
      cytoscape_y = as.numeric(xml2::xml_attr(xy, "y"))),
    edges = data.frame(node1 = labels[match(xml2::xml_attr(edges, "source"), ids)],
      node2 = labels[match(xml2::xml_attr(edges, "target"), ids)]))
}

msp_sparse_network <- function(panel, io, paths) {
  edges <- io$csv(file.path(paths$mofa_tables, "TableS8_sparse_gene_lipid_TF_edges.csv"))
  nodes <- io$csv(file.path(paths$mofa, "networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv"))
  t <- io$csv(file.path(paths$lipid_tables, "TableS1_FCG_lipids_as_run.csv"))
  msp_require(edges, "mor", c("node1", "node2"))
  msp_require(nodes, c("type", "weight"), "node")
  msp_require(t, "Testes vs Ovaries_tval", "ID")
  stopifnot(setequal(nodes$node, c(edges$node1, edges$node2)), all(is.finite(edges$mor) & abs(edges$mor) <= 1))
  lipids <- nodes$type == "lipid"
  nodes$gonadal_t <- t[["Testes vs Ovaries_tval"]][match(nodes$node, t$ID)]
  stopifnot(all(is.finite(nodes$weight)), all(sign(nodes$weight[lipids]) == sign(nodes$gonadal_t[lipids])))
  nodes$bias <- ifelse(ifelse(lipids, nodes$gonadal_t, nodes$weight) > 0, "Testes", "Ovaries")
  nodes$fill <- unname(GONADAL_COLORS[nodes$bias])
  edges$opacity <- stats::approx(c(-.9403, .0032, .9467), c(133, 194, 255) / 255, edges$mor, rule = 2)$y
  if (panel == "3B") {
    g <- igraph::graph_from_data_frame(edges[c("node1", "node2")], directed = FALSE, vertices = nodes$node)
    layout <- withr::with_seed(3L, igraph::layout_with_graphopt(g, niter = 3000, charge = .02))
    nodes$x <- scales::rescale(layout[, 1L], to = c(.06, 1.09))
    nodes$y <- scales::rescale(layout[, 2L], to = c(.035, .745))
    width <- 1.15
    height <- .78
    box <- c(.088, .0275)
    ellipse <- c(.04125, .01925)
    nodes$border <- ifelse(nodes$type == "TF", "#999999", NA_character_)
  } else if (panel == "S14A") {
    layout <- io$read(file.path(paths$mofa, "networks/cor_networks_MOFA.cys"),
      msp_cytoscape_full_layout, "full Cytoscape network view")
    loc <- match(nodes$node, layout$nodes$node)
    edge_key <- function(df) paste(pmin(df$node1, df$node2), pmax(df$node1, df$node2), sep = "\t")
    # The session was laid out for the 112-node network of the 1,254-lipid matrix. The network of the
    # deduplicated matrix (98 nodes) has no node outside it, so every node keeps its saved position;
    # the edges are drawn from the released table (22 December 2026).
    stopifnot(!anyNA(loc), !anyDuplicated(edge_key(edges)))
    message(sprintf("S14A: %d of %d saved nodes; %d edges, %d also in the saved session", nrow(nodes),
      nrow(layout$nodes), nrow(edges), sum(edge_key(edges) %in% edge_key(layout$edges))))
    nodes$cytoscape_x <- layout$nodes$cytoscape_x[loc]
    nodes$cytoscape_y <- layout$nodes$cytoscape_y[loc]
    stopifnot(all(is.finite(nodes$cytoscape_x)), all(is.finite(nodes$cytoscape_y)))
    # Cytoscape's y-axis increases downwards. Keep a common scale for both axes.
    units_per_inch <- diff(range(nodes$cytoscape_x)) / 4.9
    nodes$x <- (nodes$cytoscape_x - min(nodes$cytoscape_x)) / units_per_inch + .32
    nodes$y <- (max(nodes$cytoscape_y) - nodes$cytoscape_y) / units_per_inch + .18
    width <- max(nodes$x) + .32
    height <- max(nodes$y) + .18
    # Keep the saved TF and enzyme positions. Space the original lipid cluster
    # into rows so each species can be read in the exported panel.
    lipid_order <- which(lipids)[order(nodes$y[lipids], nodes$x[lipids])]
    n_cols <- 8L
    lipid_rows <- split(lipid_order, (seq_along(lipid_order) - 1L) %/% n_cols)
    for (row in seq_along(lipid_rows)) {
      ids <- lipid_rows[[row]]
      nodes$x[ids[order(nodes$x[ids])]] <- seq(.38, width - .38, length.out = n_cols)[seq_along(ids)]
      nodes$y[ids] <- .22 + (row - 1L) * .18
    }
    box <- c(.62, .123)
    ellipse <- c(.103, .057)
    nodes$border <- ifelse(nodes$type == "TF", "#999999", NA_character_)
    # The supplementary legend encodes strength independently of sign.
    edges$opacity <- scales::rescale(abs(edges$mor), to = c(.24, .70), from = c(0, 1))
  } else {
    genes <- c("Cyp2d9", "Cyp2c38", "Cyp2b13", "Cyp2b9")
    chosen <- c("PS(20:0_22:6)", "FA(15:2)", "Cer(18:0;O2/24:4)", "ST(29:2;O;S)", "TG(16:0_15:2_22:6)",
      "PG(18:1_15:2)", "DG(22:0_22:6)", "HexCer(18:1;O2/18:0)", "FA(15:2;O)", "SHexCer(34:2;O2)")
    loc <- match(c(genes, chosen), nodes$node)
    stopifnot(!anyNA(loc))
    nodes <- nodes[loc, ]
    nodes$x <- c(.739, 1.328, 1.944, 2.522, c(.449, 1.241, 2.023, 2.809)[c(1:4, 1:4, 2:3)])
    nodes$y <- c(rep(1.217, 4), rep(c(.754, .466, .182), c(4, 4, 2)))
    nodes$label <- nodes$node
    split_labels <- c("Cer(18:0;O2/\n24:4)", "TG(16:0_15:2_\n22:6)", "HexCer(18:1;\nO2/18:0)", "SHexCer(34:2;\nO2)")
    nodes$label[match(chosen[c(3, 5, 8, 10)], nodes$node)] <- split_labels
    edges <- subset(edges, node1 %in% chosen & node2 %in% genes)
    stopifnot(nrow(edges) > 0L)
    width <- 3.46
    height <- 1.44
    box <- c(.765, .265)
    ellipse <- c(.282, .117)
    nodes$border <- NA_character_
  }
  start <- match(edges$node1, nodes$node)
  dest <- match(edges$node2, nodes$node)
  stopifnot(!anyNA(start), !anyNA(dest))
  edges <- transform(edges, x = nodes$x[start], y = nodes$y[start], xend = nodes$x[dest], yend = nodes$y[dest])
  lipid_nodes <- subset(nodes, type == "lipid")
  genes <- subset(nodes, type != "lipid")
  edge_width <- c(`3B` = .08, `3C` = .26, S14A = .077)[[panel]]
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edges, ggplot2::aes(x, y, xend = xend, yend = yend, alpha = opacity),
      linewidth = edge_width) + ggplot2::scale_alpha_identity() +
    ggplot2::geom_tile(data = lipid_nodes, ggplot2::aes(x, y, fill = fill), width = box[1L], height = box[2L],
      colour = if (panel == "3C") "grey30" else NA_character_, linewidth = .17) +
    ggplot2::geom_polygon(data = msp_ellipse(genes, ellipse[1L], ellipse[2L]),
      ggplot2::aes(x, y, group = node, fill = fill, colour = border), linewidth = .13) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::coord_fixed(xlim = c(0, width), ylim = c(0, height), expand = FALSE) +
    ggplot2::theme_void(base_family = manuscript_panel_font)
  if (panel == "3C") {
    p <- p + ggplot2::geom_text(data = lipid_nodes, ggplot2::aes(x, y, label = label), lineheight = .91,
      colour = "white", family = manuscript_panel_font, size = 6.5, size.unit = "pt") +
      ggplot2::geom_text(data = genes, ggplot2::aes(x, y, label = label), fontface = "italic", colour = "white",
        family = manuscript_panel_font, size = 7.5, size.unit = "pt") +
      ggplot2::annotate("text", x = 3.35, y = c(1.2, .45), label = c("Genes", "Lipids"), angle = 270,
        family = manuscript_panel_font, size = 7, size.unit = "pt")
  } else if (panel == "S14A") {
    p <- p + ggplot2::geom_text(data = lipid_nodes,
      ggplot2::aes(x, y, label = node), size = 4.15, size.unit = "pt",
      colour = "white", family = manuscript_panel_font) +
      ggplot2::geom_text(data = genes, ggplot2::aes(x, y, label = node),
        size = 3.75, size.unit = "pt", colour = "white",
        family = manuscript_panel_font, fontface = "italic")
  }
  msp_panel(p, list(nodes = nodes, edges = edges), width * 25.4, height * 25.4)
}

msp_lipid_validation <- function(panel, io, paths) {
  if (panel %in% c("3F", "3G")) {
    # Workflow 07 labels the knockdown rows by panel letter: F = Cyp2d9, G = Cyp2c38, and for once the
    # saved letters and the figure letters agree again. They parted company for six hours on 20 December
    # 2026, while the lipid split put the Cyp panels on Figure 4; the split was reversed the same evening
    # and the Cyp2d9 scatter is Figure 3F and the Cyp2c38 scatter Figure 3G once more. The map is kept
    # because everything below keys off the data letter, whatever the figure does next.
    letter <- c("3F" = "F", "3G" = "G")[[panel]]
    data <- subset(io$csv(file.path(paths$global, "Fig3FG_matched_lipids.csv")), panel == letter)
    stats <- subset(io$csv(file.path(paths$global, "Fig3FG_matched_ULM.csv")), panel == letter)
    points <- transform(data, x = pearson_r, t = knockdown_t, plot_t = display_t)
    score <- stats$ULM_score
    nominal <- stats$nominal_ULM_p
    gene <- stats$gene
    colour <- GONADAL_COLORS[[if (letter == "F") "Testes" else "Ovaries"]]
    limits <- c(-1, 1, -10.7, 14.8) # headroom keeps the score box off the points capped at 10
    ticks <- list(x = c(-1, 0, 1), y = c(-10, 0, 10))
    stopifnot(nrow(points) == stats$n_matched_lipids,
      all(abs(pmax(-10, pmin(10, points$t)) - points$plot_t) < 1e-12),
      sum(points$t != points$plot_t) == stats$n_capped_for_display, all(points$gene == gene))
    labels <- if (letter == "F") "PC(18:0_20:4)" else c("PI(36:3)", "PC(16:0_16:1)", "PE(16:0_16:1)",
      "HexCer(18:0;O2/24:1)", "SM(18:1;O2/16:0)", "SM(18:0;O2/16:0)")
    y_axis <- c("in vitro", "knockdown effect (t-value)")
    placement <- if (letter == "G") data.frame(lipid = labels, label_x = c(-.60, -.44, -.44, .22, .06, .06),
      label_y = c(11.1, 9.5, 7.9, -7.6, -9.0, -10.4), hjust = c(0, 0, 0, 1, 1, 1)) else
      data.frame(lipid = labels, label_x = -.66, label_y = 11.2, hjust = 0)
  } else if (panel %in% c("3J", "3K")) {
    sex <- if (panel == "3J") "female" else "male"
    comparison <- paste0(sex, "_KO_vs_WT")
    data <- subset(io$csv(file.path(paths$vivo, "ULM_matched_lipid_edges.csv")),
      reference_universe == "full" & contrast == comparison & reference_set == sex)
    stats <- subset(io$csv(file.path(paths$vivo, "ULM_summary.csv")),
      reference_universe == "full" & contrast == comparison & reference_set == sex & primary_comparison)
    points <- transform(data, x = reference_r, lipid = canonical_lipid, plot_t = t)
    score <- stats$ULM_score
    nominal <- stats$ULM_p_value
    gene <- "Cyp2c38"
    colour <- GONADAL_COLORS[[if (sex == "female") "Ovaries" else "Testes"]]
    limits <- c(-1, 1, min(-5.4, points$t), max(4.8, points$t))
    ticks <- list(x = c(-1, 0, 1), y = c(-4, 0, 4))
    # 3K: the KO run calls the SM 39:1;O2 peak SM 18:1;O2/21:0; the RT-checked crosswalk (Workflow 50)
    # gives it its FCG name, SM 17:1;O2/22:0 (22 December 2026)
    labels <- if (sex == "female") c("Cer(18:0;O2/19:0)", "Cer(18:0;O2/16:0)", "PS(20:4_22:6)") else
      c("Cer(18:1;O2/26:4)", "SM(17:1;O2/22:0)", "TG(16:0_18:1_24:5)")
    y_axis <- c("in vivo hetKO", sprintf("effect in %ss (t-value)", sex))
    placement <- if (sex == "female") data.frame(lipid = labels, label_x = c(.70, .98, -.95),
      label_y = c(-4.45, -5.15, 3.1), hjust = c(1, 1, 0), lead_x = c(.44, .95, -.42), lead_y = c(-4.2, -4.9, 2.85)) else
      data.frame(lipid = labels, label_x = c(.70, -.95, .98), label_y = c(-3.8, 3.6, -4.6), hjust = c(1, 0, 1),
        lead_x = c(.49, -.54, .95), lead_y = c(-3.55, 3.35, -4.35))
    stopifnot(nrow(points) == stats$n_matched_lipids)
  } else {
    data <- io$csv(file.path(paths$zonal_validation, "Mtmr11_male_PP_prespecified_source.csv"))
    stats <- io$csv(file.path(paths$zonal_validation, "Mtmr11_male_PP_prespecified_ULM.csv"))
    points <- transform(data, x = r, t = KD_t, plot_t = pmax(-15, pmin(15, KD_t)))
    stopifnot(nrow(points) == stats$n_lipids, all(points$n_animals == stats$n_reference_animals),
      all(points$gene == "Mtmr11" & points$context == "TPP"), stats$n_KD_background >= nrow(points))
    score <- stats$score
    nominal <- stats$p_value
    gene <- "Mtmr11"
    colour <- ZONATION_GONAD_COLORS[["TPP"]]
    limits <- c(-.75, .75, -19, 17)
    ticks <- list(x = c(-.7, 0, .7), y = c(-15, 0, 15))
    labels <- c("BMP(22:6_22:6)", "PC(18:0_18:1)", "PI(18:0_18:1)", "PI(36:1)", "PS(18:0_18:1)")
    y_axis <- c("in vitro", "knockdown effect (t-value)")
    # The three PI/PS points sit together at the lower cap, so their labels are spread down the left and
    # right margins instead of stacking on top of one another as they did in the revised draft.
    placement <- data.frame(lipid = labels, label_x = c(-.70, .74, -.18, .74, -.18), label_y = c(15.5, -13.3, -18.4, -16.2, -16.6),
      hjust = c(0, 1, 1, 1, 1), lead_x = c(-.45, .50, NA, .55, NA), lead_y = c(14.5, -12.3, NA, -15.4, NA))
  }
  msp_require(points, c("x", "t", "plot_t"), "lipid")
  stopifnot(nrow(stats) == 1L, all(is.finite(points$x) & abs(points$x) <= 1 & is.finite(points$t)),
    all(labels %in% points$lipid))
  if (panel != "5F") {
    correlation <- stats::cor(points$t, points$x)
    check <- correlation * sqrt((nrow(points) - 2) / (1 - correlation^2))
    stopifnot(abs(check - score) < 1e-8, abs(2 * stats::pt(-abs(check), nrow(points) - 2L) - nominal) < 1e-9)
  }
  points$labelled <- points$lipid %in% labels
  # James's Mtmr11 display trend follows the capped points. Other display trends
  # follow the original t statistics. The displayed score always comes from upstream.
  points$trend_t <- if (panel == "5F") points$plot_t else points$t
  # First-submission layout: no in-panel title, the coloured gene name opens both two-line axis titles,
  # only the end and zero ticks are labelled, and the score box is centred text.
  name <- msp_gene_markdown(gene, colour)
  box_x <- limits[2L] - .16 * diff(limits[1:2])
  # Main-figure scatters: scores to two significant figures, 67 mm tall to fill the Figure 3 rows.
  fig3 <- panel %in% c("3F", "3G", "3J", "3K")
  p <- ggplot2::ggplot(points, ggplot2::aes(x, plot_t)) +
    ggplot2::geom_smooth(ggplot2::aes(y = trend_t), method = "lm", formula = y ~ x,
      colour = "grey50", fill = "grey65", alpha = .45, linewidth = .35) +
    ggplot2::geom_point(colour = colour, shape = 16, size = .95) +
    ggplot2::annotate("label", x = box_x, y = limits[4L], label = sprintf("ULM score\n%s", sub("^-", "\u2212", sprintf(if (fig3) "%.2g" else "%.3g", score))),
      family = manuscript_panel_font, size = 7, size.unit = "pt", hjust = .5, vjust = 1, linewidth = .16,
      label.padding = grid::unit(1, "mm"), label.r = grid::unit(0, "mm")) +
    ggplot2::scale_x_continuous(breaks = seq(ticks$x[1L], ticks$x[3L], length.out = 5L), labels = msp_sparse_labels(ticks$x)) +
    ggplot2::scale_y_continuous(breaks = seq(ticks$y[1L], ticks$y[3L], length.out = 5L), labels = msp_sparse_labels(ticks$y)) +
    ggplot2::coord_cartesian(xlim = limits[1:2], ylim = limits[3:4], clip = "off") +
    ggplot2::labs(x = paste0(name, " in vivo association<br>(correlation coefficient)"),
      y = paste0(name, " ", y_axis[1L], "<br>", y_axis[2L])) + msp_theme() + msp_markdown_titles()
  tables <- list(points = points, ULM = stats)
  if (length(labels)) {
    p <- p + msp_placed_labels(points, placement, "lipid", "x", "plot_t", colour, gap = .012 * diff(limits[1:2]))
    tables$fixed_labels <- merge(points, placement, by = "lipid")[c("lipid", "x", "plot_t", "label_x", "label_y")]
  }
  msp_panel(p, tables, 59, if (fig3) 67 else 62)
}

msp_networks <- function(panel, io, paths) {
  if (panel == "3A") return(msp_mofa_factors(io, paths))
  if (panel %in% c("3B", "3C", "S14A")) return(msp_sparse_network(panel, io, paths))
  msp_lipid_validation(panel, io, paths)
}
