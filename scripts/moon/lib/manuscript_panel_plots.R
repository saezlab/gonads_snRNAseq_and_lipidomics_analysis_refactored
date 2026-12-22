# Layout and visual encoding for revised Figures S14B and S15A.

moon_ms_display_nodes <- function(replays, network, lipids, assert_display_set = TRUE) {
  msp_require(lipids, c("ID", "Testes vs Ovaries_tval"), "ID")
  genes <- c("Nr2f1", "Nr4a2", "Rxra", "Cebpb", "Pld1", "Hoxa10", "Ednra", "Ptger3",
    "Gnai1", "Pld2", "Mapk1", "Pla2g4a")
  z <- data.frame(node_id = c(paste0("Gene__", genes), moon_ms_pa_ids, moon_ms_lpc_ids),
    display_label = c(genes, moon_ms_pa, moon_ms_lpc),
    display_column = c(4, 4, 3, 3, 2, 5, 4, 4, 3, 2, 3, 2, rep(0, 5)),
    y = c(3.55, 3.05, 3.30, 2.62, 3.05, 1.80, 2.05, 1.55, 1.80, 2.05, .75, .75,
      3.15, 2.65, 2.15, 1.00, .50))
  is_lipid <- z$node_id %in% c(moon_ms_pa_ids, moon_ms_lpc_ids)
  is_literature <- z$display_label == "Cebpb"
  z$display_type <- ifelse(is_lipid, "Lipid",
    ifelse(z$display_label %in% c("Nr2f1", "Nr4a2", "Rxra", "Cebpb", "Hoxa10"), "TF", "Gene"))
  z$x <- unname(c(`5` = .47, `4` = 1.42, `3` = 2.37, `2` = 3.32, `0` = 4.62)[as.character(z$display_column)])
  targets <- unlist(strsplit(network$knockdown_designs$displayed_targets, "|", fixed = TRUE))
  z$knockdown_target <- z$node_id %in% targets
  by_depth <- function(depth) {
    a <- replays[[depth]]$nodes
    a[match(z$node_id, a$node_id), , drop = FALSE]
  }
  a4 <- by_depth("4")
  a6 <- by_depth("6")
  z$in_4_layers <- !is.na(a4$node_id)
  z$in_6_layers <- !is.na(a6$node_id)
  z$moon_layer_4 <- a4$level
  z$moon_layer_6 <- a6$level
  z$moon_score_4 <- a4$moon_score
  z$moon_score_6 <- a6$moon_score
  z$factor1_weight <- a6$factor1_weight
  # CHEBI:73858 is 1-stearoyl-sn-glycero-3-phosphocholine: the same compound the measured
  # LPC(18:0) node carries, so it takes that compound's measured gonadal contrast.
  alias <- z$node_id == "Metab__CHEBI:73858_unknown"
  measured_label <- ifelse(alias, moon_ms_lpc[1L], z$display_label)
  z$fcg_gonadal_t <- lipids[["Testes vs Ovaries_tval"]][match(ifelse(is_lipid, measured_label, NA), lipids$ID)]
  z$colour_source <- ifelse(is_lipid, "Workflow 03 FCG gonadal t",
    ifelse(is_literature, "unscored literature extension", "signed MOON score (testes-positive Factor 1)"))
  z$colour_value <- ifelse(is_lipid, z$fcg_gonadal_t, z$moon_score_6)
  z$colour_group <- ifelse(is.na(z$colour_value), "Unscored",
    ifelse(z$colour_value > 0, "Testes-associated", "Ovaries-associated"))
  # A node is drawn when an edge of the reviewed display set reaches it in this fit. For the
  # published fit that is the whole layout; a reduced fit drops the rows it never scored.
  drawn <- z$node_id %in% c(network$edges$source, network$edges$target)
  if (assert_display_set) {
    stopifnot(all(drawn), all(z$in_6_layers == !is_literature))
  } else if (!all(drawn)) {
    message("display nodes absent from this fit: ", paste(z$display_label[!drawn], collapse = ", "))
  }
  stopifnot(setequal(z$node_id[drawn], c(network$edges$source, network$edges$target)))
  keep <- function(x) if (is.data.frame(x)) x[drawn, , drop = FALSE] else x[drawn]
  complete <- all(drawn)
  z <- keep(z); a4 <- keep(a4); a6 <- keep(a6)
  is_lipid <- keep(is_lipid); is_literature <- keep(is_literature); alias <- keep(alias)

  scored_6 <- z$in_6_layers & !is_lipid & !is_literature
  common_scores <- z$in_4_layers & z$in_6_layers & !is_lipid
  fitted_lipid <- is_lipid & z$in_6_layers
  stopifnot(!anyNA(z$moon_score_6[scored_6]), all(is.na(z$moon_score_6[is_lipid | is_literature])),
    all(z$display_label[!alias & !is_literature & z$in_6_layers] ==
      a6$label[!alias & !is_literature & z$in_6_layers]),
    all(a6$chemical_id[alias & z$in_6_layers] == "CHEBI:73858"),
    all(z$moon_layer_6[!is_literature & z$in_6_layers] ==
      z$display_column[!is_literature & z$in_6_layers]),
    all(z$moon_layer_4[z$in_4_layers] == z$display_column[z$in_4_layers]),
    all(sign(z$moon_score_4[common_scores]) == sign(z$moon_score_6[common_scores])),
    !anyNA(z$fcg_gonadal_t[is_lipid]),
    all(sign(z$fcg_gonadal_t[fitted_lipid]) == sign(z$factor1_weight[fitted_lipid])),
    all(z$colour_value[!is_literature & !is.na(z$colour_value)] != 0))
  # The published layout is hand-placed: only a panel that lost nodes is re-spaced.
  attr(z, "layout_complete") <- complete
  z
}

moon_ms_network_plot <- function(nodes, edges) {
  lvl <- sort(unique(nodes$y), decreasing = TRUE)
  if (!isTRUE(attr(nodes, "layout_complete")) && length(lvl) > 1L) {
    gap <- pmin(-diff(lvl), .45)
    nodes$y <- (lvl[1L] - c(0, cumsum(gap)))[match(nodes$y, lvl)]
  }
  shift <- min(nodes$y) - .50
  gonad <- get_color_palette("gonadal")
  colours <- c("Testes-associated" = unname(gonad["Testes"]),
    "Ovaries-associated" = unname(gonad["Ovaries"]), "Unscored" = "#868686")
  edge_colours <- c(fitted = "#252525", six = "#919191", tested = "#D27D09", unsupported = "#777777")
  font <- manuscript_panel_font
  pt <- 7.1 / ggplot2::.pt
  ea <- .30
  eb <- .103
  ra <- .435
  rb <- .103
  genes <- nodes[nodes$display_type != "Lipid", ]
  lipids <- nodes[nodes$display_type == "Lipid", ]
  rings <- msp_ellipse(genes[genes$knockdown_target, ], ea + .038, eb + .036)
  ovals <- msp_ellipse(genes, ea, eb)
  ovals$border <- ifelse(ovals$display_type == "TF", "#666666", "transparent")
  from <- nodes[match(edges$source, nodes$node_id), ]
  to <- nodes[match(edges$target, nodes$node_id), ]
  dx <- to$x - from$x
  dy <- to$y - from$y
  norm <- sqrt(dx^2 + dy^2)
  stopifnot(all(norm > 0))
  ux <- dx / norm
  uy <- dy / norm
  border <- function(z) ifelse(z$display_type == "Lipid", 1 / pmax(abs(ux) / ra, abs(uy) / rb),
    1 / sqrt((ux / ea)^2 + (uy / eb)^2))
  a <- border(from) + .022 + .052 * from$knockdown_target
  b <- border(to) + .033 + .052 * to$knockdown_target
  seg <- data.frame(edges, x = from$x + ux * a, y = from$y + uy * a,
    xend = to$x - ux * b, yend = to$y - uy * b, ux = ux, uy = uy,
    width = ifelse(edges$style == "tested", .63, .39),
    lty = ifelse(edges$style == "unsupported" | !edges$retained_by_fit, "22", "solid"))

  # Draw the legend with the same edge and endpoint geometries as the network.
  legend <- data.frame(
    style = c("fitted", "fitted", "six", "tested", "unsupported", "tested"),
    interaction = c(1, -1, 1, 1, 1, 1),
    label = c("Activation", "Inhibition", "Six-layer only", "Enzyme knockdown",
      "Transcript check unsupported", "Tested, not retained by this fit"),
    used = c(TRUE, any(edges$interaction == -1), any(edges$style == "six"),
      any(edges$style == "tested" & edges$retained_by_fit),
      any(edges$style == "unsupported"),
      any(!edges$retained_by_fit & edges$knockdown_tested)))
  legend <- legend[legend$used, ]
  i <- seq_len(nrow(legend)) - 1L
  legend$x <- c(.14, 1.55, 3.38)[i %/% 2L + 1L]
  legend$y <- c(-.06, -.36)[i %% 2L + 1L] + shift
  legend$xend <- legend$x + .34
  legend$yend <- legend$y
  legend$ux <- 1
  legend$uy <- 0
  legend$width <- ifelse(legend$style == "tested", .63, .39)
  legend$lty <- ifelse(legend$style == "unsupported" | legend$label ==
    "Tested, not retained by this fit", "22", "solid")
  styling <- c("x", "y", "xend", "yend", "ux", "uy", "style", "interaction", "width", "lty")
  all <- rbind(seg[styling], legend[styling])
  act <- all[all$interaction == 1, ]
  inh <- all[all$interaction == -1, ]
  uns <- all[all$style == "unsupported", ]
  lx <- c(.4, 2.35, 4.2)
  ly <- -.95 + shift
  head_x <- c(.47, 1.42, 2.37, 3.32, 4.62)
  head_lab <- c("Layer 5", "Layer 4", "Layer 3", "Layer 2", "Measured lipids")
  header <- head_x %in% nodes$x

  ggplot2::ggplot() +
    ggplot2::annotate("text", x = head_x[header], y = 3.97,
      label = head_lab[header], family = font, size = pt, colour = "grey30") +
    (if (any(edges$evidence == "fitted_six_layers"))
      ggplot2::annotate("text", x = 1.90, y = 1.26, label = "Pld2 route found only at six layers",
        family = font, colour = "grey35", size = pt)) +
    (if (any(!edges$retained_by_fit & edges$knockdown_tested))
      ggplot2::annotate("text", x = 1.90, y = min(nodes$y) - .25,
        label = "Dashed: tested in CSB336, not retained by this fit",
        family = font, colour = "grey35", size = pt)) +
    ggplot2::geom_segment(data = all, ggplot2::aes(x, y, xend = xend, yend = yend,
      colour = edge_colours[style], linetype = lty, linewidth = width)) +
    ggplot2::geom_segment(data = act, ggplot2::aes(x = xend - ux * .08, y = yend - uy * .08,
      xend = xend, yend = yend, colour = edge_colours[style]), linewidth = .29,
      arrow = grid::arrow(length = grid::unit(1.5, "mm"), type = "closed", angle = 22)) +
    ggplot2::geom_segment(data = inh, ggplot2::aes(x = xend - uy * .068, y = yend + ux * .068,
      xend = xend + uy * .068, yend = yend - ux * .068, colour = edge_colours[style]), linewidth = .6) +
    ggplot2::geom_point(data = uns, ggplot2::aes((x + xend) / 2, (y + yend) / 2),
      shape = 21, size = 2.5, fill = "white", colour = "#777777", stroke = .35) +
    ggplot2::geom_text(data = uns, ggplot2::aes((x + xend) / 2, (y + yend) / 2),
      label = "×", size = pt, family = font, fontface = "bold") +
    ggplot2::geom_polygon(data = rings, ggplot2::aes(x, y, group = node_id),
      fill = NA, colour = edge_colours[["tested"]], linewidth = .65) +
    ggplot2::geom_tile(data = lipids, ggplot2::aes(x, y, fill = colours[colour_group]),
      width = 2 * ra, height = 2 * rb) +
    ggplot2::geom_polygon(data = ovals, ggplot2::aes(x, y, group = node_id,
      fill = colours[colour_group], colour = border), linewidth = .43) +
    ggplot2::geom_text(data = genes, ggplot2::aes(x, y, label = display_label), family = font,
      fontface = "italic", colour = "white", size = pt) +
    ggplot2::geom_text(data = lipids, ggplot2::aes(x, y, label = display_label),
      family = font, colour = "white", size = pt) +
    ggplot2::geom_text(data = legend, ggplot2::aes(xend + .06, y, label = label), hjust = 0,
      family = font, size = pt) +
    ggplot2::annotate("text", x = c(.14, 3.38), y = -.66 + shift, hjust = 0, family = font, size = pt,
      label = c("Orange outline marks a knockdown target", "Cebpb is a literature extension")) +
    ggplot2::annotate("text", x = lx, y = ly, label = names(colours),
      colour = unname(colours), family = font, size = pt, hjust = 0) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_linewidth_identity() + ggplot2::scale_linetype_identity() +
    ggplot2::coord_fixed(xlim = c(0, 5.30), ylim = c(-1.12 + shift, 4.15), expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = font) +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"))
}

moon_ms_grid_plot <- function(grid) {
  d <- grid[grid$displayed_in_S14A, ]
  d$primary_label <- factor(d$primary, levels = sort(unique(d$primary)))
  d$secondary_label <- factor(d$secondary, levels = sort(unique(d$secondary)))
  d$depth <- paste(d$layers, "layers")
  vars <- c(nodes = "Nodes", upstream_tfs = "Upstream TFs", observed_lipids = "Observed lipids",
    node_jaccard_vs_4_layer_reference = "Node Jaccard")
  ramp <- grDevices::colorRampPalette(c("#E6EDF5", "#143456"))(101L)
  all <- do.call(rbind, lapply(names(vars), function(key) {
    value <- d[[key]]
    nonempty <- d$nodes > 0
    scaled <- rep(NA_real_, length(value))
    scaled[nonempty] <- if (key == "nodes") scales::rescale(log10(value[nonempty])) else
      if (key == "node_jaccard_vs_4_layer_reference") value[nonempty] else scales::rescale(value[nonempty])
    label <- if (key == "node_jaccard_vs_4_layer_reference") sub("^0", "", sprintf("%.2f", value)) else as.character(value)
    data.frame(d, metric = vars[[key]], label = ifelse(nonempty, label, ""),
      fill = ifelse(nonempty, ramp[round(100 * scaled) + 1], "#E9E9E9"),
      text = ifelse(!is.na(scaled) & scaled > .57, "white", "black"))
  }))
  all$metric <- factor(all$metric, levels = unname(vars))
  ggplot2::ggplot(all, ggplot2::aes(secondary_label, primary_label)) +
    ggplot2::geom_tile(ggplot2::aes(fill = fill), colour = "white", linewidth = .3) +
    ggplot2::geom_tile(data = all[all$selected, ], fill = NA, colour = "black", linewidth = .42) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = text),
      ## 21 December type rule: no panel text below 7 pt. NOT yet rendered and
      ## checked - this grid packs a value into every cell of a faceted matrix,
      ## so 5.9 -> 7 is the one change in the pass that could overflow its tiles.
      ## cosmosR 1.21.2 is not installed, so S15A could not be re-rendered here.
      size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::geom_point(data = all[all$signed_route_retained, ], ggplot2::aes(colour = text),
      position = ggplot2::position_nudge(x = .33, y = .32), size = .34) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::facet_grid(rows = ggplot2::vars(depth), cols = ggplot2::vars(metric), switch = "y") +
    ggplot2::labs(x = "Secondary cutoff", y = "Primary cutoff",
      caption = paste("Jaccard reference is 4 layers at 0.75 / 0.75. Outlines mark the selected cutoffs.",
        "Dots mark the signed route. Grey cells are empty networks.", sep = "\n")) +
    ggplot2::theme_minimal(base_size = 7.3, base_family = manuscript_panel_font) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), strip.placement = "outside",
      panel.spacing.x = grid::unit(1.8, "mm"), panel.spacing.y = grid::unit(1.5, "mm"),
      strip.text.x = ggplot2::element_text(size = 7.1, face = "bold"),
      axis.text.x = ggplot2::element_text(size = 7, angle = 55, hjust = 1, colour = "black"),
      axis.text.y = ggplot2::element_text(size = 7, colour = "black"),
      plot.caption = ggplot2::element_text(size = 7, hjust = 0),
      plot.margin = ggplot2::margin(1.5, 2.0, 2.0, 2.0, "mm"))
}
