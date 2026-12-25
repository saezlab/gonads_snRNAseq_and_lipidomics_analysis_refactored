# Layout and visual encoding for revised Figures S15B and S16C.

moon_ms_display_nodes <- function(replays, network, lipids, assert_display_set = TRUE) {
  msp_require(lipids, c("ID", "Testes vs Ovaries_tval"), "ID")
  # The node set is the fit's own, as the edge set now is: every node an edge of this panel
  # reaches, and nothing else. Enzyme reaction instances are collapsed into their catalyst-to-lipid
  # edges and so are never drawn. Cebpb is the one unscored literature extension and is the only
  # node the fit does not score (James, 22 Dec 2026).
  literature <- paste0("Gene__", "Cebpb")
  drawn_ids <- unique(c(network$edges$source, network$edges$target))
  a6_all <- replays[["6"]]$nodes
  a4_all <- replays[["4"]]$nodes
  stopifnot(!any(drawn_ids %in% a6_all$node_id[a6_all$node_type == "enzyme_reaction_instance"]),
    setdiff(drawn_ids, c(a6_all$node_id, a4_all$node_id)) %in% literature)
  i6 <- match(drawn_ids, a6_all$node_id)
  i4 <- match(drawn_ids, a4_all$node_id)
  is_lipid <- startsWith(drawn_ids, "Metab__")
  is_literature <- drawn_ids %in% literature
  # A measured lipid's display label is the species it carries; CHEBI aliases take the measured
  # label of the same compound. Gene labels come from the fit.
  label <- ifelse(is.na(i6), a4_all$label[i4], a6_all$label[i6])
  label[is_literature] <- sub("^Gene__", "", drawn_ids[is_literature])
  level <- ifelse(is.na(i6), a4_all$level[i4], a6_all$level[i6])
  z <- data.frame(node_id = drawn_ids, display_label = label, display_column = level,
    stringsAsFactors = FALSE)
  # The literature extension sits one column upstream of the node it points at.
  for (node in literature) {
    k <- which(z$node_id == node)
    if (length(k)) {
      target <- network$edges$target[network$edges$source == node]
      z$display_column[k] <- max(z$display_column[z$node_id %in% target]) + 1L
    }
  }
  stopifnot(!anyNA(z$display_column), all(z$display_column %in% c(0L, 2L, 3L, 4L, 5L)),
    all(is_lipid == (z$display_column == 0L)))
  # One barycentric pass, from the measured lipids upstream: each column is ordered by the mean
  # row of the nodes it points at, so the hand-placed layout is replaced by one the fit implies.
  z$y <- NA_real_
  span <- c(.62, 3.55)
  # Rows are a fixed distance apart and each column is centred, rather than every column being
  # stretched across the full height: a column of two would otherwise sit at the extremes and its
  # edges cross the panel to reach the middle of the next one.
  gap <- diff(span) / max(4L, max(table(z$display_column)) - 1L)
  place <- function(k, order_by) {
    k <- k[order(order_by, z$display_label[k])]
    top <- mean(span) + gap * (length(k) - 1L) / 2
    z$y[k] <<- top - gap * (seq_along(k) - 1L)
  }
  lipid_rows <- which(z$display_column == 0L)
  place(lipid_rows, match(z$display_label[lipid_rows], c(moon_ms_pa, moon_ms_lpc)))
  for (col in sort(setdiff(unique(z$display_column), 0L))) {
    k <- which(z$display_column == col)
    barycentre <- vapply(z$node_id[k], function(node) {
      target <- network$edges$target[network$edges$source == node]
      mean(z$y[z$node_id %in% target], na.rm = TRUE)
    }, numeric(1L))
    place(k, -barycentre)
  }
  stopifnot(!anyNA(z$y))
  # Transcription factors take a drawn border. The two lists are explicit and exhaustive so that a
  # gene neither list names fails here rather than being drawn as the wrong kind of node.
  moon_ms_tf <- c("Nr2f1", "Nr4a2", "Rxra", "Cebpa", "Cebpb", "Hoxa10", "Rora", "Klf10", "Tbx2", "Mycn")
  moon_ms_effector <- c("Pld1", "Pld2", "Pla2g4a", "Enpp2", "Ednra", "Ptger3", "Gnai1", "Mapk1")
  stopifnot(all(z$display_label[!is_lipid] %in% c(moon_ms_tf, moon_ms_effector)))
  z$display_type <- ifelse(is_lipid, "Lipid",
    ifelse(z$display_label %in% moon_ms_tf, "TF", "Gene"))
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
  # Every node here is reached by an edge of this panel, and every node an edge reaches is here:
  # the node set and the edge set are the same fit, so neither can quietly diverge from the other.
  stopifnot(setequal(z$node_id, c(network$edges$source, network$edges$target)))
  if (assert_display_set) {
    stopifnot(all(z$in_6_layers == !is_literature))
  }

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
  # The layout is computed above from the fit's own layers, so the plot does not re-space it.
  attr(z, "layout_complete") <- TRUE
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
  edge_colours <- c(fitted = "#252525", six = "#919191", tested = "#D27D09",
    unsupported = "#777777", disputed = "#9C6ABF")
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
    lty = ifelse(edges$style == "unsupported", "22", "solid"))

  # Draw the legend with the same edge and endpoint geometries as the network.
  legend <- data.frame(
    style = c("fitted", "fitted", "six", "tested", "unsupported", "disputed"),
    interaction = c(1, -1, 1, 1, 1, 1),
    label = c("Activation", "Inhibition", "Six-layer only", "Lipid measured after knockdown",
      "Transcript check unsupported", "Prior citation disputed"),
    used = c(TRUE, any(edges$interaction == -1), any(edges$style == "six"),
      any(edges$style == "tested"), any(edges$style == "unsupported"),
      any(edges$style == "disputed")))
  legend <- legend[legend$used, ]
  i <- seq_len(nrow(legend)) - 1L
  legend$x <- c(.14, 1.55, 3.38, 4.75)[i %/% 2L + 1L]
  legend$y <- c(-.06, -.36)[i %% 2L + 1L] + shift
  legend$xend <- legend$x + .34
  legend$yend <- legend$y
  legend$ux <- 1
  legend$uy <- 0
  legend$width <- ifelse(legend$style == "tested", .63, .39)
  legend$lty <- ifelse(legend$style == "unsupported", "22", "solid")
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
    (if (any(edges$evidence == "fitted_six_layers" & edges$route == "Pld2"))
      ggplot2::annotate("text", x = 1.90, y = 1.26, label = "Pld2 route found only at six layers",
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
  d <- grid[grid$displayed_in_S16C, ]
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
      ## 21 December type rule: no panel text below 7 pt. This grid packs a value
      ## into every cell of a faceted matrix, so 5.9 -> 7 was the one change in
      ## that pass that could overflow its tiles. Rendered and looked at on
      ## 25 December 2026, with cosmosR 1.21.2 installed: it does, slightly. The
      ## three-digit node counts in the 0.25 and 0.5 primary rows (108, 151, 136,
      ## 182) fill their tiles edge to edge and touch the cell borders. Every
      ## selected cutoff cell, and every cell in the three other metrics, is
      ## clear. Leave the type size; narrow the tiles or drop the leading digit
      ## if James wants it clean.
      size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    ggplot2::geom_point(data = all[all$route_retained_all_three_PA, ], ggplot2::aes(colour = text),
      position = ggplot2::position_nudge(x = .33, y = .32), size = .34) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::facet_grid(rows = ggplot2::vars(depth), cols = ggplot2::vars(metric), switch = "y") +
    ggplot2::labs(x = "Secondary cutoff", y = "Primary cutoff",
      caption = paste("Jaccard reference is 4 layers at 0.75 / 0.75. Outlines mark the selected cutoffs.",
        "Dots mark a signed route to all three PA species. Grey cells are empty networks.", sep = "\n")) +
    ggplot2::theme_minimal(base_size = 7.3, base_family = manuscript_panel_font) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), strip.placement = "outside",
      panel.spacing.x = grid::unit(1.8, "mm"), panel.spacing.y = grid::unit(1.5, "mm"),
      strip.text.x = ggplot2::element_text(size = 7.1, face = "bold"),
      axis.text.x = ggplot2::element_text(size = 7, angle = 55, hjust = 1, colour = "black"),
      axis.text.y = ggplot2::element_text(size = 7, colour = "black"),
      plot.caption = ggplot2::element_text(size = 7, hjust = 0),
      plot.margin = ggplot2::margin(1.5, 2.0, 2.0, 2.0, "mm"))
}
