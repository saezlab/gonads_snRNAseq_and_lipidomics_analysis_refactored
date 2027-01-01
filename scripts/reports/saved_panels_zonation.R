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
  if (panel == "old_4B") {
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
      ggplot2::geom_vline(xintercept = c(-1, 1) * counts$zonation_boundary_t, linetype = "dashed", linewidth = .24, colour = "grey32"),
      ggplot2::geom_hline(yintercept = c(-1, 1) * counts$sex_boundary_t, linetype = "dashed", linewidth = .24, colour = "grey32"))
    axis_names <- list(msp_axis_title("Zonation", "bias (t-statistic)"), msp_axis_title("Gonadal sex", "bias (t-statistic)"))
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
    axis_names <- list(msp_sex_title("female", "zonation bias (t-statistic)"), msp_sex_title("male", "zonation bias (t-statistic)"))
    output_tables <- list(selected = selected, threshold = data.frame(interaction_t = threshold, opposing_abs_t = 1))
  }
  msp_require(d, c("x", "y", "category"), "gene")
  stopifnot(all(is.finite(d$x) & is.finite(d$y)), all(d$category %in% c(names(msp_zonal_colours), "Other")))
  d$plot_x <- pmax(-low, pmin(low, d$x))
  d$plot_y <- pmax(-low, pmin(low, d$y))
  d$labelled <- d$gene %in% genes
  bg <- subset(d, category == "Other")
  foreground <- subset(d, category != "Other")
  # Fixed label positions in the order of genes, as laid out in the first submission: 4A clear of both bands,
  # 3C clear of the points, with two labels above the capped genes at the top.
  placement <- if (panel == "5A") data.frame(gene = genes,
    # The three gonadal female pericentral labels (Cyp2b13, Sult3a1, Rnf170) share one left edge to the right
    # of their points, connectors drawn from that edge, so that the connectors line up.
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
    msp_placed_labels(d, placement, "gene", "plot_x", "plot_y", c(msp_zonal_colours, Other = "grey60"), gap = .25, size = 7, face = "italic",
      line = if (panel == "old_4B") msp_linewidth(.2) else msp_pt_to_linewidth(.258)) +  # 5A: the leader weight of Figure 1C
    ggplot2::scale_colour_manual(values = c(msp_zonal_colours, Other = "#666666"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = c(-1, -.5, 0, .5, 1) * low, labels = msp_sparse_labels(c(-low, 0, low))) +
    ggplot2::scale_y_continuous(breaks = c(-1, -.5, 0, .5, 1) * low, labels = msp_sparse_labels(c(-low, 0, low))) +
    ggplot2::coord_fixed(xlim = bounds, ylim = if (panel == "old_4B") c(-21.8, 22.9) else bounds, expand = FALSE) +
    ggplot2::labs(x = axis_names[[1L]], y = axis_names[[2L]]) + msp_theme() +
    # old 4B only, where the y-axis title sat too far out and has to match the x axis: the y-axis
    # title sat ~0.25 mm further from its tick labels than the x-axis title does, because the
    # rotated glyph box clears the widest label. Trim the right margin so the two gaps match.
    (if (panel == "5A") msp_markdown_titles() + ggplot2::theme(axis.title.y = ggtext::element_markdown(
      angle = 90, margin = ggplot2::margin(r = 1.3))) else NULL)
  tables <- c(list(points = d), output_tables)
  if (panel == "old_4B") {
    # No lobule of its own: the one of old Figure 4A stood beside it, its gap level with zero on this y axis. The page is
    # that of Figure 4C, so the two plots have one size and one level.
    return(msp_panel(msp_page(194, 206, list(msp_page_text("", 0, 0)), plot, c(0, 0, 194, 206)), tables,
      msp_page_mm(194), msp_page_mm(206), "transparent"))
  }
  # 4A: the slice of the male lobule along the y axis and of the female one under the x axis, each pointing from
  # pericentral to periportal as its axis does. The plot itself keeps the 175 x 192 pt it had as a page of its own.
  # The two slices are one drawing (James, 31 December 2026): one geometry, only the orientation and the colors differ.
  # The female one is centered on x = 125.03.
  slice <- function(x, y, gonad, ...) msp_lobule_wedge(x, y, length = 61.8, width = 14.93, msp_wedge_colours(gonad),
    boundary = c(.512, .336), short = .883, label_at = c(PC = .227, PP = .766), label_across = .5, vein = c(5.69, 8.71), ...)
  wedges <- list(slice(16.7, 113.45, "Testes"),
    slice(125.03 - 61.8 / 2, 195.93, "Ovaries", towards = "right", long_side = "bottom"))
  msp_panel(msp_page(194, 198, wedges, plot, c(19, 0, 175, 192)), tables, msp_page_mm(194), msp_page_mm(198), "transparent")
}

# How many genes were selected in each context, and what was done with them: correlation with the lipids, which gives
# the associations in 5C. Laid out in points of its own page (171 x 154, y down from the top).
# The page is transparent and reaches 43.4 pt over the left margin of 5C, so that the last four arrows can end at its
# bars. 5B therefore has to be DRAWN AFTER 5C: 5C's page is opaque, and panels are merged in the order of the rows of
# results/figure_panels/main_figure_layout.csv, so the Fig5B row follows the Fig5C row there. The assembly report
# lists the two crop boxes as overlapping, which is what this overlap is: no ink of 5C is covered.
# Connectors are 0.4 pt on the printed page, and their horizontal and vertical runs stand on one grid,
# multiples of 0.72 pt plus 0.24 pt from the top left corner of the page, so that all of them render alike. Here each run
# stands on a multiple of 0.72 pt from the panel's own corner, and the layout places that corner on the grid of the page.
MSP_CONNECTOR_PT <- .4
MSP_LINE_GRID_PT <- .72
msp_on_grid <- function(v) all(abs(v / MSP_LINE_GRID_PT - round(v / MSP_LINE_GRID_PT)) < 1e-6)
msp_zone_counts <- function(io, paths) {
  counts <- subset(io$csv(file.path(paths$zone, "panel_source_data/Fig5B_selected_gene_counts.csv")), version == "revised_reoptimized")
  genes <- io$csv(file.path(paths$zone, "sex_specific_zonation_genes_summary.csv"))
  cats <- c(OPP = "Ovaries periportal", OPC = "Ovaries pericentral", TPC = "Testes pericentral", TPP = "Testes periportal")
  stopifnot(nrow(counts) == length(cats), setequal(counts$context, names(cats)),
    all(counts$n_genes == table(genes$category)[cats[counts$context]]))
  counts$context <- factor(counts$context, levels = names(cats))
  # Axis from 0 to 100 genes; bars in the order of names(cats) from the top. The bars carry no row labels: their
  # colours are those of 5A, whose wedges name the zones.
  zero <- 5
  gene <- .59085
  axis <- 137.7
  bars <- data.frame(context = counts$context, n_genes = counts$n_genes, end = zero + counts$n_genes * gene,
    y = 33.12 + 28.8 * (as.integer(counts$context) - 1))
  stopifnot(max(bars$n_genes) <= 100)
  # A square of 8 x 8 cells, each 2.16 pt (James, 31 December 2026): a symbol, so the number of cells carries no data. All of its lines stand on the line grid too, so they are equally
  # thick and evenly spaced at 100, 200 and 300 dpi.
  icon <- c(left = 96.48, width = 17.28, height = 17.28)
  stopifnot("A line of a Figure 5B grid is off the line grid" = msp_on_grid(c(icon[["left"]] + icon[["width"]] * (0:8) / 8,
    outer(bars$y - icon[["height"]] / 2, icon[["height"]] * (0:8) / 8, "+"))),
    "A Figure 5B bar leaves no room for its arrow" = max(bars$end) + 2.1 + 2.76 < icon[["left"]] - 2.2)
  # The last arrows end at the segments of the first class (TG) in 5C that hold each context's lipids: periportal and
  # pericentral female above, pericentral and periportal male below. They are asserted below to stay inside the
  # overlap the Fig5B row of main_figure_layout.csv gives this page over 5C.
  link <- data.frame(context = names(cats), bend = c(131.04, NA, 131.04, 123.84), y = c(44.64, 61.92, 120.96, 130.32))
  link <- link[match(bars$context, link$context), ]
  stopifnot("A Figure 5B arrow has lost its context" =
    identical(as.character(link$context), as.character(bars$context)))
  # Where the arrows stop, in this page's own points. The tips have to land beyond 5C's left edge, which is where
  # 5C's bars are, and inside this page; both edges are read from the figure's own layout, so a future move of
  # either panel fails here instead of printing four arrows into white space or off the page.
  tip <- 170
  layout <- utils::read.csv("results/figure_panels/main_figure_layout.csv", stringsAsFactors = FALSE)
  slot <- function(reference) layout[layout$reference == reference, ]
  b <- slot("Fig5B"); cc <- slot("Fig5C")
  stopifnot("Figure 5B and 5C are no longer a single row of the layout" = nrow(b) == 1L && nrow(cc) == 1L,
    "Figure 5B is no longer drawn after 5C, so 5C's page would cover its arrows" =
      which(layout$reference == "Fig5B") > which(layout$reference == "Fig5C"),
    "A Figure 5B arrow stops short of 5C" = tip > cc$left_pt - b$left_pt,
    "A Figure 5B arrow runs off its own page" = tip <= b$width_pt,
    # ONE WEIGHT AND ONE HEAD FOR ALL EIGHT, held here as well as in tests/test_panel_arrow_weight.R.
    # James asked on 27 December 2026 for these arrows to be harmonised, on the reading that their
    # shafts were of different thicknesses. Measured at 600 dpi they are not: every shaft is 0.36 to
    # 0.48 pt, which is ONE nominal 0.4 pt line falling on different pixel phases, and the eight heads
    # are identical to within one pixel. They are identical because all eight take msp_page_arrow()'s
    # defaults - no call below passes a width or a head - and that is what is asserted.
    "The eight arrows left of Figure 5C no longer share one shaft and one head" =
      identical(unname(unlist(formals(msp_page_arrow)[c("line", "head", "half")])), c(.4, 2.76, 1.6)),
    # All four tips land on one vertical, so the heads line up against 5C's bars rather than stepping.
    "The four arrows into Figure 5C no longer tip on one vertical" = length(tip) == 1L)
  # THE ONE THING THAT DOES DIFFER, AND WHY IT STAYS. The lowest arrow bends at x = 123.76 and the two
  # above it at 130.98, so its last horizontal run is 7.22 pt longer. That stagger is structural, not
  # an oversight: put the lowest bend at 130.98 too and the pericentral-male vertical (y 91.09 to
  # 120.9) and the periportal-male one (120.2 to 130.4) would meet at y 120.5 and read as a single line
  # feeding two tips, so a reader could not tell which bar reaches which class. Asserted, so that
  # "harmonising" the bends later fails here with the reason rather than quietly merging two arrows.
  bent <- which(!is.na(link$bend))
  stopifnot("A run of a Figure 5B arrow is off the line grid" = msp_on_grid(c(bars$y, link$y, stats::na.omit(link$bend))))
  stopifnot("Two arrows of Figure 5B share a vertical, so one cannot be told from the other" =
    length(bent) < 2L || all(utils::combn(bent, 2L, function(pair) {
      i <- pair[1L]; j <- pair[2L]
      if (abs(link$bend[i] - link$bend[j]) >= 2) return(TRUE)   # staggered: nothing can merge
      run <- function(k) sort(c(bars$y[k], link$y[k]))
      min(run(i)[2L], run(j)[2L]) - max(run(i)[1L], run(j)[1L]) < -2  # on one x: must stay apart
    })))
  arrows <- lapply(seq_len(nrow(bars)), function(i) {
    y <- bars$y[i]
    from <- icon[["left"]] + icon[["width"]] + 1.4
    list(msp_page_arrow(c(bars$end[i] + 2.1, icon[["left"]] - 2.2), c(y, y), MSP_CONNECTOR_PT),
      msp_page_matrix_icon(icon[["left"]], y - icon[["height"]] / 2, icon[["width"]], icon[["height"]], 8, 8),
      if (is.na(link$bend[i])) msp_page_arrow(c(from, tip), c(y, y), MSP_CONNECTOR_PT) else
        msp_page_arrow(c(from, link$bend[i], link$bend[i], tip), c(y, y, link$y[i], link$y[i]), MSP_CONNECTOR_PT))
  })
  ticks <- data.frame(genes = c(0, 50, 100), label = c("0", "", "100"))
  ticks$x <- zero + ticks$genes * gene
  type <- function(...) ggplot2::geom_text(..., inherit.aes = FALSE, size = 7, size.unit = "pt", vjust = 0,
    family = manuscript_panel_font)
  axis_line <- msp_pt_to_linewidth(MSP_AXIS_PT)
  p <- msp_page(171, 154, c(unlist(arrows, recursive = FALSE),
      list(msp_page_text("gene \u00d7 lipid", icon[["left"]] + icon[["width"]] / 2, 9.8, 7, hjust = .5), msp_page_text("correlations", icon[["left"]] + icon[["width"]] / 2, 18.4, 7, hjust = .5),
        msp_page_text("Gene no.", zero + 50 * gene, axis + 15.4, 8, hjust = .5)))) +
    ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = zero, xmax = end, ymin = y - 9.02, ymax = y + 9.02, fill = context),
      inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(values = ZONATION_GONAD_COLORS, guide = "none") +
    type(data = bars, ggplot2::aes(end - 1, y + 2.5, label = n_genes), colour = "white", hjust = 1) +
    ggplot2::annotate("segment", x = c(zero, zero), xend = c(zero, zero + 100 * gene), y = c(15.4, axis), yend = c(axis, axis),
      linewidth = axis_line, lineend = "square") +
    ggplot2::geom_segment(data = ticks, ggplot2::aes(x, axis, xend = x, yend = axis + 1.5), inherit.aes = FALSE,
      linewidth = axis_line) +
    type(data = ticks, ggplot2::aes(x, axis + 7.3, label = label))
  msp_panel(p, counts, msp_page_mm(171), msp_page_mm(154), "transparent")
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
  # The class names are 7 pt. The height they gave up stands above them, so the bars keep the place at which the
  # arrows of 5B end on the first class.
  names_gain <- (max(vapply(class_order, msp_width_pt, 0, size = 8)) - max(vapply(class_order, msp_width_pt, 0, size = 7))) * 25.4 / 72
  bars <- function(gonad) {
    top <- gonad == "Ovaries"
    data <- p[p$gonad_bias == gonad, ]
    scale <- if (top) ggplot2::scale_y_continuous else ggplot2::scale_y_reverse
    axis <- scale(breaks = c(0, 1), expand = c(0, 0), position = "right")
    theme <- if (top) ggplot2::theme(axis.text.x.top = ggplot2::element_text(angle = 90, hjust = 0, vjust = .5, size = 7)) else
      ggplot2::theme(axis.text.x = ggplot2::element_blank())
    ggplot2::ggplot(data, ggplot2::aes(lipid_class, proportion, fill = key, group = zonation)) +
      ggplot2::geom_col(width = .76, colour = "black", linewidth = msp_pt_to_linewidth(.2)) +
      # Unclipped: the outlines at 0 and 1 lie on the edge of the plotting area, which would cut half of each away.
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::scale_fill_manual(values = cols, guide = "none") + axis +
      ggplot2::scale_x_discrete(position = if (top) "top" else "bottom", drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL) + msp_theme() + theme +
      ggplot2::theme(plot.margin = ggplot2::margin(if (top) names_gain else 0, 1, 0, 2, "mm"), axis.ticks.x = ggplot2::element_blank(),
        plot.background = ggplot2::element_blank(),  # it would cover the male symbol of the strip above
        axis.line.x = ggplot2::element_blank())
  }
  # Which end of the strip's axis is which sex: plot_t is the female-high statistic (asserted above), so female stands at
  # the top and male at the bottom, 9.5 pt. The axis title fills the height of the strip, so the symbols stand just
  # above and below it, left of the tick labels. x: center, in points left of the axis; y: baseline, above each end.
  sex_mark <- function(label, end, y, sex) ggplot2::annotation_custom(grid::textGrob(label, grid::unit(-20.3, "bigpts"),
    grid::unit(end, "npc") + grid::unit(y, "bigpts"), hjust = .5, vjust = 0,
    gp = grid::gpar(fontsize = MSP_INLINE_SEX_PT, col = GONADAL_COLORS[[sex]], fontfamily = manuscript_panel_font)))
  strip <- ggplot2::ggplot(d, ggplot2::aes(lipid_class, plot_t, colour = gonad_bias)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .24) +
    sex_mark("\u2640", 1, 1.2, "Ovaries") + sex_mark("\u2642", 0, -5.8, "Testes") + ggplot2::coord_cartesian(clip = "off") +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .22, height = 0, seed = 1), size = .7, stroke = 0) +
    ggplot2::scale_colour_manual(values = GONADAL_COLORS, guide = "none") +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = c(-20, 20), labels = msp_sparse_labels(c(-20, 20)),
      sec.axis = ggplot2::sec_axis(~ ., breaks = NULL, name = "Proportion of lipid species")) +
    ggplot2::labs(x = NULL, y = "Gonadal\nsex bias") + msp_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(), axis.line.x = ggplot2::element_blank(),
      axis.line.y.right = ggplot2::element_blank(),
      plot.background = ggplot2::element_blank(),  # it would cover half of the outline at 0 of the bars above
      plot.margin = ggplot2::margin(1, 1, 1, 2, "mm"))
  legend <- data.frame(x = c(.10, .62), fill = c("grey74", "white"), label = c("PC- and PP-associated", "No association"))
  key <- ggplot2::ggplot(legend) +
    ggplot2::geom_tile(ggplot2::aes(x, 0, fill = fill), width = .03, height = .75, colour = "black", linewidth = msp_pt_to_linewidth(.2)) +
    ggplot2::geom_text(ggplot2::aes(x + .025, 0, label = label), hjust = 0, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_fill_identity() + ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(-.7, .7), expand = FALSE) + ggplot2::theme_void()
  plot <- patchwork::wrap_plots(bars("Ovaries"), strip, bars("Testes"), key, ncol = 1, heights = c(1, .6, 1, .16))
  msp_panel(plot, list(proportions = p, species = d), 92, 72)
}

# Figure 5D's page and the region the four networks are drawn into, in points. The page was 276 pt wide while a
# lobule cartoon stood in its first 26 pt; with the cartoon dropped the networks move to the page's own left
# margin and the page loses exactly those 26 pt. Nothing is scaled: the region keeps its 247.58 x 150.45 pt and
# only its left edge moves, so every box, leader and name keeps the size it had.
# The 2 pt left margin is the one the cartoon used to leave: with the region hard against x = 0 the key's first
# rule lands on the page edge itself, which is the one place a renderer can clip.
# 39 pt taller since 29 December 2026, when Figure 5's three rows were set to one height. The unit of the
# drawing is unchanged (2.691 pt), so boxes, names and lines keep their size and only the white space grows.
MSP_6D_PAGE <- c(width = 252, height = 191)
MSP_6D_REGION <- c(2, 0, 247.58, 189.45)
MSP_6D_UNITS <- c(width = 92, height = 55.9 + 39 * 92 / 247.58)

msp_zonal_boxes <- function(io, paths) {
  genes <- data.frame(gene = c("Fmo3", "Mtmr11", "Sult3a1", "Kitl"), context = c("OPP", "TPP", "OPC", "TPC"),
    # Units of .95 mm (2.691 pt): the 92 x 55.9 mm layout at the 95.2% it had been placed at in Figure 4.
    x = c(22.6, 69.4, 22.6, 69.4), y = MSP_6D_UNITS[["height"]] - c(3.3, 3.3, 38.9, 38.9))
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
    data$box_x <- g$x + c(-1, 0, 1, -1, 0, 1)[k] * 15.35  # boxes wide enough for "LPE(O-20:0)" at 7 pt
    data$box_y <- g$y - 14 - c(0, 0, 0, 1, 1, 1)[k] * 8.5
    data$gene_x <- g$x
    data$gene_y <- g$y
    data$fill <- g$fill
    data$text <- g$text
    data$display_label <- vapply(data$lipid, wrap, character(1L))
    data$correlation_sign <- ifelse(data$r_new >= 0, "Positive r", "Negative r")
    data
  }))
  key <- data.frame(x = c(.5, 27), xend = c(6.5, 33), y = 1.6, correlation_sign = c("Positive r", "Negative r"))
  boxes <- msp_round_box(transform(nodes, x = box_x, y = box_y), width = 14.85, height = 6.2, radius = 1)
  plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = nodes, ggplot2::aes(gene_x, gene_y - 2.6, xend = box_x, yend = box_y + 3.1, linetype = correlation_sign), linewidth = .24) +
    ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = box, fill = fill), colour = "black", linewidth = .14) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(box_x, box_y, label = display_label, colour = text),
      size = 7, size.unit = "pt", lineheight = .84, family = manuscript_panel_font) +
    ggplot2::geom_polygon(data = msp_ellipse(genes, 7.6, 2.7), ggplot2::aes(x, y, group = gene, fill = fill), colour = "black", linewidth = .24) +
    ggplot2::geom_text(data = genes, ggplot2::aes(x, y, label = gene, colour = text),
      size = 7, size.unit = "pt", fontface = "italic", family = manuscript_panel_font) +
    ggplot2::geom_segment(data = key, ggplot2::aes(x, y, xend = xend, yend = y, linetype = correlation_sign), linewidth = .24) +
    ggplot2::geom_text(data = key, ggplot2::aes(xend + 1, y, label = correlation_sign), hjust = 0,
      size = 7, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::scale_linetype_manual(values = c(`Positive r` = "solid", `Negative r` = "22"), guide = "none") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::coord_fixed(xlim = c(0, MSP_6D_UNITS[["width"]]), ylim = c(0, MSP_6D_UNITS[["height"]]), expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = manuscript_panel_font)
  # THE LOBULE CARTOON IS GONE, 28 December 2026. Until today a female slice of the lobule stood above a male
  # one at the left of this page, meeting at the central vein, and carried the four PC / PP zone names that
  # keyed the four network colours. James asked for it to be dropped and the rest of the panel moved left, and
  # for no replacement zone labels: "they are in A just above and that should be obvious enough". Figure 5A
  # stands directly over this panel on the same four sex-and-zone colours and names both zones on its own axes,
  # so the key is read there. The drawing occupied the first 26 pt of the page; the networks now start where it
  # did and the page is 26 pt narrower, which is the width Figure 5E grows into.
  stopifnot("Figure 5D's region no longer keeps one unit in both directions" =
      abs(MSP_6D_REGION[3L] / MSP_6D_UNITS[["width"]] - MSP_6D_REGION[4L] / MSP_6D_UNITS[["height"]]) < .01,
    "A box of Figure 5D reaches the key or the network below it" =
      min(nodes$box_y) - 3.1 > 1.6 + 1.3 && min(nodes$box_y[nodes$gene_y == max(nodes$gene_y)]) - 3.1 > min(nodes$gene_y) + 2.7,
    "The networks of Figure 5D no longer start at the page's own left margin" = MSP_6D_REGION[1L] <= 2,
    "Figure 5D's region no longer fits its page" =
      MSP_6D_REGION[1L] + MSP_6D_REGION[3L] <= MSP_6D_PAGE[["width"]] &&
      MSP_6D_REGION[2L] + MSP_6D_REGION[4L] <= MSP_6D_PAGE[["height"]])
  msp_panel(msp_page(MSP_6D_PAGE[["width"]], MSP_6D_PAGE[["height"]], list(), plot, MSP_6D_REGION),
    list(pairs = nodes, representative_genes = genes),
    msp_page_mm(MSP_6D_PAGE[["width"]]), msp_page_mm(MSP_6D_PAGE[["height"]]), "transparent")
}

msp_zonal_heatmap <- function(panel, io, paths) {
  markers <- panel == "S14C"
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
    `old_4B` = msp_zone_scatter(panel, io, paths), `5A` = msp_zone_scatter(panel, io, paths),
    `5B` = msp_zone_counts(io, paths), `5C` = msp_zone_classes(io, paths), `5D` = msp_zonal_boxes(io, paths),
    S14C = msp_zonal_heatmap(panel, io, paths), S14F = msp_zonal_heatmap(panel, io, paths), S17B = msp_zone_threshold(io, paths))
}
