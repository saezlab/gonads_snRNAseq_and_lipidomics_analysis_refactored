# December Figure 6 panel layouts adapted from James's figure_6.R.
cf6_revised_font <- "Arial"
cf6_revised_colours <- stats::setNames(
  unname(ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")]), cf6_revised_contexts
)

cf6_revised_theme <- function() {
  ggplot2::theme_classic(base_size = 7, base_family = cf6_revised_font) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(colour = "black"),
      axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.75, "mm"),
      plot.title = ggplot2::element_text(size = 8.5, hjust = .5),
      plot.margin = ggplot2::margin(1, 1, 1, 1, "mm")
    )
}

cf6_revised_plot_b <- function(data) {
  colours <- c(other = "#C8C8C8", female = GONADAL_COLORS[["Ovaries"]], male = GONADAL_COLORS[["Testes"]])
  data <- data[order(match(data$larger_diet_effect, names(colours))), ]
  xlim <- max(1, max(abs(data$diet_sex_male_minus_female)) * 1.08)
  ylim <- max(-log10(cf6_revised_q), data$minus_log10_q) * 1.18
  labels <- subset(data, larger_diet_effect != "other")
  labels$plot_label <- ifelse(labels$labelled, labels$lipid_label, "")
  female_labels <- which(labels$labelled & labels$larger_diet_effect == "female")
  female_labels <- female_labels[order(labels$interaction_BH_q[female_labels])]
  female_x <- labels$diet_sex_male_minus_female[female_labels]
  female_y <- labels$minus_log10_q[female_labels]
  # Separate the three closely spaced red labels into rows on the left.
  clustered <- length(female_labels) == 3L && all(female_x > -.18 * xlim) &&
    diff(range(female_y)) < .055 * ylim && min(female_y) > .20 * ylim && max(female_y) < .80 * ylim
  rows <- if (clustered) female_labels else integer()
  fixed <- labels[rows, ]
  if (clustered) {
    # Of the two strongest, the right-hand point takes the upper label with a leader straight down; the other
    # label ends further left, so the leaders cross neither each other nor the text.
    upper <- which.max(fixed$diet_sex_male_minus_female[1:2])
    fixed$text_x <- c(ifelse(1:2 == upper, -.10, -.205), -.39) * xlim
    fixed$text_y <- fixed$minus_log10_q + c(ifelse(1:2 == upper, .20, .10), -.026) * ylim
    fixed$lead_x <- c(ifelse(1:2 == upper, -.125, -.19), -.37) * xlim
    fixed$lead_y <- fixed$text_y - c(ifelse(1:2 == upper, .035, .01), 0) * ylim
  } else if (length(female_labels) == 3L && diff(sort(female_x))[1] > .1 * xlim && max(female_x) < 0 &&
      min(female_y) > .35 * ylim && max(female_y) < .5 * ylim) {
    # One label's point lies left of the other two: it takes two lines directly above its point, the middle
    # point the row above, the right-hand point the top row with a leader past the end of the middle label.
    rows <- female_labels[order(female_x)]
    fixed <- labels[rows, ]
    fixed$lipid_label[1] <- sub("(FA", "\n(FA", fixed$lipid_label[1], fixed = TRUE)
    fixed$text_x <- c(-.235, -.055, .01) * xlim
    fixed$text_y <- fixed$minus_log10_q[c(1, 2, 2)] + c(.095, .155, .235) * ylim
    fixed$lead_x <- c(fixed$diet_sex_male_minus_female[1:2], -.016 * xlim)
    fixed$lead_y <- fixed$text_y - c(.07, .035, .035) * ylim
  } else fixed$text_x <- fixed$text_y <- fixed$lead_x <- fixed$lead_y <- numeric()
  labels$plot_label[rows] <- ""
  nudge_x <- nudge_y <- numeric(nrow(labels))
  nudge_x[female_labels] <- -.25 * xlim
  nudge_y[female_labels] <- c(.15, .07, -.05)[seq_along(female_labels)] * ylim
  ggplot2::ggplot(data, ggplot2::aes(diet_sex_male_minus_female, minus_log10_q)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey77", linewidth = .23) +
    ggplot2::geom_hline(yintercept = -log10(cf6_revised_q), linetype = "dashed", colour = "grey38", linewidth = .26) +
    ggplot2::geom_point(ggplot2::aes(colour = larger_diet_effect), shape = 16, size = .53) +
    ggplot2::annotate("text", x = -xlim * .97, y = .07, hjust = 0, vjust = 0, size = 6.5,
      size.unit = "pt", colour = colours[["female"]], family = cf6_revised_font,
      label = paste("\u2640", sum(data$larger_diet_effect == "female"))) +
    ggplot2::annotate("text", x = xlim * .97, y = .07, hjust = 1, vjust = 0, size = 6.5,
      size.unit = "pt", colour = colours[["male"]], family = cf6_revised_font,
      label = paste("\u2642", sum(data$larger_diet_effect == "male"))) +
    ggplot2::geom_segment(data = fixed, ggplot2::aes(xend = lead_x, yend = lead_y),
      colour = colours[["female"]], linewidth = .22) +
    ggplot2::geom_text(data = fixed, ggplot2::aes(text_x, text_y, label = lipid_label), hjust = 1, lineheight = .85,
      colour = colours[["female"]], size = 6.5, size.unit = "pt", family = cf6_revised_font) +
    ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = plot_label, colour = larger_diet_effect),
      size = 6.5 / ggplot2::.pt, family = cf6_revised_font, seed = 1606, nudge_x = nudge_x, nudge_y = nudge_y,
      point.size = .53, point.padding = grid::unit(.25, "mm"), box.padding = grid::unit(.45, "mm"),
      segment.size = .22, min.segment.length = 0, max.overlaps = Inf,
      force = 2, force_pull = .5, max.iter = 5000, max.time = Inf) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::coord_cartesian(xlim = c(-xlim, xlim), ylim = c(-.04 * ylim, ylim), expand = FALSE) +
    # No in-panel title (the legend names the bulk lipidome); bold-keyword two-line x title as in Figures 1-5.
    ggplot2::labs(x = "**Diet effect**<br>male \u2212 female (log2 WD/SD)",
      y = "\u2212log10(BH q)") +  # plain text: plotmath subscripts split apart in Illustrator
    cf6_revised_theme() + ggplot2::theme(axis.title.x = ggtext::element_markdown(lineheight = 1.05))
}

cf6_revised_plot_c <- function(data) {
  data$anchor_diet <- factor(data$anchor_diet, levels = c("SD", "WD"))
  data <- data[order(data$labelled), ]
  endpoints <- rbind(
    data.frame(data[c("anchor_diet", "context", "arrow_style")], x = data$x_SD, y = data$y_SD, diet = "SD"),
    data.frame(data[c("anchor_diet", "context", "arrow_style")], x = data$x_WD, y = data$y_WD, diet = "WD")
  )
  # Empty labels reserve space around the trajectory so gene names clear nearby arrows.
  fractions <- seq(0, 1, length.out = 9L)
  obstacles <- data[rep(seq_len(nrow(data)), each = length(fractions)), ]
  along <- rep(fractions, nrow(data))
  labels <- rbind(
    data.frame(obstacles[c("anchor_diet", "context")], plot_label = "",
      x = obstacles$x_start + along * (obstacles$x_end - obstacles$x_start),
      y = obstacles$y_start + along * (obstacles$y_end - obstacles$y_start)),
    data.frame(data[c("anchor_diet", "context")], plot_label = ifelse(data$labelled, data$gene, ""),
      x = data$x_end, y = data$y_end)
  )
  extent <- max(23, max(abs(c(endpoints$x, endpoints$y))) * 1.10)
  has_label <- nzchar(labels$plot_label)
  # Give clustered endpoints room near the origin, with leaders at their original coordinates.
  nudge_x <- ifelse(has_label & abs(labels$x) < .45 * extent, sign(labels$x) * .16 * extent, 0)
  y_direction <- ifelse(labels$y >= -.02 * extent, 1, -1)
  nudge_y <- ifelse(has_label & abs(labels$y) < .45 * extent, y_direction * .09 * extent, 0)
  cutpoints <- scales::breaks_width(10)
  # Hand-placed labels for the current selections (text only moves; arrows keep their coordinates).
  # Any other selection set falls back to the repelled labels below.
  placed <- utils::read.table(header = TRUE, text = "
  anchor_diet gene    text_x text_y hjust
  SD          Bmper     16.4   19.0  0.5
  SD          Cyp17a1    9.1    6.0  0.5
  SD          Tafa2    -12.0    3.5  0.5
  SD          Dpy19l3   -5.0   10.5  1
  WD          Sult1e1   -9.0   -9.0  0.5
  WD          Slc4a10    8.0    3.5  0.5
  WD          Clic5     -3.0   14.0  1
  WD          Meg3      -4.0  -20.8  1
  WD          Cyp3a11   -5.5    6.5  1
  WD          Osbpl3     4.0   -6.5  0
  ")
  shown <- data[data$labelled, ]
  manual <- nrow(shown) > 0L && setequal(paste(shown$anchor_diet, shown$gene), paste(placed$anchor_diet, placed$gene))
  if (manual) {
    placed <- placed[match(paste(shown$anchor_diet, shown$gene), paste(placed$anchor_diet, placed$gene)), ]
    placed$anchor_diet <- factor(placed$anchor_diet, levels = levels(data$anchor_diet))
    placed$context <- shown$context
    placed$x <- shown$x_end
    placed$y <- shown$y_end
    placed$lead_x <- placed$text_x + ifelse(placed$hjust == 1, .5, ifelse(placed$hjust == 0, -.5, 0))
    placed$lead_y <- placed$text_y - ifelse(placed$hjust == .5, sign(placed$text_y - placed$y) * 1.3, 0)
    labels$plot_label <- ""
  }
  ggplot2::ggplot(data) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey66", linetype = "dashed", linewidth = .22) +
    ggplot2::geom_segment(ggplot2::aes(x_start, y_start, xend = x_end, yend = y_end,
      colour = context, linetype = arrow_style, alpha = arrow_style), linewidth = .28,
      arrow = grid::arrow(length = grid::unit(.9, "mm"), type = "closed")) +
    ggplot2::geom_point(data = endpoints, ggplot2::aes(x, y, colour = context, shape = diet, alpha = arrow_style),
      fill = "white", size = .95, stroke = .32) +
    ggrepel::geom_text_repel(data = labels, ggplot2::aes(x, y, label = plot_label, colour = context),
      size = 6.5 / ggplot2::.pt, family = cf6_revised_font, fontface = "italic", seed = 1607,
      nudge_x = nudge_x, nudge_y = nudge_y,
      point.size = .7, point.padding = grid::unit(.4, "mm"), box.padding = grid::unit(.65, "mm"),
      segment.size = .22, min.segment.length = 0, max.overlaps = Inf,
      force = 2, force_pull = .5, max.iter = 5000, max.time = Inf, show.legend = FALSE) +
    {if (manual) list(
      ggplot2::geom_segment(data = placed, ggplot2::aes(x, y, xend = lead_x, yend = lead_y, colour = context),
        linewidth = .22),
      ggplot2::geom_text(data = placed, ggplot2::aes(text_x, text_y, label = gene, colour = context, hjust = hjust),
        size = 6.5, size.unit = "pt", family = cf6_revised_font, fontface = "italic", show.legend = FALSE))} +
    ggplot2::scale_colour_manual(values = cf6_revised_colours, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(solid = "solid", dashed = "22"),
      limits = c("solid", "dashed"), labels = c("q \u2264 0.05", "q > 0.05"), name = "Direct test") +
    ggplot2::scale_shape_manual(values = c(SD = 21, WD = 16), name = NULL) +
    # Selections without a direct diet x sex x zone change recede so the significant ones carry the panel.
    ggplot2::scale_alpha_manual(values = c(solid = 1, dashed = .4), guide = "none") +
    ggplot2::scale_x_continuous(breaks = cutpoints) +
    ggplot2::scale_y_continuous(breaks = cutpoints) +
    ggplot2::coord_fixed(xlim = c(-extent, extent), ylim = c(-extent, extent), expand = FALSE) +
    ggplot2::facet_wrap(~anchor_diet, nrow = 1, drop = FALSE, labeller = ggplot2::as_labeller(c(
      SD = "Selected on SD \u2192 WD", WD = "Selected on WD \u2192 SD"
    ))) +
    # Axis titles as in Figure 5A, which plots the same two statistics.
    ggplot2::labs(x = expression(bold("Female") ~ "zonation bias (t-value)"),
      y = expression(bold("Male") ~ "zonation bias (t-value)")) +
    ggplot2::guides(linetype = ggplot2::guide_legend(order = 1, override.aes = list(alpha = c(1, .4))),
      shape = ggplot2::guide_legend(order = 2)) +
    cf6_revised_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7),
      legend.position = "right", legend.key.width = grid::unit(3, "mm"), legend.title = ggplot2::element_text(size = 7),
      legend.key.height = grid::unit(2.5, "mm"), legend.spacing.x = grid::unit(.7, "mm"),
      legend.margin = ggplot2::margin(0, 0, 0, 0, "mm"), panel.spacing.x = grid::unit(2, "mm"))
}

cf6_revised_plot_d <- function(data) {
  data <- subset(data, !is.na(display_order))
  data$row_label <- sprintf("%s (%d)", data$lipid_class, data$n_lipids)
  data$row_label <- factor(data$row_label, levels = rev(unique(data$row_label[order(data$display_order)])))
  data$display_text_colour <- ifelse(data$display_shading_magnitude >= 12, "white", "#252525")
  header <- expand.grid(context = cf6_revised_contexts, display_block = sort(unique(data$display_block)))
  header$label <- c("\u2640 PC", "\u2640 PP", "\u2642 PC", "\u2642 PP")[match(header$context, cf6_revised_contexts)]
  header$colour <- unname(cf6_revised_colours[as.character(header$context)])

  ggplot2::ggplot(data, ggplot2::aes(context, row_label)) +
    ggplot2::geom_tile(ggplot2::aes(fill = display_shading_magnitude), colour = "white", linewidth = .3) +
    ggplot2::geom_text(ggplot2::aes(label = display_label, colour = display_text_colour),
      size = 6.5, size.unit = "pt", family = cf6_revised_font) +
    ggplot2::geom_text(data = header, ggplot2::aes(context, y = Inf, label = label, colour = colour),
      inherit.aes = FALSE, vjust = 1.2, size = 7, size.unit = "pt", family = cf6_revised_font) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient(low = "white", high = "black", limits = c(0, 25), breaks = seq(0, 25, 5),
      labels = c("0", "5", "10", "15", "20", "\u2265 25"), name = "|WD \u2212 SD|\n(% points)") +
    ggplot2::scale_x_discrete(limits = cf6_revised_contexts, expand = ggplot2::expansion(add = .5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(.5, 1.3))) +
    ggplot2::facet_wrap(~display_block, scales = "free_y", nrow = 1) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title.position = "top", title.hjust = 0, display = "gradient",
      barwidth = grid::unit(2.2, "mm"), barheight = grid::unit(24, "mm"))) +
    ggplot2::theme_minimal(base_size = 7, base_family = cf6_revised_font) +
    ggplot2::theme(strip.text = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(colour = "black"),
      legend.position = "right", legend.title = ggplot2::element_text(size = 6.5), panel.spacing.x = grid::unit(5, "mm"),
      plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
}

cf6_revised_wrap_lipid <- function(label, width = 12L) {
  if (nchar(label) <= width) return(label)
  breaks <- gregexpr("[;_]", label)[[1L]]
  if (!any(breaks <= width & breaks > 2)) breaks <- gregexpr(":", label)[[1L]]
  cut <- max(c(0L, breaks[breaks <= width & breaks > 2]))
  if (!cut) cut <- width
  paste0(substr(label, 1L, cut), "\n", substring(label, cut + 1L))
}

cf6_revised_plot_e <- function(data) {
  centres <- data.frame(context = c("female_PP", "male_PP", "female_PC", "male_PC"),
    x = c(3.3, 9.95, 3.3, 9.95), y = c(9.65, 9.65, 4.8, 4.8))
  genes <- subset(data, row_type == "context_representative")
  genes <- genes[match(centres$context, genes$context), ]
  centres$gene <- genes$gene
  centres$fill <- unname(cf6_revised_colours[centres$context])
  centres$text_colour <- ifelse(endsWith(centres$context, "_PP"), "#141414", "white")
  centres$has_example <- genes$n_edges > 0L

  nodes <- subset(data, row_type == "selected_edge")
  index <- match(nodes$context, centres$context)
  nodes$x0 <- centres$x[index]
  nodes$y0 <- centres$y[index] - .30
  box_width <- 2.05
  box_height <- 1.15
  nodes$x <- nodes$x0 + c(-1, 0, 1, -1, 0, 1)[nodes$display_slot] * (box_width + .10)
  nodes$y <- centres$y[index] - 2 - c(0, 0, 0, 1, 1, 1)[nodes$display_slot] * (box_height + .10)
  nodes$fill <- centres$fill[index]
  nodes$text_colour <- centres$text_colour[index]
  nodes$edge_colour <- ifelse(nodes$plot_direction == "gained", "black", "#B3B3B3")
  nodes$label <- if (nrow(nodes)) paste(
    vapply(nodes$lipid_label, cf6_revised_wrap_lipid, character(1L)), nodes$display_r, sep = "\n"
  ) else character()
  nodes <- nodes[order(nodes$plot_direction == "gained"), ]

  has_example <- subset(centres, has_example)
  angles <- seq(0, 2 * pi, length.out = 65L)
  ellipses <- has_example[rep(seq_len(nrow(has_example)), each = length(angles)), ]
  ellipses$x <- ellipses$x + 1.05 * cos(rep(angles, nrow(has_example)))
  ellipses$y <- ellipses$y + .36 * sin(rep(angles, nrow(has_example)))
  key <- data.frame(x = c(.30, 4.30), xend = c(1.10, 5.10), y = .49,
    colour = c("black", "#B3B3B3"), label = c("|r| higher on WD", "|r| lower on WD"))

  ggplot2::ggplot() +
    ggplot2::geom_segment(data = nodes, ggplot2::aes(x0, y0, xend = x, yend = y + box_height / 2,
      colour = edge_colour), linewidth = .25) +
    ggplot2::geom_tile(data = nodes, ggplot2::aes(x, y, fill = fill),
      width = box_width, height = box_height, colour = "grey15", linewidth = .15) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x, y, label = label, colour = text_colour),
      size = 7, size.unit = "pt", lineheight = .92, family = cf6_revised_font) +
    ggplot2::geom_polygon(data = ellipses, ggplot2::aes(x, y, group = context, fill = fill),
      colour = "grey15", linewidth = .15) +
    ggplot2::geom_text(data = has_example, ggplot2::aes(x, y, label = gene, colour = text_colour),
      size = 8.5, size.unit = "pt", fontface = "italic", family = cf6_revised_font) +
    ggplot2::geom_text(data = subset(centres, !has_example), ggplot2::aes(x, y - 2),
      label = "No eligible example", size = 7, size.unit = "pt", family = cf6_revised_font) +
    ggplot2::geom_segment(data = key, ggplot2::aes(x, y, xend = xend, yend = y, colour = colour), linewidth = .25) +
    ggplot2::geom_text(data = key, ggplot2::aes(xend + .15, y, label = label),
      hjust = 0, size = 7, size.unit = "pt", family = cf6_revised_font) +
    ggplot2::annotate("text", x = 13.08, y = .49, label = "Pearson r on SD \u2192 WD", hjust = 1,
      size = 7, size.unit = "pt", family = cf6_revised_font) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_colour_identity() +
    ggplot2::coord_fixed(xlim = c(0, 13.25), ylim = c(0, 10.30), expand = FALSE) +
    ggplot2::theme_void(base_family = cf6_revised_font)
}
