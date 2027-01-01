# The two Cyp2c38 checks. The transcript in vitro (Figure S9D, Figure 3D until 1 January 2027) lies on its side (James,
# 30 December 2026: "rotate them 90 degrees to the right"); the protein in vivo (Figure 3E) is upright. assay_flat_box() redraws a panel that
# assay_scaled_box() has built, from the same points, tests and undetected animals; nothing is
# recomputed here, and the statistics drawn as stars are the ones the panel was built with.
assay_flat_box <- function(panel, colours, axis_title, width, height,
                           left_mm = 7, heading,
                           rows = NULL, x_limits = c(0, 1.05), x_breaks = c(0, .5, 1), x_labelled = c(0, 1), names = FALSE) {
  points <- panel$data$points
  tests <- panel$data$tests
  below <- panel$data$below_limit_of_detection
  stopifnot("A flat box panel compares two groups" = nlevels(points$group) == 2L)
  lower <- levels(points$group)[2L]
  # Stars beside the lower group, past its highest value (James, 30 December 2026); the exact p values are
  # in the legend. * p < 0.05, ** p < 0.01, *** p < 0.001.
  stopifnot("A flat box comparison is not significant" = all(tests$p_value < .05))
  tests$text <- ifelse(tests$p_value < .001, "***", ifelse(tests$p_value < .01, "**", "*"))
  reach <- tapply(points$scaled[points$group == lower], points$facet[points$group == lower], max)
  span <- diff(x_limits) / 1.05
  tests$at <- as.numeric(reach[as.character(tests$facet)]) + .06 * span
  flip <- function(x) factor(as.character(x), rev(levels(points$group)))
  points$row <- flip(points$group)
  plot <- ggplot2::ggplot(points, ggplot2::aes(scaled, row, fill = facet)) +
    ggplot2::geom_boxplot(orientation = "y", width = .62, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = .08, seed = 1L), shape = 16, size = 1) +
    # Turned with the boxes, so the stars run across the row.
    ggplot2::geom_text(data = tests, ggplot2::aes(x = at, y = 1, label = text), inherit.aes = FALSE, hjust = .5,
      vjust = .35, angle = -90, size = 7, size.unit = "pt", family = manuscript_panel_font) +
    ggplot2::facet_wrap(ggplot2::vars(facet), ncol = 1) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = x_breaks, labels = msp_sparse_labels(x_labelled)) +
    ggplot2::coord_cartesian(xlim = x_limits, clip = "off") +
    ggplot2::labs(x = axis_title, y = NULL) + msp_theme() + msp_markdown_titles("x") +
    ggplot2::theme(strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(1.5, "mm"))
  if (!is.null(below) && nrow(below)) {
    below$row <- flip(below$group)
    below$at <- as.integer(below$row) + (seq_len(nrow(below)) - (nrow(below) + 1) / 2) * .22
    plot <- plot + ggplot2::geom_point(data = below, ggplot2::aes(scaled, at), inherit.aes = FALSE, shape = 21,
      fill = "white", colour = "black", size = 1, stroke = .2)
  }
  if (names) {   # the name of each block, left of it
    plot <- plot + lapply(levels(points$facet), function(name) {
      drawn <- ggplot2::annotation_custom(grid::textGrob(name, grid::unit(-25, "bigpts"), grid::unit(.5, "npc"), hjust = 1,
        gp = grid::gpar(col = colours[[name]], fontsize = 7, fontfamily = manuscript_panel_font)))
      drawn$data <- data.frame(facet = factor(name, levels(points$facet)))
      drawn
    })
  }
  if (!is.null(rows)) plot <- plot + ggplot2::scale_y_discrete(labels = rows) +
    ggplot2::theme(axis.text.y = ggtext::element_markdown())
  plot <- plot + ggplot2::theme(plot.margin = ggplot2::margin(2 + 12 / 72 * 25.4, 4.1, 2, left_mm, "mm"))
  # The setting, above the first block only; the page is 12 pt taller than the plot needs for it.
  title <- ggplot2::annotation_custom(grid::textGrob(heading, grid::unit(.5, "npc"),
    grid::unit(1, "npc") + grid::unit(9, "bigpts"), gp = grid::gpar(col = "black", fontsize = 7, fontface = "bold",
      fontfamily = manuscript_panel_font)))
  title$data <- data.frame(facet = factor(levels(points$facet)[1L], levels(points$facet)))
  plot <- plot + title
  msp_panel(plot, panel$data, width, height)
}

# Figure S9D: the Cyp2c38 transcript in control and knockdown wells.
assay_knockdown_flat <- function(panel) {
  red <- get_color_palette("gonadal")[["Ovaries"]]
  assay_flat_box(panel, c(Cyp2c38 = red),
    sprintf("<span style='color:%s'>***Cyp2c38***</span> expression<br>(max-normalized)", red),
    msp_page_mm(106.5), msp_page_mm(88), heading = "IN VITRO",
    rows = c(Ctrl = "siCtrl", KD = "siCyp2c38"), left_mm = .984)
}

# Figure 3E: CYP2C38 protein in the livers of the heterozygous knockout, females left and males right, upright since
# 1 January 2027. The points, the tests and the animals below detection are those of assay_ko_proteomics_panel();
# exact p values stand over a bracket (James: "add pvalues above each comparison, not stars").
assay_protein_upright <- function(panel) {
  points <- panel$data$points
  tests <- panel$data$tests
  below <- panel$data$below_limit_of_detection
  gonadal <- get_color_palette("gonadal")
  colours <- c(Female = gonadal[["Ovaries"]], Male = gonadal[["Testes"]])
  stopifnot("A comparison of Figure 3E is not significant" = all(tests$p_value < .05), nlevels(points$group) == 2L,
    setequal(as.character(tests$facet), names(colours)))
  sex <- as.character(tests$facet)
  # Each bracket stands over the highest point of its own sex; the male one higher, clear of the end of the female p value.
  tests$at <- as.numeric(tapply(points$scaled, points$facet, max)[sex]) + c(Female = .07, Male = .13)[sex]
  below$at <- as.integer(factor(as.character(below$group), levels(points$group))) +
    (seq_len(nrow(below)) - (nrow(below) + 1) / 2) * .22
  brackets <- lapply(seq_len(nrow(tests)), function(i) {
    bracket <- msp_box_bracket(tests$facet[i], msp_p_markdown(tests$p_value[i]), y = tests$at[i], drop = .03, markdown = TRUE)
    if (sex[i] == "Female") bracket[[2L]]$data$x <- 1.84   # the label is wider than its half: kept clear of the y axis line
    bracket
  })
  plot <- ggplot2::ggplot(points, ggplot2::aes(group, scaled, fill = facet)) +
    ggplot2::geom_boxplot(width = .62, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .08, height = 0, seed = 1L), shape = 16, size = 1) +
    brackets +
    ggplot2::geom_point(data = below, ggplot2::aes(at, scaled), inherit.aes = FALSE, shape = 21, fill = "white",
      colour = "black", size = 1, stroke = .2) +
    msp_box_format(colours, sex_symbols = TRUE) +
    ggplot2::scale_y_continuous(breaks = c(0, .5, 1), labels = msp_sparse_labels(c(0, 1))) +
    ggplot2::coord_cartesian(ylim = c(0, 1.16), clip = "off") +
    ggplot2::labs(x = NULL, y = "**CYP2C38** protein<br>(max-normalized)") + msp_theme() +
    msp_box_format(colours, sex_symbols = FALSE)[[4]] + msp_markdown_titles("y") +
    # Without this the background of the male half covers the end of the female p value.
    ggplot2::theme(panel.background = ggplot2::element_blank())
  msp_panel(plot, panel$data, msp_page_mm(117), msp_page_mm(160))
}
