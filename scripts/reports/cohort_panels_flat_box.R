# Figures 4D and 4E lie on their side (James, 30 December 2026: "rotate them 90 degrees to the
# right"), so the two checks stack inside the height of the scatters beside them; Figure 4I
# (cohort_panels_lipid_loading.R) is drawn in the same format. assay_flat_box() redraws a panel that
# assay_scaled_box() has built, from the same points, tests and undetected animals; nothing is
# recomputed here, and the statistics drawn as stars are the ones the panel was built with.
assay_flat_box <- function(panel, colours, axis_title, width, height, symbols = FALSE,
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
      vjust = .35, angle = -90, size = 9, size.unit = "pt", family = manuscript_panel_font) +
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
  if (symbols) {
    plot <- plot + lapply(levels(points$facet), function(sex) {
      drawn <- msp_sex_symbol(tolower(sex),
        # Right-aligned: the male arrow reaches 1.1 mm further right of its ring than the female ring does.
        grid::unit(-25, "bigpts") + grid::unit(if (sex == "Female") 1.1 else 0, "mm"), grid::unit(.5, "npc"), colours[[sex]])
      drawn$data <- data.frame(facet = factor(sex, levels(points$facet)))
      drawn
    })
  }
  if (names) {   # the name of each block, where the sex symbol stands in the protein panel
    plot <- plot + lapply(levels(points$facet), function(name) {
      drawn <- ggplot2::annotation_custom(grid::textGrob(name, grid::unit(-25, "bigpts"), grid::unit(.5, "npc"), hjust = 1,
        gp = grid::gpar(col = colours[[name]], fontsize = 7, fontfamily = manuscript_panel_font)))
      drawn$data <- data.frame(facet = factor(name, levels(points$facet)))
      drawn
    })
  }
  if (!is.null(rows)) plot <- plot + ggplot2::scale_y_discrete(labels = rows) +
    ggplot2::theme(axis.text.y = ggtext::element_markdown())
  # left_mm puts the x axes of the two stacked panels on one line, whatever their row labels.
  plot <- plot + ggplot2::theme(plot.margin = ggplot2::margin(2 + 12 / 72 * 25.4, 4.1, 2, left_mm, "mm"))
  # The setting, above the first block only; the page is 12 pt taller than the plot needs for it.
  title <- ggplot2::annotation_custom(grid::textGrob(heading, grid::unit(.5, "npc"),
    grid::unit(1, "npc") + grid::unit(9, "bigpts"), gp = grid::gpar(col = "black", fontsize = 8, fontface = "bold",
      fontfamily = manuscript_panel_font)))
  title$data <- data.frame(facet = factor(levels(points$facet)[1L], levels(points$facet)))
  plot <- plot + title
  msp_panel(plot, panel$data, width, height)
}

# Figure 4D: the Cyp2c38 transcript in control and knockdown wells. left_mm puts its x axis under the
# x axis of Figure 4E, which stands below it on a page of the same width.
assay_knockdown_flat <- function(panel) {
  red <- get_color_palette("gonadal")[["Ovaries"]]
  assay_flat_box(panel, c(Cyp2c38 = red),
    sprintf("<span style='color:%s'>***Cyp2c38***</span> expression<br>(max-normalised)", red),
    msp_page_mm(106.5), msp_page_mm(88), heading = "IN VITRO",
    rows = c(Ctrl = "siCtrl", KD = "siCyp2c38"), left_mm = .984)
}

# Figure 4E: CYP2C38 protein in the livers of the heterozygous knockout, females above males.
assay_protein_flat <- function(panel) {
  gonadal <- get_color_palette("gonadal")
  assay_flat_box(panel, c(Female = gonadal[["Ovaries"]], Male = gonadal[["Testes"]]),
    "**CYP2C38** protein<br>(max-normalised)", msp_page_mm(106.5), msp_page_mm(124),
    heading = "IN VIVO", left_mm = 8.94, symbols = TRUE)
}
