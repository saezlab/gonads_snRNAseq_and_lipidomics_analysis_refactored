# Shared plotting, validation and graphics devices for manuscript panels.
manuscript_panel_font <- "Arial"

manuscript_panel_pdf <- function(filename, width, height, bg) {
  if (capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height,
                      bg = bg, family = manuscript_panel_font)
  } else {
    grDevices::cairo_pdf(filename, width = width, height = height, bg = bg, family = manuscript_panel_font)
  }
}

manuscript_panel_graphics <- function(plot, stem, width, height) {
  devices <- list(pdf = manuscript_panel_pdf, svg = svglite::svglite, png = ragg::agg_png)
  files <- paste0(stem, ".", names(devices))
  for (index in seq_along(devices)) {
    ggplot2::ggsave(files[index], plot, width = width, height = height,
      units = "mm", device = devices[[index]], dpi = 300, bg = "white")
  }
  invisible(files)
}

msp_theme <- function(size = 8) {
  ggplot2::theme_classic(base_size = size, base_family = manuscript_panel_font) +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"),
      axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      legend.key.size = grid::unit(3, "mm"), plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"))
}

# First-submission axis titles put the defining word in bold ("**Zonation** bias (logFC)"). With
# second_line = TRUE the plain part goes on its own line, as in the original Figure 1C and 2D; that form is
# ggtext markdown (plotmath atop() leaves a wide gap between lines), so the plot must also add
# msp_markdown_titles() for that axis. The one-line form is plotmath and needs nothing extra.
msp_axis_title <- function(bold, rest, second_line = FALSE) {
  if (second_line) paste0("**", bold, "**<br>", rest) else bquote(bold(.(bold)) ~ .(rest))
}

msp_markdown_titles <- function(axes = c("x", "y")) {
  elements <- list(x = ggtext::element_markdown(lineheight = 1.05),
    y = ggtext::element_markdown(lineheight = 1.05, angle = 90))
  do.call(ggplot2::theme, stats::setNames(elements[axes], paste0("axis.title.", axes)))
}

# P values as in the first-submission panels: italic p, two significant figures, and
# "1.1 × 10^-6" rather than "1.1e-06" below 0.001. Returns plotmath; draw with parse = TRUE.
msp_p_plotmath <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return('""')
    if (x >= .001) return(sprintf('italic(p) == "%s"', format(signif(x, 2), scientific = FALSE)))
    e <- floor(log10(x)); m <- signif(x / 10^e, 2)
    if (m >= 10) { m <- m / 10; e <- e + 1 }
    sprintf('italic(p) == "%s" %%*%% 10^%d', format(m, nsmall = 1), e)
  }, "")
}

# Facet strips as plain centred text, without the theme_classic box.
msp_plain_strips <- function(size = 7) {
  ggplot2::theme(strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = size, colour = "black", margin = ggplot2::margin(0, 0, 1, 0, "mm")))
}

msp_require <- function(data, columns, key = NULL) {
  stopifnot(all(columns %in% names(data)), nrow(data) > 0)
  if (length(key)) stopifnot(all(key %in% names(data)), !anyNA(data[key]), !anyDuplicated(data[key]))
  invisible(data)
}

msp_panel <- function(plot, data, width, height) {
  if (is.data.frame(data)) data <- list(points = data)
  list(plot = plot, data = data, width = width, height = height)
}

msp_labels <- function(data, mapping, size = 6.5, colour = NULL, italic = FALSE) {
  args <- list(data = data, mapping = mapping, family = manuscript_panel_font, size = size / ggplot2::.pt,
    fontface = if (italic) "italic" else "plain", seed = 706, max.overlaps = Inf, max.iter = 6000L,
    max.time = Inf, box.padding = .18, point.padding = .13, segment.size = .20, min.segment.length = 0,
    show.legend = FALSE)
  if (!is.null(colour)) args$colour <- colour
  do.call(ggrepel::geom_text_repel, args)
}

msp_ellipse <- function(nodes, x_radius, y_radius) {
  theta <- seq(0, 2 * pi, length.out = 65L)
  corners <- nodes[rep(seq_len(nrow(nodes)), each = length(theta)), , drop = FALSE]
  corners$x <- corners$x + x_radius * rep(cos(theta), nrow(nodes))
  corners$y <- corners$y + y_radius * rep(sin(theta), nrow(nodes))
  corners
}
