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

# Panels are exported as PDF only. Figure 5D was also written as SVG until 21 December 2026, when James
# asked for that to stop; the list is kept (empty) for any future SVG panel. Keep it in step with SVG_PANELS
# in scripts/maintenance/repository_paths.py.
manuscript_svg_panels <- character(0)

# R devices write each line of a label as its own text object. Join consecutive lines that share a position and
# style into one <text> with a <tspan> per line, so that Illustrator opens each label as one object.
manuscript_panel_merge_svg_labels <- function(file) {
  svg <- readLines(file, encoding = "UTF-8", warn = FALSE)
  svg <- gsub(" textLength='[^']*' lengthAdjust='[^']*'", "", svg)
  pattern <- "^<text x='([^']*)' y='([^']*)'([^>]*)>(.*)</text>$"
  is_text <- grepl(pattern, svg)
  part <- function(i) ifelse(is_text, sub(pattern, paste0("\\", i), svg), NA)
  x <- part(1L); y <- suppressWarnings(as.numeric(part(2L))); style <- part(3L); label <- part(4L)
  size <- suppressWarnings(as.numeric(sub(".*font-size: ([0-9.]+)px.*", "\\1", style)))
  n <- length(svg)
  step <- c(NA, diff(y))
  joined <- c(FALSE, is_text[-1L] & is_text[-n]) & x == c(NA, x[-n]) & style == c(NA, style[-n]) &
    step > 0 & step < 1.6 * size
  joined[is.na(joined)] <- FALSE
  for (group in split(seq_len(n), cumsum(!joined))) {
    if (length(group) < 2L) next
    spans <- sprintf("<tspan x='%s' y='%s'>%s</tspan>", x[group], part(2L)[group], label[group])
    svg[group[1L]] <- sprintf("<text x='%s' y='%s'%s>%s</text>", x[group[1L]], part(2L)[group[1L]],
      style[group[1L]], paste(spans, collapse = ""))
  }
  writeLines(svg[!joined], file, useBytes = TRUE)
}

# Dashed reference lines (thresholds, zero lines, identity lines drawn with geom_hline, geom_vline or geom_abline)
# go on top of the data so that dense points do not hide them (James, 18 December 2026). Solid lines and dashed
# lines that encode data (segments, paths, network edges) keep their place. Applied to every subplot of a
# patchwork. Called by manuscript_panel_graphics(); producers with their own save call it directly.
msp_reference_lines_on_top <- function(plot, type_rules = TRUE) {
  # The paper-wide type and axis rules ride along, so every producer that calls this gets them.
  if (type_rules && exists("msp_type_rules", mode = "function")) plot <- msp_type_rules(plot)
  if (inherits(plot, "patchwork") && length(plot$patches$plots)) {
    plot$patches$plots <- lapply(plot$patches$plots, msp_reference_lines_on_top, type_rules = FALSE)
  }
  if (!ggplot2::is_ggplot(plot) || !length(plot$layers)) return(plot)
  dashed <- function(layer) {
    lt <- layer$aes_params$linetype
    !is.null(lt) && !identical(as.character(lt), "solid") && !identical(as.character(lt), "1") &&
      !identical(as.character(lt), "blank") && !identical(as.character(lt), "0")
  }
  # Confidence bands (geom_smooth with its band, geom_ribbon) go just above the last point layer so that dense
  # points do not hide them (James, 18 December 2026); labels and segments drawn after the points stay on top.
  band <- vapply(plot$layers, function(layer)
    inherits(layer$geom, "GeomRibbon") || (inherits(layer$stat, "StatSmooth") && !isFALSE(layer$stat_params$se)),
    logical(1))
  points <- which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomPoint"), logical(1)))
  if (any(band) && length(points)) {
    last <- max(points)
    order <- seq_along(plot$layers)
    moved <- which(band & order < last)
    if (length(moved)) {
      kept <- setdiff(order, moved)
      plot$layers <- plot$layers[append(kept, moved, after = which(kept == last))]
    }
  }
  reference <- vapply(plot$layers, function(layer)
    inherits(layer$geom, c("GeomHline", "GeomVline", "GeomAbline")) && dashed(layer), logical(1))
  if (any(reference)) plot$layers <- c(plot$layers[!reference], plot$layers[reference])
  plot
}

# Paper-wide type and axis rules (James, 21 December 2026, "all plots"): every text element 7-9 pt at the
# printed size, and axis lines and ticks 0.2 pt. Panels are placed at 100% in Illustrator, so the panel's own
# point sizes are the printed ones. Applied at save time to every ggplot (and every subplot of a patchwork), so
# each producer's own theme choices stay as they are inside these bounds:
#   - theme text: every element that resolves to text is clamped into [7, 9] pt;
#   - text layers (geom_text, geom_label, annotate("text"), ggrepel, ggtext): their fixed size is clamped
#     into [7, 9] pt, in the layer's own size unit;
#   - axis lines and ticks that are drawn become 0.2 pt; blank ones stay blank.
# Text drawn by grobs outside ggplot (annotation_custom) is not reached; the font audit catches it.
MSP_TEXT_PT <- c(7, 9)
MSP_AXIS_PT <- 0.2
msp_pt_to_linewidth <- function(pt) pt / (ggplot2::.pt * 72.27 / 96)

msp_type_rules <- function(plot) {
  if (inherits(plot, "patchwork") && length(plot$patches$plots)) {
    plot$patches$plots <- lapply(plot$patches$plots, msp_type_rules)
  }
  if (!ggplot2::is_ggplot(plot)) return(plot)
  clamp <- function(v) pmin(pmax(v, MSP_TEXT_PT[1L]), MSP_TEXT_PT[2L])
  th <- ggplot2:::plot_theme(plot)
  elements <- list()
  for (name in names(th)) {
    el <- tryCatch(ggplot2::calc_element(name, th), error = function(e) NULL)
    if (inherits(el, "element_text") && is.numeric(el$size) && length(el$size) == 1L) {
      if (el$size < MSP_TEXT_PT[1L] - 1e-9 || el$size > MSP_TEXT_PT[2L] + 1e-9) {
        el$size <- clamp(el$size)
        elements[[name]] <- el
      }
    } else if (inherits(el, "element_line") && grepl("^axis\\.(line|ticks)\\.[xy]\\.", name)) {
      el$linewidth <- msp_pt_to_linewidth(MSP_AXIS_PT)
      elements[[name]] <- el
    }
  }
  if (length(elements)) plot <- plot + do.call(ggplot2::theme, elements)
  text_geoms <- c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel", "GeomRichText", "GeomTextBox")
  plot$layers <- lapply(plot$layers, function(layer) {
    if (!inherits(layer$geom, text_geoms)) return(layer)
    unit_pt <- identical(layer$geom_params$size.unit, "pt")
    to_pt <- if (unit_pt) 1 else ggplot2::.pt
    size <- layer$aes_params$size
    if (is.null(size)) {
      if ("size" %in% names(layer$mapping)) return(layer)  # mapped sizes are left to the producer
      size <- layer$geom$default_aes$size
      if (!is.numeric(size)) return(layer)
      to_pt <- ggplot2::.pt
      unit_pt <- FALSE
    }
    layer$aes_params$size <- clamp(size * to_pt) / to_pt
    layer
  })
  plot
}

manuscript_panel_graphics <- function(plot, stem, width, height) {
  plot <- msp_reference_lines_on_top(plot)
  devices <- list(pdf = manuscript_panel_pdf)
  if (basename(stem) %in% manuscript_svg_panels) devices$svg <- svglite::svglite
  files <- paste0(stem, ".", names(devices))
  for (index in seq_along(devices)) {
    ggplot2::ggsave(files[index], plot, width = width, height = height,
      units = "mm", device = devices[[index]], bg = "white")
  }
  if ("svg" %in% names(devices)) manuscript_panel_merge_svg_labels(paste0(stem, ".svg"))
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

# Gene name as the coloured, bold-italic keyword of a first-submission axis title ("Cyp2d9 in vitro
# knockdown effect"). ggtext markdown; the plot also needs msp_markdown_titles().
msp_gene_markdown <- function(gene, colour) sprintf("<span style='color:%s'>***%s***</span>", colour, gene)

# First-submission axes label only the ends and zero and leave the ticks between them unlabelled.
# Use as labels = msp_sparse_labels(c(-10, 0, 10)) with breaks that include the unlabelled ticks.
msp_sparse_labels <- function(labelled) {
  function(x) ifelse(vapply(x, function(v) any(abs(v - labelled) < 1e-9), TRUE), sub("^-", "\u2212", format(x, trim = TRUE, drop0trailing = TRUE)), "")
}

# First-submission corner labels for a sex-by-zonation scatter: the pericentral and periportal ends of the
# x axis named in each corner, coloured by the sex the half belongs to (ovaries above, testes below).
msp_zone_corner_labels <- function(size = 7) {
  corners <- data.frame(label = c("PC", "PP", "PC", "PP"), x = c(-Inf, Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
    hjust = c(-.45, 1.45, -.45, 1.45), vjust = c(1.5, 1.5, -.7, -.7),
    colour = unname(GONADAL_COLORS[c("Ovaries", "Ovaries", "Testes", "Testes")]))
  ggplot2::geom_text(data = corners, ggplot2::aes(x, y, label = label), inherit.aes = FALSE,
    colour = corners$colour, hjust = corners$hjust, vjust = corners$vjust, size = size, size.unit = "pt",
    family = manuscript_panel_font)
}

# Labels at fixed positions, each joined to its point by a straight leader line. placement needs the key
# column, label_x, label_y and hjust (0 = text starts at label_x, 1 = text ends there). The line starts beside
# the text, or at lead_x, lead_y where those are given.
msp_placed_labels <- function(points, placement, key, x, y, colour, gap, size = 7, face = "plain") {
  d <- merge(points, placement, by = key)
  stopifnot(nrow(d) == nrow(placement))
  colours <- if (length(colour) == 1L) rep(colour, nrow(d)) else unname(colour[as.character(d$category)])
  faces <- if ("face" %in% names(d)) d$face else rep(face, nrow(d))
  beside <- if ("lead_x" %in% names(d)) is.na(d$lead_x) else rep(TRUE, nrow(d))
  leaders <- data.frame(x = d$label_x + ifelse(d$hjust == 1, gap, -gap), y = d$label_y, xend = d[[x]], yend = d[[y]])
  if (any(!beside)) leaders[!beside, c("x", "y")] <- d[!beside, c("lead_x", "lead_y")]
  list(
    ggplot2::geom_segment(data = leaders, ggplot2::aes(x, y, xend = xend, yend = yend), inherit.aes = FALSE,
      colour = colours, linewidth = .2),
    ggplot2::annotate("text", x = d$label_x, y = d$label_y, label = d[[key]], hjust = d$hjust, colour = colours,
      fontface = faces, family = manuscript_panel_font, size = size, size.unit = "pt"))
}

# Female or male symbol drawn as a circle and strokes, centred at x, y (grid units of the panel). Cairo PDFs
# rotate a lone symbol character on some panels, so it is not set as text.
msp_sex_symbol <- function(sex, x, y, colour, size = 1.1) {
  mm <- function(v) grid::unit(v * size, "mm")
  strokes <- if (sex == "female") list(x0 = c(0, -.8), y0 = c(-1, -1.9), x1 = c(0, .8), y1 = c(-2.9, -1.9)) else
    list(x0 = c(.71, 2, 2), y0 = c(.71, 2, 2), x1 = c(2, .9, 2), y1 = c(2, 2, .9))
  gp <- grid::gpar(col = colour, fill = NA, lwd = .8)
  ggplot2::annotation_custom(grid::grobTree(grid::circleGrob(x, y, mm(1), gp = gp),
    grid::segmentsGrob(x + mm(strokes$x0), y + mm(strokes$y0), x + mm(strokes$x1), y + mm(strokes$y1), gp = gp)))
}

# Rectangles with rounded corners (first-submission network boxes), as polygon vertices in data units.
msp_round_box <- function(nodes, width, height, radius) {
  theta <- c(seq(0, pi / 2, length.out = 9L), seq(pi / 2, pi, length.out = 9L),
    seq(pi, 3 * pi / 2, length.out = 9L), seq(3 * pi / 2, 2 * pi, length.out = 9L))
  cx <- rep(c(1, -1, -1, 1), each = 9L) * (width / 2 - radius)
  cy <- rep(c(1, 1, -1, -1), each = 9L) * (height / 2 - radius)
  corners <- nodes[rep(seq_len(nrow(nodes)), each = length(theta)), , drop = FALSE]
  corners$box <- rep(seq_len(nrow(nodes)), each = length(theta))
  corners$x <- corners$x + rep(cx + radius * cos(theta), nrow(nodes))
  corners$y <- corners$y + rep(cy + radius * sin(theta), nrow(nodes))
  corners
}

# First-submission box format: group name in colour below the x axis, 0 and 1 the only labelled ticks, thin
# medians, a bracket with drops and an italic p.
msp_box_format <- function(colours, italic = FALSE) {
  mark <- if (italic) "***" else "**"
  strips <- stats::setNames(sprintf("<span style='color:%s'>%s%s%s</span>", colours, mark, names(colours), mark), names(colours))
  list(ggplot2::facet_wrap(ggplot2::vars(facet), nrow = 1, strip.position = "bottom", labeller = ggplot2::as_labeller(strips)),
    ggplot2::scale_fill_manual(values = colours, guide = "none"),
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.placement = "outside",
      strip.text = ggtext::element_markdown(size = 8, margin = ggplot2::margin(.5, 0, 0, 0, "mm")),
      panel.spacing.x = grid::unit(1.5, "mm")))
}

msp_box_bracket <- function(facet, p_label, y, drop, size = 7) {
  path <- data.frame(facet = rep(facet, each = 4L), x = rep(c(1, 1, 2, 2), length(facet)), y = rep(y + c(-drop, 0, 0, -drop), length(facet)))
  list(ggplot2::geom_path(data = path, ggplot2::aes(x, y, group = facet), inherit.aes = FALSE, linewidth = .2),
    ggplot2::geom_text(data = data.frame(facet = facet, x = 1.5, y = y, label = p_label), ggplot2::aes(x, y, label = label), parse = TRUE,
      inherit.aes = FALSE, family = manuscript_panel_font, size = size, size.unit = "pt", vjust = -.35))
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
msp_plain_strips <- function(size = 7, face = "plain") {
  ggplot2::theme(strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = size, face = face, colour = "black", margin = ggplot2::margin(0, 0, 1, 0, "mm")))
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
