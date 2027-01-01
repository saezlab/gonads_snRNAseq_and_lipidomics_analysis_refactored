# Shared plotting, validation and graphics devices for manuscript panels.
manuscript_panel_font <- "Arial"

# Files of a manuscript panel are named by its label; a panel that is in no figure keeps its descriptive name.
# A panel that left the main figures keeps the label it had, as old_2C, and its file is old_Figure2C
# (results/figure_panels/orphaned_panels/); its entry in the index is under orphaned_panels.
manuscript_panel_stem <- function(panel) {
  sub("^((?:old_)?)(S?[0-9]+[A-Z](?:_[a-z]+)?)$", "\\1Figure\\2", panel, perl = TRUE)
}
manuscript_panel_reference <- function(panel) sub("^((?:old_)?)", "\\1Fig", panel, perl = TRUE)
manuscript_panel_entries <- function(index) {
  entries <- c(index$entries, index$orphaned_panels)
  stats::setNames(rep(entries, lengths(lapply(entries, `[[`, "refs"))),
    unlist(lapply(entries, `[[`, "refs"), use.names = FALSE))
}

manuscript_panel_pdf <- function(filename, width, height, bg) {
  if (capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height,
                      bg = bg, family = manuscript_panel_font)
  } else {
    grDevices::cairo_pdf(filename, width = width, height = height, bg = bg, family = manuscript_panel_font)
  }
}

# Panels are exported as PDF only; the list is kept (empty) for any future SVG panel. Keep it in step with
# SVG_PANELS in scripts/maintenance/repository_paths.py.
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

# A panel that must keep its dashed reference line under the data, against the rule below. These
# are Figure 1D, whose zero line separates the two gonadal sexes, and the knockdown scatters 3F, 3G, 5F,
# S9C and S9E: the line is drawn under the cloud, so the species nearest zero stay visible.
# Mark the finished plot with this and msp_reference_lines_on_top() leaves the line where it is;
# the type and axis rules, and the band rule, still apply. Remove the call to put 1D back under the
# paper-wide rule - it changes 466 of the panel's 644,000 pixels, all in the zero line.
msp_reference_lines_under <- function(plot) {
  attr(plot, "msp_reference_lines") <- "under"
  plot
}

# Dashed reference lines (thresholds, zero lines, identity lines drawn with geom_hline, geom_vline or geom_abline)
# go on top of the data so that dense points do not hide them. Solid lines and dashed
# lines that encode data (segments, paths, network edges) keep their place. Applied to every subplot of a
# patchwork. Called by manuscript_panel_graphics(); producers with their own save call it directly.
msp_reference_lines_on_top <- function(plot, type_rules = TRUE) {
  # Read the marker before the type rules, which rebuild the plot and drop its attributes.
  under <- identical(attr(plot, "msp_reference_lines"), "under")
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
  # points do not hide them; labels and segments drawn after the points stay on top.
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
  if (any(reference) && !under) plot$layers <- c(plot$layers[!reference], plot$layers[reference])
  plot
}

# Paper-wide type and axis rules: every text element 7-9 pt at the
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

# The neutral emphasis colour for the enzyme this paper follows, Cers6, wherever a panel marks it apart from
# the colour scheme it is drawn in rather than inside it. Figure S17F drew that marker in black until
# 28 December 2026, when James asked for a dark grey instead; it is named here rather than written into one
# script because Cers6 is marked out in old Figure 2E and in the knockdown read-outs too, and the three must not
# drift apart. It is deliberately not one of the gonadal or zonation colours, and not black: a panel that
# needs "this is the gene the figure is about" and nothing else uses this.
MSP_LEAD_ENZYME_GREY <- "grey25"
msp_pt_to_linewidth <- function(pt) pt / (ggplot2::.pt * 72.27 / 96)

# Points of stroke per ggplot2 linewidth unit, exactly: ggplot2 passes lwd = linewidth * .pt and R's
# lwd unit is 1/96 inch, so one linewidth unit draws .pt * 72/96 = 2.1340 pt. Use msp_linewidth()
# wherever a data line has to carry an exact printed weight - Figure 1C's trendline is set to the
# axis weight this way, and at 200 dpi the difference from msp_pt_to_linewidth() above is visible
# along a diagonal. msp_pt_to_linewidth() divides by .pt * 72.27/96 instead, so an axis asked for
# 0.2 pt is drawn at 0.1993 pt; that is 0.4% thin, invisible at print size, and every panel in
# results/figure_panels/ was rendered with it, so it is left exactly as it is.
msp_linewidth <- function(pt) pt / (ggplot2::.pt * 72 / 96)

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

# bg: page background, white unless the panel says otherwise. Pages from msp_page() are transparent, because they
# reach over a panel letter or the empty margin of a neighbouring panel.
manuscript_panel_graphics <- function(plot, stem, width, height, bg = "white") {
  if (is.null(bg)) bg <- "white"
  plot <- msp_reference_lines_on_top(plot)
  plot <- structure(list(plot = plot, supplement = grepl("^FigureS", basename(stem))), class = "msp_house_labels")
  devices <- list(pdf = manuscript_panel_pdf)
  if (basename(stem) %in% manuscript_svg_panels) devices$svg <- svglite::svglite
  files <- paste0(stem, ".", names(devices))
  for (index in seq_along(devices)) {
    ggplot2::ggsave(files[index], plot, width = width, height = height,
      units = "mm", device = devices[[index]], bg = bg)
  }
  if ("svg" %in% names(devices)) manuscript_panel_merge_svg_labels(paste0(stem, ".svg"))
  invisible(files)
}

# House labels of the supplementary panels, set when the panel is drawn (30 December 2026): a hyphen before a digit becomes
# U+2212; a label that is only a sex, with or without "Gonadal", a zone or a number of animals, takes the drawn sex
# symbol; and a comparison of the sexes ("male - female", "male / female") takes the symbols. So does every
# other "male" and "female", as in Figure 3C ("Male-biased", "Male gonadectomy"). A ggtext title is laid out word by word, so it is changed as a
# string before the plot is built (msp_house_plot) and left alone afterwards.
msp_house_text <- function(label) {
  label <- gsub("(^|[ (=,\u00b1\n])-(?=[.]?[0-9])", "\\1\u2212", label, perl = TRUE)
  label <- gsub("\\b[Mm]ale (\u2212|/|\u00b7|vs|versus|minus) female\\b", "\u2642 \\1 \u2640", label, perl = TRUE)
  label <- gsub("\\b[Ff]emale (\u2212|/|\u00b7|vs|versus|minus) male\\b", "\u2640 \\1 \u2642", label, perl = TRUE)
  label <- gsub("\\bF / M\\b", "\u2640 / \u2642", label, perl = TRUE)
  gsub("\\b[Mm]ales?\\b", "\u2642", gsub("\\b[Ff]emales?\\b", "\u2640", label, perl = TRUE), perl = TRUE)
}
MSP_SEX_COLORS <- c(male = "#4173d8", female = "#e54141")   # GONADAL_COLORS, for scripts that do not load the themes
MSP_SEX_LABEL <- "^([Gg]onadal )?([Ff]emales?|[Mm]ales?)((,? (PC|PP))|( ?\\([^)]*\\))|( \u2013 .*)|(\n[^\n]*))?$"

msp_house_plot <- function(plot) {
  if (inherits(plot, "patchwork")) plot$patches$plots <- lapply(plot$patches$plots, msp_house_plot)
  if (inherits(plot, "ggplot")) for (name in names(plot$labels))
    if (is.character(plot$labels[[name]])) plot$labels[[name]] <- msp_house_text(plot$labels[[name]])
  plot
}

msp_house_grob <- function(grob) {
  if (inherits(grob, c("richtext_grob", "textbox_grob"))) return(grob)
  if (inherits(grob, "gtable")) grob$grobs <- lapply(grob$grobs, msp_house_grob)
  if (length(grob$children)) grob$children[] <- lapply(grob$children, msp_house_grob)
  if (!inherits(grob, "text") || !is.character(grob$label)) return(grob)
  label <- grob$label; at <- grep(MSP_SEX_LABEL, label)
  grob$label <- msp_house_text(label)
  if (!length(at)) return(grob)
  pick <- function(value, i, other) if (is.null(value)) other else value[[(i - 1L) %% length(value) + 1L]]
  place <- function(value, i) if (length(value) == 1L) value else value[i]
  just <- function(value, side) if (is.null(value)) grid::resolveHJust(grob$just, NULL) * (side == "h") +
    grid::resolveVJust(grob$just, NULL) * (side == "v") else value
  symbols <- lapply(at, function(i) {
    size <- pick(grob$gp$fontsize, i, 8) * pick(grob$gp$cex, i, 1)
    colour <- pick(grob$gp$col, i, "black"); rot <- pick(grob$rot, i, 0)
    if (grepl("^([Ff]emales?|[Mm]ales?)$", label[i]) && pick(just(grob$hjust, "h"), i, .5) == .5) rot <- 0  # alone, it stands upright
    lines <- lengths(regmatches(label[i], gregexpr("\n", label[i], fixed = TRUE)))
    drop <- -pick(just(grob$vjust, "v"), i, .5) * (.716 + 1.26 * lines) * size; angle <- rot * pi / 180
    text <- sub("[Ff]emales?", "\u2640", label[i]); text <- sub("[Mm]ales?", "\u2642", text)
    msp_sex_text(text, place(grob$x, i) + grid::unit(-sin(angle) * drop, "bigpts"),
      place(grob$y, i) + grid::unit(cos(angle) * drop, "bigpts"), size, colour,
      hjust = pick(just(grob$hjust, "h"), i, .5), rot = rot, upright = rot != 0, symbols = MSP_SEX_COLORS)
  })
  grob$label[at] <- ""
  grid::grobTree(grob, do.call(grid::grobTree, symbols), vp = grob$vp)
}

# Every \u2642 and \u2640 that a panel sets as type is drawn instead, when the panel is drawn. The symbols of Arial, and of Arial
# Bold, are hairlines (0.25 pt at 9.5 pt), so they never look bold. The drawing follows Arial's own outlines (2,048 units
# to the em) with the line thickened inwards to MSP_SEX_LINE_PT. A symbol smaller than 9.5 pt is drawn at 9.5 pt about its
# own middle, because at 7 pt that line closes the ring. The words keep their places.
MSP_INLINE_SEX_PT <- 9.5
# A symbol raised to 9.5 pt reaches over the space before a comma, so the comma after it moves this far off (points).
MSP_SEX_COMMA_PT <- .7
msp_inline_symbol <- function(sex, x, y, colour, size) {   # x, y: the glyph's origin on the baseline, in points
  middle <- list(male = c(768, 590), female = c(767.5, 534))[[sex]] / 2048
  drawn <- max(size, MSP_INLINE_SEX_PT); em <- drawn / 2048
  x <- x + middle[1L] * (size - drawn); y <- y + middle[2L] * (size - drawn)
  radius <- 523.5 - MSP_SEX_LINE_PT / em / 2
  if (sex == "male") {
    ring <- c(634.5, 261.5); tip <- c(1157, 1441)   # tip of the centre line; the mitred corner ends on the glyph's own tip
    reach <- (tip - ring) / sqrt(sum((tip - ring)^2)) * radius + ring
    strokes <- list(x = c(reach[1L], tip[1L], 652, tip[1L], 1292), y = c(reach[2L], tip[2L], 1215, tip[2L], 954), id = c(1, 1, 2, 2, 2))
  } else {
    ring <- c(767.5, 983.5)
    strokes <- list(x = c(767, 767, 277, 1255), y = c(ring[2L] - radius, -439, 29.5, 29.5), id = c(1, 1, 2, 2))
  }
  gp <- grid::gpar(col = colour, fill = NA, lwd = msp_lwd(MSP_SEX_LINE_PT), lineend = "butt", linejoin = "mitre")
  grid::grobTree(
    grid::circleGrob(grid::unit(x + ring[1L] * em, "bigpts"), grid::unit(y + ring[2L] * em, "bigpts"), grid::unit(radius * em, "bigpts"), gp = gp),
    grid::polylineGrob(grid::unit(x + strokes$x * em, "bigpts"), grid::unit(y + strokes$y * em, "bigpts"), id = strokes$id, gp = gp))
}

msp_symbol_grob <- function(grob) {
  if (inherits(grob, "gtable")) grob$grobs <- lapply(grob$grobs, msp_symbol_grob)
  if (length(grob$children)) grob$children[] <- lapply(grob$children, msp_symbol_grob)
  if (!inherits(grob, "text") || !is.character(grob$label)) return(grob)
  at <- grep("[\u2642\u2640]", grob$label)
  if (!length(at)) return(grob)
  one <- function(value, i) value[[(i - 1L) %% length(value) + 1L]]
  place <- function(value, i) value[(i - 1L) %% length(value) + 1L]
  hjust <- grid::resolveHJust(grob$just, grob$hjust); vjust <- grid::resolveVJust(grob$just, grob$vjust)
  drawn <- lapply(at, function(i) {
    gp <- do.call(grid::gpar, lapply(unclass(grob$gp)[lengths(grob$gp) > 0L], one, i))
    stopifnot("A label with a sex symbol names no type size" = !is.null(gp$fontsize))
    size <- gp$fontsize * if (is.null(gp$cex)) 1 else gp$cex
    leading <- 1.2 * size * if (is.null(gp$lineheight)) 1.2 else gp$lineheight
    width <- function(text) if (nzchar(text)) grid::convertWidth(grid::grobWidth(grid::textGrob(text, gp = gp)), "bigpts", TRUE) else 0
    lines <- strsplit(grob$label[i], "\n", fixed = TRUE)[[1L]]
    foot <- -one(vjust, i) * ((length(lines) - 1L) * leading + .716 * size)
    pieces <- unlist(lapply(seq_along(lines), function(k) {
      parts <- regmatches(lines[k], gregexpr("[\u2642\u2640]|[^\u2642\u2640]+", lines[k]))[[1L]]
      if (!length(parts)) return(NULL)
      from <- vapply(seq_along(parts), function(j) width(paste(parts[seq_len(j - 1L)], collapse = "")), 0) - one(hjust, i) * width(lines[k])
      base <- foot + (length(lines) - k) * leading
      before <- c("", parts)[seq_along(parts)]
      from <- from + MSP_SEX_COMMA_PT * cumsum(before %in% c("\u2642", "\u2640") & startsWith(parts, ","))
      lapply(seq_along(parts), function(j) {
        sex <- c("\u2642" = "male", "\u2640" = "female")[parts[j]]
        if (!is.na(sex)) msp_inline_symbol(sex[[1L]], from[j], base, if (is.null(gp$col)) "black" else gp$col, size) else
          grid::textGrob(parts[j], grid::unit(from[j], "bigpts"), grid::unit(base, "bigpts"), hjust = 0, vjust = 0, gp = gp)
      })
    }), recursive = FALSE)
    grid::grobTree(children = do.call(grid::gList, pieces), vp = grid::viewport(place(grob$x, i), place(grob$y, i),
      grid::unit(1, "bigpts"), grid::unit(1, "bigpts"), just = c("left", "bottom"), angle = one(grob$rot, i)))
  })
  name <- grob$name; vp <- grob$vp
  grob$label[at] <- ""; grob$vp <- NULL; grob$name <- paste0(name, ".words")
  grid::gTree(children = do.call(grid::gList, c(list(grob), drawn)), name = name, vp = vp)
}

registerS3method("grid.draw", "msp_house_labels", function(x, recording = TRUE) {
  if (x$supplement) x$plot <- msp_house_plot(x$plot)
  grob <- if (inherits(x$plot, "patchwork")) patchwork::patchworkGrob(x$plot) else
    if (inherits(x$plot, "ggplot")) ggplot2::ggplotGrob(x$plot) else x$plot
  grid::grid.draw(msp_symbol_grob(if (x$supplement) msp_house_grob(grob) else grob), recording = recording)
}, envir = asNamespace("grid"))

msp_theme <- function(size = 8) {
  ggplot2::theme_classic(base_size = size, base_family = manuscript_panel_font) +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"),
      axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      legend.key.size = grid::unit(3, "mm"), plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"))
}

# First-submission axis titles put the defining word in bold ("**Zonation** bias (logFC)"). With
# second_line = TRUE the plain part goes on its own line, as in the original Figure 1C and old 2D; that form is
# ggtext markdown (plotmath atop() leaves a wide gap between lines), so the plot must also add
# msp_markdown_titles() for that axis. The one-line form is plotmath and needs nothing extra.
msp_axis_title <- function(bold, rest, second_line = FALSE) {
  if (second_line) paste0("**", bold, "**<br>", rest) else bquote(bold(.(bold)) ~ .(rest))
}

# The axis title of one sex: its symbol, in its colour, then the words. For msp_markdown_titles().
msp_sex_title <- function(sex, rest) sprintf("<span style='color:%s;font-size:9.5pt'>%s</span> %s",
  MSP_SEX_COLORS[[sex]], c(male = "\u2642", female = "\u2640")[[sex]], rest)

msp_markdown_titles <- function(axes = c("x", "y"), lineheight = 1.05) {
  elements <- list(x = ggtext::element_markdown(lineheight = lineheight),
    y = ggtext::element_markdown(lineheight = lineheight, angle = 90))
  do.call(ggplot2::theme, stats::setNames(elements[axes], paste0("axis.title.", axes)))
}

# Gene name as the coloured, bold-italic keyword of a first-submission axis title ("Cyp2d9 in vitro
# knockdown effect"). ggtext markdown; the plot also needs msp_markdown_titles().
msp_gene_markdown <- function(gene, colour) sprintf("<span style='color:%s'>***%s***</span>", colour, gene)

# Axis break labels with a typographic minus (U+2212) in place of the hyphen, as the first
# submission sets them. Use as labels = msp_minus.
msp_minus <- function(x) sub("^-", "\u2212", format(x, trim = TRUE))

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
# the text, or at lead_x, lead_y where those are given, and a FALSE in a lead column leaves it out for a label
# that already sits beside its point (Figure S4F).
msp_placed_labels <- function(points, placement, key, x, y, colour, gap, size = 7, face = "plain", line = .2) {
  d <- merge(points, placement, by = key)
  stopifnot(nrow(d) == nrow(placement))
  colours <- if (length(colour) == 1L) rep(colour, nrow(d)) else unname(colour[as.character(d$category)])
  faces <- if ("face" %in% names(d)) d$face else rep(face, nrow(d))
  beside <- if ("lead_x" %in% names(d)) is.na(d$lead_x) else rep(TRUE, nrow(d))
  drawn <- if ("lead" %in% names(d)) d$lead else rep(TRUE, nrow(d))
  leaders <- data.frame(x = d$label_x + ifelse(d$hjust == 1, gap, -gap), y = d$label_y, xend = d[[x]], yend = d[[y]])
  if (any(!beside)) leaders[!beside, c("x", "y")] <- d[!beside, c("lead_x", "lead_y")]
  list(
    if (any(drawn)) ggplot2::geom_segment(data = leaders[drawn, ], ggplot2::aes(x, y, xend = xend, yend = yend),
      inherit.aes = FALSE, colour = colours[drawn], linewidth = line),
    ggplot2::annotate("text", x = d$label_x, y = d$label_y, label = d[[key]], hjust = d$hjust, colour = colours,
      fontface = faces, family = manuscript_panel_font, size = size, size.unit = "pt"))
}

# A panel whose names are placed by msp_placed_labels() holds them at fixed DATA coordinates, so the names
# keep their place in the data when the page changes shape but move closer together on the paper: a shorter
# page is a tighter panel, and nothing in ggplot notices when two names meet. This measures the crowding
# instead of trusting it. The plot is measured as it is drawn - after msp_type_rules(), on a device of the
# page's own size, so the Arial metrics are the printed ones - and the panel's own area is whatever the page
# has left once the gtable's fixed rows and columns are taken off, which is how msp_page_x_of_data() in
# saved_panels_expression.R reads the same gtable. Each name's printed rectangle and each marker is then put
# into data units and compared. clearance_pt is the white that must remain between two pieces of ink.
# This is what sets the floor under a page height: step the height down until this stops.
msp_assert_labels_clear <- function(plot, points, placement, key, x, y, page_width_pt, page_height_pt,
                                    what, size = MSP_TEXT_PT[1L], marker_pt = 1.4, clearance_pt = .5) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = page_width_pt / 72, height = page_height_pt / 72, family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  drawn <- msp_type_rules(plot)
  g <- ggplot2::ggplotGrob(drawn)
  elastic <- list(w = which(grid::unitType(g$widths) == "null"), h = which(grid::unitType(g$heights) == "null"))
  stopifnot(length(elastic$w) == 1L, length(elastic$h) == 1L)
  fixed_w <- sum(vapply(seq_along(g$widths)[-elastic$w],
    function(i) grid::convertWidth(g$widths[i], "bigpts", valueOnly = TRUE), 0))
  fixed_h <- sum(vapply(seq_along(g$heights)[-elastic$h],
    function(i) grid::convertHeight(g$heights[i], "bigpts", valueOnly = TRUE), 0))
  inner <- c(page_width_pt - fixed_w, page_height_pt - fixed_h)
  range <- ggplot2::ggplot_build(drawn)$layout$panel_params[[1L]]
  span <- c(diff(range$x.range), diff(range$y.range))
  stopifnot(all(inner > 0), all(span > 0))
  per_pt <- span / inner
  d <- merge(points[c(key, x, y)], placement, by = key)
  stopifnot(nrow(d) == nrow(placement), all(d$hjust %in% c(0, 1)))
  gp <- grid::gpar(fontfamily = manuscript_panel_font, fontsize = size)
  w <- vapply(d[[key]], function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "bigpts", TRUE), 0)
  h <- vapply(d[[key]], function(s) grid::convertHeight(grid::grobHeight(grid::textGrob(s, gp = gp)), "bigpts", TRUE), 0)
  pad <- clearance_pt * per_pt
  box <- data.frame(x0 = ifelse(d$hjust == 1, d$label_x - w * per_pt[1L], d$label_x) - pad[1L],
    y0 = d$label_y - h * per_pt[2L] / 2 - pad[2L])
  box$x1 <- box$x0 + w * per_pt[1L] + 2 * pad[1L]
  box$y1 <- box$y0 + h * per_pt[2L] + 2 * pad[2L]
  # Overlap of two rectangles, in printed points of the axis that separates them least; negative is clear.
  overlap <- function(i, x0, y0, x1, y1) min((min(box$x1[i], x1) - max(box$x0[i], x0)) / per_pt[1L],
    (min(box$y1[i], y1) - max(box$y0[i], y0)) / per_pt[2L])
  names <- vapply(seq_len(nrow(box)), function(i) max(c(-Inf, vapply(setdiff(seq_len(nrow(box)), i),
    function(j) overlap(i, box$x0[j], box$y0[j], box$x1[j], box$y1[j]), 0))), 0)
  radius <- marker_pt / 2 * per_pt
  markers <- vapply(seq_len(nrow(box)), function(i) {
    own <- abs(points[[x]] - d[[x]][i]) < 1e-12 & abs(points[[y]] - d[[y]][i]) < 1e-12
    if (all(own)) return(-Inf)
    max(vapply(which(!own), function(j) overlap(i, points[[x]][j] - radius[1L], points[[y]][j] - radius[2L],
      points[[x]][j] + radius[1L], points[[y]][j] + radius[2L]), 0))
  }, 0)
  # stopifnot() takes its message from the name of the argument, so the three sentences, which name the
  # panel they are about, are attached as argument names.
  do.call(stopifnot, stats::setNames(list(all(names < 0), all(markers < 0),
    all(box$x0 >= range$x.range[1L] & box$x1 <= range$x.range[2L] &
      box$y0 >= range$y.range[1L] & box$y1 <= range$y.range[2L])),
    sprintf(c("Two names of %s stand on one another", "A name of %s stands on a marker",
      "A name of %s runs off the panel"), what)))
  invisible(c(inner_width_pt = inner[1L], inner_height_pt = inner[2L],
    closest_names_pt = -max(names), closest_marker_pt = -max(markers)))
}

# Female or male symbol drawn as a circle and strokes, centred at x, y (grid units of the panel). Cairo PDFs
# rotate a lone symbol character on some panels, so it is not set as text.
# ONE LINE FOR EVERY SEX SYMBOL OF THE PAPER, main and supplementary (James, 30 December 2026: "same thickness sex symbols
# throughout the paper"): the stem of Arial Bold at 8 pt, 296 of 2,048 units, so that a symbol looks as bold as the bold
# words beside it. scripts/core/sex_symbol.py has the same number for the Python panels.
MSP_SEX_LINE_PT <- 296 / 2048 * 8

msp_sex_symbol <- function(sex, x, y, colour, size = .72) {
  mm <- function(v) grid::unit(v * size, "mm")
  strokes <- if (sex == "female") list(x = c(0, 0, -1, 1), y = c(-1, -2.9, -1.9, -1.9), id = c(1, 1, 2, 2)) else
    list(x = c(.71, 2, .7, 2, 2), y = c(.71, 2, 2, 2, .7), id = c(1, 1, 2, 2, 2))
  gp <- grid::gpar(col = colour, fill = NA, lwd = msp_lwd(MSP_SEX_LINE_PT), lineend = "butt", linejoin = "mitre")
  ggplot2::annotation_custom(grid::grobTree(grid::circleGrob(x, y, mm(1), gp = gp),
    grid::polylineGrob(x + mm(strokes$x), y + mm(strokes$y), id = strokes$id, gp = gp)))
}

# A label that carries sex symbols: every \u2642 and \u2640 in it is drawn with msp_sex_symbol(), at the size that stands
# with the type, and the words between them are set as text. x, y is the baseline of the last line, at the left
# edge, middle or right edge of the label (hjust); lines are split on \n and the label turns as one piece with rot.
# symbols gives the two colours; colour is the words'. Returns a grob, and its width in points as attribute width_pt.
msp_sex_text <- function(label, x, y, size = 7, colour = "black", hjust = .5, rot = 0, lineheight = 1.05, upright = FALSE,
    symbols = c(male = GONADAL_COLORS[["Testes"]], female = GONADAL_COLORS[["Ovaries"]])) {
  scale <- .72 * size / 7
  ring <- scale * 72 / 25.4                       # radius of the ring, in points
  gap <- .4 * size
  # upright: in a turned label the words turn and the symbol stands, about its own middle (Figure S3H, whose symbols touch otherwise).
  symbol <- function(sex, x, y) {
    draw <- function(x, y) msp_sex_symbol(sex, grid::unit(x, "bigpts"), grid::unit(y, "bigpts"), symbols[[sex]], scale)$geom_params$grob
    if (!upright) return(draw(x, y))
    middle <- list(male = c(.5, .5), female = c(0, -.95))[[sex]] * ring
    grid::grobTree(draw(-middle[1L], -middle[2L]), vp = grid::viewport(grid::unit(x + middle[1L], "bigpts"),
      grid::unit(y + middle[2L], "bigpts"), grid::unit(1, "bigpts"), grid::unit(1, "bigpts"), just = c("left", "bottom"), angle = -rot))
  }
  lines <- strsplit(label, "\n", fixed = TRUE)[[1L]]
  drawn <- lapply(seq_along(lines), function(i) {
    base <- (length(lines) - i) * size * 1.2 * lineheight
    pieces <- trimws(regmatches(lines[i], gregexpr("[\u2642\u2640]|[^\u2642\u2640]+", lines[i]))[[1L]])
    pieces <- pieces[nzchar(pieces)]
    sex <- unname(c("\u2642" = "male", "\u2640" = "female")[pieces])
    width <- vapply(seq_along(pieces), function(j) if (is.na(sex[j])) msp_width_pt(pieces[j], size) else
      c(male = 3, female = 2)[[sex[j]]] * ring + MSP_SEX_LINE_PT, 0)
    total <- sum(width) + gap * (length(pieces) - 1L)
    left <- -hjust * total + cumsum(c(0, width + gap))[seq_along(pieces)]
    # The middle of a symbol's own extent stands on the middle of the capitals.
    grobs <- lapply(seq_along(pieces), function(j) if (is.na(sex[j]))
      grid::textGrob(pieces[j], grid::unit(left[j], "bigpts"), grid::unit(base, "bigpts"), hjust = 0, vjust = 0,
        gp = grid::gpar(col = colour, fontsize = size, fontfamily = manuscript_panel_font)) else
      symbol(sex[j], left[j] + MSP_SEX_LINE_PT / 2 + ring, base + .358 * size + c(male = -.5, female = .95)[[sex[j]]] * ring))
    list(grobs = grobs, total = total)
  })
  out <- grid::grobTree(children = do.call(grid::gList, unlist(lapply(drawn, `[[`, "grobs"), recursive = FALSE)),
    vp = grid::viewport(x = x, y = y, width = grid::unit(1, "bigpts"), height = grid::unit(1, "bigpts"),
      just = c("left", "bottom"), angle = rot))
  out <- grid::grobTree(out)   # annotation_custom() replaces the viewport of the grob it is given
  attr(out, "width_pt") <- max(vapply(drawn, `[[`, 0, "total"))
  out
}

# The same label as a layer of one facet, for a heading that stands where the facet's strip would.
msp_sex_heading <- function(label, facet, x, y, ...) {
  layer <- ggplot2::annotation_custom(msp_sex_text(label, x, y, ...))
  layer$data <- facet
  layer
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
# sex_symbols: the groups are Female and Male, and each is named by its drawn symbol, 16 pt below the x axis as in
# Figure 4J. The strip keeps its line of type, empty, so the plot keeps its size.
msp_box_format <- function(colours, italic = FALSE, sex_symbols = FALSE) {
  mark <- if (italic) "***" else "**"
  strips <- stats::setNames(sprintf("<span style='color:%s'>%s%s%s</span>", colours, mark, names(colours), mark), names(colours))
  symbols <- if (sex_symbols) {
    stopifnot(setequal(names(colours), c("Female", "Male")))
    strips[] <- "\u00a0"
    lapply(names(colours), function(sex) msp_sex_heading(c(Female = "\u2640", Male = "\u2642")[[sex]],
      data.frame(facet = factor(sex, levels = names(colours))), grid::unit(.5, "npc"), grid::unit(-16 - .358 * 7, "bigpts"),
      symbols = c(female = colours[["Female"]], male = colours[["Male"]])))
  }
  list(symbols, ggplot2::facet_wrap(ggplot2::vars(facet), nrow = 1, strip.position = "bottom", labeller = ggplot2::as_labeller(strips)),
    ggplot2::scale_fill_manual(values = colours, guide = "none"),
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.placement = "outside",
      strip.text = ggtext::element_markdown(size = 8, margin = ggplot2::margin(.5, 0, 0, 0, "mm")),
      panel.spacing.x = grid::unit(1.5, "mm")))
}

# p_label is plotmath, or the ggtext markdown of msp_p_markdown() with markdown = TRUE.
msp_box_bracket <- function(facet, p_label, y, drop, size = 7, markdown = FALSE) {
  path <- data.frame(facet = rep(facet, each = 4L), x = rep(c(1, 1, 2, 2), length(facet)), y = rep(y + c(-drop, 0, 0, -drop), length(facet)))
  labels <- data.frame(facet = facet, x = 1.5, y = y, label = p_label)
  list(ggplot2::geom_path(data = path, ggplot2::aes(x, y, group = facet), inherit.aes = FALSE, linewidth = .2),
    if (markdown) ggtext::geom_richtext(data = labels, ggplot2::aes(x, y, label = label), inherit.aes = FALSE, fill = NA,
      label.colour = NA, label.padding = grid::unit(c(0, 0, 1.6, 0), "pt"), label.margin = grid::unit(0, "pt"),
      family = manuscript_panel_font, size = size / ggplot2::.pt, vjust = 0)   # geom_richtext takes mm
    else ggplot2::geom_text(data = labels, ggplot2::aes(x, y, label = label), parse = TRUE,
      inherit.aes = FALSE, family = manuscript_panel_font, size = size, size.unit = "pt", vjust = -.35))
}

# P values as in the first-submission panels: italic p, two significant figures, and the whole value
# on one baseline, at one size. Values below 0.001 are not written as "1.1 %*% 10^-6" here:
# R plotmath draws an exponent at 0.7 em: at the 6.2-7 pt these labels are given
# that put the exponent on the page at 4.9 pt, under the MSP_TEXT_PT floor, and it is a superscript,
# which Illustrator opens as loose pieces. The first submission writes such values plainly - Figure 4A
# prints "p = 1.1e-06" (cohort_panels_fcg.R builds it with the same formatC), and the 18 December
# style pass replaced Figure 6E's plotmath y title with a plain "-log10(BH q)" for the same reason.
# So the exponent is written inline here too. Still plotmath, for the italic p; draw with parse = TRUE.
msp_p_plotmath <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return('""')
    if (x >= .001) return(sprintf('italic(p) == "%s"', format(signif(x, 2), scientific = FALSE)))
    sprintf('italic(p) == "%s"', formatC(x, digits = 2, format = "g"))
  }, "")
}

# The same values as ggtext markdown, with a power of ten below 0.001: "p = 0.0010", "p = 4.1 x 10^-8" with the exponent
# raised. Draw with ggtext::geom_richtext().
# bare_mantissa drops the trailing zero of a one-figure mantissa, so that "2.0 x 10^-11" is written
# "2 x 10^-11" (James, 28 December 2026, of Figure 3G's column of four: "no trailing zero on the
# mantissa"). It is an argument rather than the behaviour because Figure 6's brackets were set with
# the trailing zero and are not this batch's to change; the two should be brought to one convention.
msp_p_markdown <- function(p, bare_mantissa = FALSE) vapply(p, function(x) {
  stopifnot(is.finite(x), x > 0)
  if (x >= .001) return(paste("*p* =", formatC(signif(x, 2), digits = 2, format = "fg", flag = "#")))
  parts <- strsplit(formatC(x, digits = 1, format = "e"), "e", fixed = TRUE)[[1L]]
  mantissa <- if (bare_mantissa) format(as.numeric(parts[1L]), trim = TRUE) else parts[1L]
  sprintf("*p* = %s \u00d7 10<sup>\u2212%d</sup>", mantissa, abs(as.integer(parts[2L])))
}, "")

# Facet strips as plain centred text, without the theme_classic box. strip.clip is turned off with the
# box: ggplot2 clips strip text to the strip's own viewport, which is only as wide as its panel, so a
# title one character wider than its panel loses that character - S16C and S16B each lost the closing
# bracket of "Zonation, female (log2 PC / PP)" into the box rule. A strip with no box
# has nothing to clip to, and the overhang falls in the gap between panels.
msp_plain_strips <- function(size = 7, face = "plain") {
  ggplot2::theme(strip.background = ggplot2::element_blank(), strip.clip = "off",
    strip.text = ggplot2::element_text(size = size, face = face, colour = "black", margin = ggplot2::margin(0, 0, 1, 0, "mm")))
}

msp_require <- function(data, columns, key = NULL) {
  stopifnot(all(columns %in% names(data)), nrow(data) > 0)
  if (length(key)) stopifnot(all(key %in% names(data)), !anyNA(data[key]), !anyDuplicated(data[key]))
  invisible(data)
}

# Printed width of a label in points, measured on the device that draws the panel, so that a schematic's
# layout is checked against the real Arial metrics rather than against an estimate. Every assertion that
# a label still fits its box goes through this, and a longer name then fails the build instead of running
# over its neighbour in the artwork. Used by the two design schematics, pnpla3_and_lipid_treatment_design_schematics.R
# and figure_1i_design_schematic.R, which place every element in absolute page points.
msp_width_pt <- function(label, size, face = "plain") {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = 4, height = 4, family = manuscript_panel_font, pointsize = size)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0),
    font = c(plain = 1L, bold = 2L, italic = 3L, bold.italic = 4L)[[face]])
  graphics::plot.new()
  max(graphics::strwidth(label, units = "inches")) * 72
}

# Where ggplot2 will put the plotting rectangle of a single-panel plot on a page of this size, and what
# data range it carries: the left edge, the top edge, the width and the height in page points, and the two
# axis ranges. The gtable's fixed rows and columns convert straight to points and the panel takes what is
# left, so a mark can be placed a measured number of POINTS above a data value - the panel's own scale -
# instead of as a guessed fraction of the axis. Measured with a cairo_pdf device open, as msp_width_pt()
# measures a label, because without one the axis furniture is sized in the default device's font.
# scripts/reports/sphingolipid_chain_length_panels.R has the same measurement as panel_geometry() for the
# Figure 3 scatters, which place every name in page points; this is the shared copy for panels that need
# only the rectangle and the ranges.
msp_panel_rect_pt <- function(plot, width_pt, height_pt) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = width_pt / 72, height = height_pt / 72, family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plot)
  at <- g$layout[g$layout$name == "panel", ]
  stopifnot(nrow(at) == 1L)
  w <- grid::convertWidth(g$widths, "bigpts", valueOnly = TRUE)
  h <- grid::convertHeight(g$heights, "bigpts", valueOnly = TRUE)
  ranges <- ggplot2::ggplot_build(plot)$layout$panel_params[[1L]]
  list(width = width_pt - sum(w[-seq(at$l, at$r)]), height = height_pt - sum(h[-seq(at$t, at$b)]),
    left = sum(w[seq_len(at$l - 1L)]), top = sum(h[seq_len(at$t - 1L)]),
    x_range = ranges$x.range, y_range = ranges$y.range)
}

msp_panel <- function(plot, data, width, height, bg = "white") {
  if (is.data.frame(data)) data <- list(points = data)
  list(plot = plot, data = data, width = width, height = height, bg = bg)
}

# The repulsion is seeded (706), so a panel's labels land in the same places on every run. padding is
# ggrepel's box.padding, the clear space it keeps around each label: a caller raises it for a panel whose
# labels ggrepel settles on top of each other at the default. See Figure S1D in saved_panels_lipids.R.
msp_labels <- function(data, mapping, size = 6.5, colour = NULL, italic = FALSE, padding = .18) {
  args <- list(data = data, mapping = mapping, family = manuscript_panel_font, size = size / ggplot2::.pt,
    fontface = if (italic) "italic" else "plain", seed = 706, max.overlaps = Inf, max.iter = 6000L,
    max.time = Inf, box.padding = padding, point.padding = .13, segment.size = .20, min.segment.length = 0,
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

# Furniture around a plot: lobule wedges, headings, brackets and connecting arrows. They are
# grid grobs, laid out like the artwork they replace: in points (1/72 inch) from the top left corner of the page,
# x to the right and y down, as Illustrator shows them. Text drawn here is not reached by msp_type_rules(), so it is
# given at 7-9 pt; the exceptions, all taken over from the artwork, are the 12 pt headings of 3C and 3D and the 5 pt
# "CV" inside the veins of 3A.
msp_x <- function(v) grid::unit(v, "bigpts")
msp_y <- function(v) grid::unit(1, "npc") - grid::unit(v, "bigpts")
msp_lwd <- function(pt) pt * 96 / 72  # grid line width for a line of pt points

# x, y: start (hjust = 0), middle (.5) or end (1) of the baseline. rot turns the text about that point,
# counter-clockwise in degrees; rot = -90 reads downwards with the ascenders to the right (old Figure 2C).
msp_page_text <- function(label, x, y, size = 8, colour = "black", face = "plain", hjust = 0, rot = 0) {
  grid::textGrob(label, msp_x(x), msp_y(y), hjust = hjust, vjust = 0, rot = rot,
    gp = grid::gpar(fontsize = size, col = colour, fontface = face, fontfamily = manuscript_panel_font))
}

msp_page_line <- function(x, y, line = .4, colour = "black") {
  grid::linesGrob(msp_x(x), msp_y(y), gp = grid::gpar(col = colour, lwd = msp_lwd(line), lineend = "butt", linejoin = "mitre"))
}

# Square bracket: a vertical line at x between the two values of y, with a short arm at each end (arm < 0: to the left).
msp_page_bracket <- function(x, y, arm = 2.435, line = .4) {
  msp_page_line(c(x + arm, x, x, x + arm), rep(y, each = 2L), line)
}

# Line through the given corners, ending in a filled arrowhead whose tip is the last corner.
msp_page_arrow <- function(x, y, line = .4, head = 2.76, half = 1.6) {
  n <- length(x)
  step <- c(x[n] - x[n - 1L], y[n] - y[n - 1L])
  step <- step / sqrt(sum(step^2))
  base <- c(x[n], y[n]) - head * step
  grid::grobTree(msp_page_line(c(x[-n], base[1L] + .2 * step[1L]), c(y[-n], base[2L] + .2 * step[2L]), line),
    grid::polygonGrob(msp_x(c(x[n], base[1L] + c(-1, 1) * half * step[2L])),
      msp_y(c(y[n], base[2L] + c(1, -1) * half * step[1L])), gp = grid::gpar(fill = "black", col = NA)))
}

# Female or male symbol in strokes, 7.5 pt tall; x, y is the centre of its ring. See msp_sex_symbol() for why it is
# not set as text; that one is placed inside a plot, this one on the page.
msp_page_sex <- function(sex, x, y, colour = "black") {
  female <- sex == "female"
  gp <- grid::gpar(col = colour, fill = NA, lwd = msp_lwd(MSP_SEX_LINE_PT), lineend = "butt", linejoin = "mitre")
  strokes <- if (female) list(x = c(0, 0, -1.9, 1.9), y = c(1.92, 5.5, 3.69, 3.69), id = c(1, 1, 2, 2)) else
    list(x = c(.79, 2.35, -.08, 2.35, 3.01), y = c(-1.83, -5.3, -4.11, -5.3, -2.67), id = c(1, 1, 2, 2, 2))
  grid::grobTree(grid::circleGrob(msp_x(x), msp_y(y), grid::unit(if (female) 1.92 else 1.985, "bigpts"), gp = gp),
    grid::polylineGrob(msp_x(x + strokes$x), msp_y(y + strokes$y), id = strokes$id, gp = gp))
}

# THE SLICE THAT NAMES A COLUMN, since 28 December 2026, in millimetres and at ONE size for the whole paper.
# James: "7F: make the lobule cartoons have the same height and orientation as in M, but keep their colouring and
# text". Old Figure 6M draws 13.7 x 3.6 mm lying on its side with the vein at the left (towards = "right",
# long_side = "bottom"); Figure S20B drew 48 x 12.912 pt (16.9 x 4.6 mm) the other way up, which is both a different
# shape and a different height in the same figure.
# WHY 3.6 mm IS THE NUMBER FOR BOTH. 3.6 mm is 10.2 pt and S20B writes PC, PP and PC+PP INSIDE its cartoons at the
# paper's 7 pt floor, so the question was whether the type still clears both slanted ends at that height. Measured
# with the panel's own guard rather than assumed: at 13.7 x 3.6 mm the tightest of the three names, PP on the
# periportal ring, clears its ends by 1.44 pt, and PC and PC+PP by 2.63 and 4.35 pt. It fits, so the smallest
# height that passes in both panels is the one old 6M already draws, and nothing is raised and no type is shrunk.
# Old Figure 6M's wedges are unchanged by this; S20B's come to meet them.
MSP_COLUMN_SLICE_MM <- c(length = 13.7, width = 3.6)
msp_column_slice_pt <- function() MSP_COLUMN_SLICE_MM * 72 / 25.4

# The centre of area of a closed outline along x, where a name written on it looks centred. A slice is wider at
# its long side than at its short one, so the middle of its extent is not the middle of the shape.
msp_outline_centroid_x <- function(x, y) {
  after <- c(seq_along(x)[-1L], 1L)
  cross <- x * y[after] - x[after] * y
  sum((x + x[after]) * cross) / (3 * sum(cross))
}

# Where a closed outline begins and ends along x at one height.
msp_outline_ends_x <- function(x, y, at) {
  after <- c(seq_along(x)[-1L], 1L)
  crosses <- (y - at) * (y[after] - at) < 0
  range((x + (x[after] - x) * (at - y) / (y[after] - y))[crosses])
}

# Where a zone name sits on a lobule slice, and how much room it has: the centre of area of the outline along x,
# and the clearance from the name's two ends to the slanted ends of the slice, measured at the foot and at the head
# of the capitals. Figures S20B and old 6M both write a zone name on a slice and both assert the fit with this, so the
# two cannot drift apart. `unit_pt` is the panel's own unit in points - 1 for a page drawn in points, 72/25.4 for
# one drawn in millimetres - and `depth` is which way the slice lies across its corner, -1 for long_side = "bottom".
msp_wedge_label_fit <- function(outline, width, label, size = 7, unit_pt = 1, depth = 1) {
  per_pt <- 1 / unit_pt
  ends <- vapply(depth * (width / 2 + c(-.358, .358) * size * per_pt),
    function(at) msp_outline_ends_x(outline$x, outline$y, at), numeric(2L))
  centre <- msp_outline_centroid_x(outline$x, outline$y)
  reach <- centre + c(-.5, .5) * msp_width_pt(label, size) * per_pt
  list(centre = centre, reach = reach,
    clear = c(reach[1L] - max(ends[1L, ]), min(ends[2L, ]) - reach[2L]) * unit_pt)
}

# The outline of a slice of the liver lobule, as plain coordinates rather than as grobs on a page, so that a panel
# drawn in data units of its own can carry the same cartoon the pages carry (old Figure 6M names its four columns with
# it). Arguments as in msp_lobule_wedge() below, which draws its zones from this. One row per vertex, x to the right
# and y DOWNWARDS from the corner x, y, as the page coordinates of msp_y() run; zone names the piece, periportal
# first, because with both zones the periportal one is the whole slice and the pericentral one is painted over it.
msp_lobule_wedge_zones <- function(x, y, length, width, towards = "up", long_side = "right",
                                   boundary = c(.53, .41), short = .875, zones = c("PC", "PP")) {
  stopifnot(all(zones %in% c("PC", "PP")))
  along <- list(up = c(0, -1), down = c(0, 1), left = c(-1, 0), right = c(1, 0))[[towards]]
  across <- list(left = c(1, 0), right = c(-1, 0), top = c(0, 1), bottom = c(0, -1))[[long_side]]
  stopifnot(sum(along * across) == 0)
  # The two curved edges, from the long to the short side, as cubic curves with the control points of the artwork.
  edge <- function(long, short, cross, drop) {
    t <- seq(0, 1, length.out = 33L)
    curve <- function(p) (1 - t)^3 * p[1L] + 3 * (1 - t)^2 * t * p[2L] + 3 * (1 - t) * t^2 * p[3L] + t^3 * p[4L]
    list(a = length * curve(short + (long - short) * c(1, drop, 0)), b = width * curve(c(0, cross, 1)))
  }
  outer <- edge(1, short, c(.406, .734), c(.83, .474))
  inner <- edge(boundary[1L], boundary[2L], c(.47, .79), c(.865, .482))
  piece <- function(a, b, zone) data.frame(x = x + a * along[1L] + b * across[1L],
    y = y + a * along[2L] + b * across[2L], zone = zone)
  parts <- list()
  # With both zones the periportal one is drawn as the whole slice, so that no gap shows along the boundary.
  if ("PP" %in% zones) parts <- c(parts, list(if ("PC" %in% zones)
    piece(c(0, outer$a, 0), c(0, outer$b, width), "PP") else
    piece(c(inner$a, rev(outer$a)), c(inner$b, rev(outer$b)), "PP")))
  if ("PC" %in% zones) parts <- c(parts, list(piece(c(0, inner$a, 0), c(0, inner$b, width), "PC")))
  do.call(rbind, parts)
}

# A slice of the liver lobule from the central vein to the portal side: the pericentral and the periportal zone in
# the two shades of one sex (Figures 4A, 5A and 5D), on the page.
#   x, y       the corner at the central vein, on the long side of the slice
#   length     along the long side; width: across the slice
#   colours    fills named PC and PP, e.g. msp_wedge_colours("Ovaries")
#   towards    where the portal end points: "up", "down", "left" or "right"
#   long_side  the side with the vein: "left" or "right" of an upright slice, "top" or "bottom" of a lying one
#   boundary   where the pericentral zone ends on the long and on the short side, and short: where the slice ends on
#              the short side; both as fractions of the length
#   zones      one of the two zones alone, or both
#   labels     names written in the zones (NA for none), centred at the fractions label_at of the length
#   vein       radii across and along the slice of the dashed arc around the central vein, or NULL
#   vein_label letters stacked inside that arc, and vein_label_size their type size. The artwork set them at 5 pt,
#              under the MSP_TEXT_PT floor and unreadable at print size; they are now 7 pt, and the arc of 3A was
#              scaled by the same 7/5 so the stack keeps exactly the clearance it had (see the stopifnot below).
msp_lobule_wedge <- function(x, y, length, width, colours, towards = "up", long_side = "right",
                             boundary = c(.53, .41), short = .875, zones = c("PC", "PP"), labels = zones,
                             label_at = c(PC = .27, PP = .75), label_size = 7, label_across = .53,
                             vein = NULL, vein_label = NULL, vein_label_size = MSP_TEXT_PT[1L]) {
  stopifnot(all(zones %in% c("PC", "PP")), all(c("PC", "PP") %in% names(colours)))
  along <- list(up = c(0, -1), down = c(0, 1), left = c(-1, 0), right = c(1, 0))[[towards]]
  across <- list(left = c(1, 0), right = c(-1, 0), top = c(0, 1), bottom = c(0, -1))[[long_side]]
  stopifnot(sum(along * across) == 0)
  # Page position of a point given along and across the slice, both measured from the corner x, y.
  at_x <- function(a, b) msp_x(x + a * along[1L] + b * across[1L])
  at_y <- function(a, b, down = 0) msp_y(y + a * along[2L] + b * across[2L] + down)
  shape <- msp_lobule_wedge_zones(x, y, length, width, towards, long_side, boundary, short, zones)
  parts <- lapply(unique(shape$zone), function(zone) {
    piece <- shape[shape$zone == zone, ]
    grid::polygonGrob(msp_x(piece$x), msp_y(piece$y), gp = grid::gpar(fill = colours[[zone]], col = NA))
  })
  if (!is.null(vein)) {
    angle <- seq(0, pi / 2, length.out = 33L)
    parts <- c(parts, list(grid::linesGrob(at_x(vein[2L] * cos(angle), vein[1L] * sin(angle)),
      at_y(vein[2L] * cos(angle), vein[1L] * sin(angle)),
      gp = grid::gpar(col = "white", lwd = msp_lwd(1), lty = "22", lineend = "butt"))))
  }
  # Capitals are .716 of the type size tall in Arial, so a baseline .358 lower centres them.
  white_text <- function(label, a, b, size, down = 0) grid::textGrob(label, at_x(a, b), at_y(a, b, down + .358 * size),
    vjust = 0, gp = grid::gpar(col = "white", fontsize = size, fontfamily = manuscript_panel_font))
  for (i in seq_along(zones)) if (!is.na(labels[i])) {
    parts <- c(parts, list(white_text(labels[i], label_at[[zones[i]]] * length, label_across * width, label_size)))
  }
  if (!is.null(vein_label)) {
    # The stack sits inside the quarter ellipse of the arc, centred at .41 of its radius along the slice and .3 of
    # it across, with the baselines .8 of the type size apart. Arial capitals are .716 of the type size tall and at
    # most .8 of it wide, so this is where the furthest corner of the stack falls: a larger type size or a smaller
    # arc fails here instead of printing the letters through the dashed arc and out over the zone.
    gap <- .8 * vein_label_size
    stack_along <- .41 * vein[2L] + (gap * (length(vein_label) - 1) + .716 * vein_label_size) / 2
    stack_across <- .3 * vein[1L] + .4 * vein_label_size * max(nchar(vein_label))
    stopifnot("The central-vein label is larger than the arc that holds it" =
      (stack_across / vein[1L])^2 + (stack_along / vein[2L])^2 <= 1)
    down <- gap * (seq_along(vein_label) - (length(vein_label) + 1) / 2)
    parts <- c(parts, lapply(seq_along(vein_label), function(i)
      white_text(vein_label[i], .41 * vein[2L], .3 * vein[1L], vein_label_size, down[i])))
  }
  do.call(grid::grobTree, parts)
}

msp_wedge_colours <- function(gonad) {
  stats::setNames(unname(ZONATION_GONAD_COLORS[paste0(if (gonad == "Ovaries") "O" else "T", c("PC", "PP"))]), c("PC", "PP"))
}

# Small correlation-matrix icon on the page: a grid of empty cells, x, y at its top left corner, in points.
# Named apart from msp_matrix_icon() in saved_panels_networks.R, which places the 2E icon in shares of its
# plotting area from its centre; that file is sourced after this one, so a shared name would hide this one.
msp_page_matrix_icon <- function(x, y, width, height, columns, rows, line = .2, colour = "black") {
  across <- x + width * seq(0, 1, length.out = columns + 1L)
  down <- y + height * seq(0, 1, length.out = rows + 1L)
  grid::segmentsGrob(msp_x(c(across, rep(x, rows + 1L))), msp_y(c(rep(y, columns + 1L), down)),
    msp_x(c(across, rep(x + width, rows + 1L))), msp_y(c(rep(y + height, columns + 1L), down)),
    gp = grid::gpar(col = colour, lwd = msp_lwd(line), lineend = "square"))
}

# A page of width x height points holding furniture (a list of the grobs above) and, if given, a plot in the region
# c(left, top, width, height). The plot is drawn exactly as it would be on a page of its own of that size. Without a
# plot, layers can be added to the page itself: its data units are the same points, y counted down from the top.
# Several plots are placed by passing a list of plots and the matching list of regions (Figure S4F and old Figure 2C put the
# ridges and the volcano on one page). Save with msp_page_mm() of the same width and height and a transparent
# background.
msp_page <- function(width, height, furniture = list(), plot = NULL, region = NULL) {
  bare <- ggplot2::theme(plot.background = ggplot2::element_blank(), plot.margin = ggplot2::margin())
  page <- ggplot2::ggplot() + ggplot2::theme_void(base_family = manuscript_panel_font) + bare +
    ggplot2::scale_x_continuous(limits = c(0, width), expand = c(0, 0)) +
    ggplot2::scale_y_reverse(limits = c(height, 0), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") + ggplot2::geom_blank(data = data.frame(x = 0, y = 0), ggplot2::aes(x, y)) +
    ggplot2::annotation_custom(do.call(grid::grobTree, furniture))
  if (is.null(plot)) return(page)
  plots <- if (inherits(plot, "ggplot")) list(plot) else plot
  regions <- if (is.list(region)) region else list(region)
  stopifnot(length(plots) == length(regions))
  for (index in seq_along(plots)) {
    at <- regions[[index]]
    page <- page + patchwork::inset_element(plots[[index]] + ggplot2::theme(plot.background = ggplot2::element_blank()),
      left = msp_x(at[1L]), top = msp_y(at[2L]), right = msp_x(at[1L] + at[3L]),
      bottom = msp_y(at[2L] + at[4L]), align_to = "full", clip = FALSE)
  }
  page + patchwork::plot_annotation(theme = bare)
}

# Points to the millimetres msp_panel() takes. The PDF device cuts a page down to whole points; the hundredth added
# here keeps rounding in the conversion from costing one.
msp_page_mm <- function(points) (points + .01) / 72 * 25.4

# Standard diet is a filled circle and Western diet an open one wherever Figure 6 and its supplement draw the two
# diets, and every such panel carries the same key.
msp_diet_fill <- function(diet, colour = "black") ifelse(as.character(diet) == "SD", colour, "white")

# The mice of a standard-against-Western-diet box plot, black, filled on SD and open on WD, both 2.8 pt across.
# The data need a diet column holding "SD" and "WD"; the fill goes past the scale that colours the boxes.
msp_diet_points <- function() ggplot2::geom_point(ggplot2::aes(fill = I(msp_diet_fill(diet))),
  position = ggplot2::position_jitter(width = .08, height = 0, seed = 1L), shape = 21, colour = "black", size = .8, stroke = .4)

# The key itself, SD and then WD on one line, in bold type. line = TRUE sets each circle on a sample of its line, solid for
# SD and dashed for WD. Returns its width in points and draw(x, y): the grobs, with x the left end of the key and y the
# centre of its circles, in points from the top left corner of the page or of the plot rectangle.
msp_diet_key_row <- function(labels = c("SD", "WD"), size = 7, radius = 2.2, gap = 7, line = FALSE) {
  reach <- if (line) 7 else radius
  words <- vapply(labels, msp_width_pt, 0, size = size, face = "bold")
  start <- c(0, 2 * reach + 2.6 + words[1L] + gap)
  one <- function(i, x, y) grid::grobTree(
    if (line) grid::linesGrob(msp_x(x + c(0, 2 * reach)), msp_y(c(y, y)),
      gp = grid::gpar(col = "grey45", lwd = msp_lwd(.64), lty = c("solid", "22")[i], lineend = "butt")),
    grid::circleGrob(msp_x(x + reach), msp_y(y), grid::unit(radius, "bigpts"),
      gp = grid::gpar(col = "black", fill = c("black", "white")[i], lwd = msp_lwd(radius / 3.2))),
    msp_page_text(labels[i], x + 2 * reach + 2.6, y + .358 * size, size, face = "bold"))
  list(width = start[2L] + 2 * reach + 2.6 + words[2L], draw = function(x, y) lapply(1:2, function(i) one(i, x + start[i], y)))
}

# That row as an annotation inside a plot. facet: a one-row data frame naming the facet that carries the key, or NULL
# without facets.
msp_diet_key <- function(x, y, line = FALSE, facet = NULL) {
  key <- do.call(grid::grobTree, msp_diet_key_row(line = line)$draw(x, y))
  if (is.null(facet)) return(ggplot2::annotation_custom(key))
  ggplot2::layer(data = facet, stat = "identity", position = "identity", geom = ggplot2::GeomCustomAnn, inherit.aes = FALSE,
    params = list(grob = key, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf))
}

# Figures 4J and 4K: the two lipids of 4I and enzymes of the same pathways. The row of SM 40:1;O2 is the level in the
# pericentral hepatocytes, log2, in SD about the mean of all mice; the row of PI 36:2 is the per-mouse log2(PC / PP). The two
# panels stand side by side, a row a lipid, and only 4J draws the y axis, so both read these limits, ticks and heights.
# Points, from the top of the two pages, which are level on the artboard.
MSP_PC_PP_PAGE_HEIGHT <- 273
MSP_PC_PP_PLOT <- c(width = 44, height = 92)
MSP_PC_PP_TOP <- c(30.92, 162.48)
MSP_PC_PP_HEAD <- 17                                        # the bracket and its label, over the axis
MSP_PC_PP_ROWS <- list(
  "SM 40:1;O2" = list(title = "Relative PC level (SD)", limits = c(-2, 2), ticks = -2:2, labelled = c(-2, 0, 2)),
  "PI 36:2" = list(title = "log2(PC / PP)", limits = c(-2, 1), ticks = -2:1, labelled = -2:1))
# From the top of a plot to its zero line: the height of the axis title and of the line from 4I.
MSP_PC_PP_ZERO <- vapply(MSP_PC_PP_ROWS, function(row) MSP_PC_PP_HEAD +
  row$limits[2L] / diff(row$limits) * (MSP_PC_PP_PLOT[["height"]] - MSP_PC_PP_HEAD), 0)

# p = 0.0022, or p = 1.0 x 10^-6, as an expression for a grid text.
msp_p_expression <- function(p) {
  if (p >= .001) return(bquote(italic(p) == .(formatC(p, digits = 2, format = "g"))))
  parts <- strsplit(formatC(p, digits = 1, format = "e"), "e", fixed = TRUE)[[1L]]
  bquote(italic(p) == .(parts[1L]) %*% 10^.(as.integer(parts[2L])))
}

# One plot in the box style of Figures 5E and S17G: a box a sex in its colour, females left and males right, a black point a
# mouse, a dashed line at zero, behind them, and the bracket of the sex comparison. p is written over the bracket.
msp_pc_pp_plot <- function(values, sex, row, left, p, name = NULL, axis = FALSE, radius = 1.42, p_size = 6.2,
                           width = MSP_PC_PP_PLOT[["width"]]) {
  scale <- MSP_PC_PP_ROWS[[row]]
  top <- MSP_PC_PP_TOP[[match(row, names(MSP_PC_PP_ROWS))]]
  height <- MSP_PC_PP_PLOT[["height"]]
  stopifnot("A mouse lies outside the shared axis of Figures 4J and 4K" =
      all(values >= scale$limits[1L] & values < scale$limits[2L]),
    setequal(sex, c("female", "male")))
  head <- MSP_PC_PP_HEAD
  y <- function(v) top + head + (scale$limits[2L] - v) / diff(scale$limits) * (height - head)
  centre <- left + width * c(female = .27, male = .73)
  set.seed(1L)
  marks <- lapply(c("female", "male"), function(s) {
    v <- values[sex == s]
    # The box and whiskers of geom_boxplot(): quartiles, and the last mouse within 1.5 interquartile ranges.
    q <- stats::quantile(v, c(.25, .5, .75), names = FALSE)
    ends <- range(v[v >= q[1L] - 1.5 * (q[3L] - q[1L]) & v <= q[3L] + 1.5 * (q[3L] - q[1L])])
    half <- .185 * width
    across <- (sample(length(v)) - (length(v) + 1) / 2) / max(length(v) - 1, 1) * half
    list(msp_page_line(rep(centre[[s]], 2L), y(c(ends[2L], q[3L])), .43), msp_page_line(rep(centre[[s]], 2L), y(c(q[1L], ends[1L])), .43),
      grid::rectGrob(msp_x(centre[[s]]), msp_y(y(q[1L])), grid::unit(2 * half, "bigpts"),
        grid::unit(y(q[1L]) - y(q[3L]), "bigpts"), vjust = 0,
        gp = grid::gpar(fill = MSP_SEX_COLORS[[s]], col = "black", lwd = msp_lwd(.43), linejoin = "mitre")),
      msp_page_line(centre[[s]] + c(-half, half), rep(y(q[2L]), 2L), .43),
      grid::circleGrob(msp_x(centre[[s]] + across), msp_y(y(v)), grid::unit(radius, "bigpts"),
        gp = grid::gpar(fill = "black", col = NA)))
  })
  zero <- grid::linesGrob(msp_x(left + c(0, width)), msp_y(rep(y(0), 2L)),
    gp = grid::gpar(col = "grey32", lwd = msp_lwd(.5), lty = "44", lineend = "butt"))
  foot <- top + height
  # The bracket stands within the height of the axis, its arms clear of the highest point of either panel.
  bar <- top + c(19.5, 16.5)[[match(row, names(MSP_PC_PP_ROWS))]]
  stopifnot("A mouse reaches the bracket of Figure 4J or 4K" = min(y(values)) - radius > bar + 3)
  # At 7 pt the exponent is set by gridtext, at .8 of the line; plotmath would print it at .7, under 5 pt on Figure S15.
  text <- if (p_size == 7) gridtext::richtext_grob(msp_p_markdown(p), msp_x(left + width / 2), msp_y(bar - 1.4), hjust = .5, vjust = 0,
      padding = grid::unit(rep(0, 4L), "pt"), gp = grid::gpar(fontsize = 7, fontfamily = manuscript_panel_font))
    else grid::textGrob(msp_p_expression(p), msp_x(left + width / 2), msp_y(bar - 3), hjust = .5, vjust = 0,
      gp = grid::gpar(fontsize = p_size, fontfamily = manuscript_panel_font))
  symbols <- lapply(c("female", "male"), function(s) msp_sex_symbol(s,
    msp_x(centre[[s]] - if (s == "male") .5 * .72 * 72 / 25.4 else 0),
    msp_y(foot + 9) + grid::unit((if (s == "female") .95 else -.5) * .72, "mm"), MSP_SEX_COLORS[[s]])$geom_params$grob)
  c(list(zero), unlist(marks, recursive = FALSE), symbols, list(text,
      msp_page_line(centre[c(1L, 1L, 2L, 2L)], bar + c(3, 0, 0, 3), .43),
      msp_page_line(left + c(0, width), rep(foot, 2L), .2)),
    if (!is.null(name)) list(msp_page_text(name, left + width / 2, bar - 15.5, 7, face = "bold.italic", hjust = .5)),
    if (axis) c(list(msp_page_line(rep(left, 2L), c(y(scale$limits[2L]), foot), .2)),
      lapply(scale$ticks, function(v) msp_page_line(left - c(0, 2.27), rep(y(v), 2L), .2)),
      lapply(scale$labelled, function(v) msp_page_text(sub("-", "\u2212", format(v)), left - 4, y(v) + 2.5, 7, hjust = 1))))
}

# Sex symbols at the two ends of a y axis. top, bottom: "male" or "female". `left` is the distance of their middle from
# the axis line in points. Same drawing and size (9.5 pt) as the symbols written in type. annotation_custom() replaces
# the viewport of the grob it is given, so the placed symbol sits one grobTree() down.
msp_y_end_symbols <- function(top, bottom, left, size = MSP_INLINE_SEX_PT) {
  # Extents of the glyphs of msp_inline_symbol() in units of 2,048 to the em: lowest and highest point.
  low <- c(male = -262, female = -439); high <- c(male = 1500, female = 1507)
  one <- function(sex, at_top) {
    y <- if (at_top) grid::unit(1, "npc") - grid::unit(high[[sex]] / 2048 * size, "bigpts") else
      grid::unit(-low[[sex]] / 2048 * size, "bigpts")
    symbol <- msp_inline_symbol(sex, 0, 0, MSP_SEX_COLORS[[sex]], size)
    ggplot2::annotation_custom(grid::grobTree(grid::grobTree(symbol, vp = grid::viewport(x = grid::unit(-left - 768 / 2048 * size, "bigpts"), y = y,
      width = grid::unit(1, "bigpts"), height = grid::unit(1, "bigpts"), just = c("left", "bottom"), clip = "off"))))
  }
  stopifnot(setequal(c(top, bottom), c("male", "female")))
  list(one(top, TRUE), one(bottom, FALSE))
}

# The same for an x axis: `at` = the two x positions in npc of the panel, `below` = distance of the symbols' middle under the axis line.
msp_x_end_symbols <- function(left, right, below, at = c(0, 1), size = MSP_INLINE_SEX_PT) {
  middle <- c(male = 619, female = 534)            # middle height of the two glyphs, units of 2,048 to the em
  one <- function(sex, x) ggplot2::annotation_custom(grid::grobTree(grid::grobTree(msp_inline_symbol(sex, 0, 0, MSP_SEX_COLORS[[sex]], size),
    vp = grid::viewport(x = grid::unit(x, "npc") - grid::unit(768 / 2048 * size, "bigpts"),
      y = grid::unit(-below - middle[[sex]] / 2048 * size, "bigpts"),
      width = grid::unit(1, "bigpts"), height = grid::unit(1, "bigpts"), just = c("left", "bottom"), clip = "off"))))
  stopifnot(setequal(c(left, right), c("male", "female")))
  list(one(left, at[1L]), one(right, at[2L]))
}

source("scripts/reports/figure_1_helpers.R", local = TRUE)   # the pieces only Figure 1 uses
source("scripts/reports/figure_4_helpers.R", local = TRUE)   # the pieces only Figure 4 uses
