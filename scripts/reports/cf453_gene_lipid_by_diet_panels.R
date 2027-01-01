# Figures 6F to 6I from the saved tables of cf453_gene_lipid_by_diet.R.
#
#   Rscript scripts/reports/cf453_gene_lipid_by_diet_panels.R --output=DIR [--tables=DIR]
#
# 6F  the 111 genes selected in the diet cohort, in the format of Figure 5A
# 6G  the lipid classes on standard and on Western diet, in the format of Figure 5C
# 6H  the hub gene of each sex and zone with its strongest lipid links, standard diet, in the format of Figure 5D
# 6I  the same on Western diet
source("scripts/reports/render_saved_manuscript_panels.R")
source("scripts/reports/saved_panels_networks.R")

GLP_TABLES <- "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_by_diet/tables"
GLP_NAMES <- c(OPP = "Ovaries PP", OPC = "Ovaries PC", TPC = "Testes PC", TPP = "Testes PP")
glp_lw <- msp_pt_to_linewidth
glp_text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font)

## ---- 6F: the selection ------------------------------------------------------------

# Where the one named gene of each context stands, and the end of its leader: the gene with the largest |t| of the
# interaction, in the empty corner beside its arm.
GLP_GENE_PLACES <- data.frame(gene = c("Cyp2b13", "Pygo1", "Zfp991", "Mindy3"), label_x = c(-15.4, 15.4, 3, -3),
  label_y = c(-3.4, -3.4, -14.6, 14.6), hjust = c(0, 1, 0, 1), lead_x = c(-13.8, 15, 1.2, -1.2), lead_y = c(-1.4, -1.4, -15, 14.1))

glp_selection <- function(tables, limit = 15) {
  all <- tables$zonation_t_all_genes; chosen <- tables$selected_genes; all$context[is.na(all$context)] <- ""
  n <- table(factor(chosen$context, names(GLP_NAMES)))
  stopifnot("The selected genes and the table of all genes disagree" = setequal(chosen$gene, all$gene[all$context != ""]) &&
      identical(all$context[match(chosen$gene, all$gene)], chosen$context), !anyDuplicated(all$gene),
    "The named genes are no longer the strongest of their sex and zone" = setequal(GLP_GENE_PLACES$gene,
      vapply(split(chosen, chosen$context), function(q) q$gene[which.max(abs(q$t_interaction))], "")))
  cap <- function(t) pmax(-limit, pmin(limit, t))
  d <- data.frame(gene = all$gene, plot_x = cap(all$t_zonation_female), plot_y = cap(all$t_zonation_male),
    category = ifelse(all$context == "", "Other", unname(GLP_NAMES[all$context])))
  named <- d$category != "Other"
  counts <- data.frame(n = as.integer(n), x = c(15.4, -15.4, -3, 3), y = c(3.4, 3.4, -14.5, 14.5), hjust = c(1, 0, 1, 0),
    colour = unname(ZONATION_GONAD_COLORS[names(n)]))
  z <- ZONATION_GONAD_COLORS; edge <- c(-1, 1) * (limit + .8); tick <- c(-1, -.5, 0, .5, 1) * limit
  labels <- msp_sparse_labels(c(-limit, 0, limit))
  band <- function(...) ggplot2::annotate("rect", ..., alpha = .16)
  plot <- ggplot2::ggplot(d, ggplot2::aes(plot_x, plot_y)) +
    ggplot2::geom_point(data = d[!named, ], colour = "#CECECE", size = .7, stroke = 0) +
    band(xmin = -16, xmax = 16, ymin = -1, ymax = 1, fill = z[["OPP"]]) +
    band(xmin = -1, xmax = 1, ymin = -16, ymax = 16, fill = z[["TPP"]]) +
    ggplot2::geom_hline(yintercept = c(-1, 1), linetype = "dotted", linewidth = glp_lw(.2), colour = z[["OPC"]]) +
    ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dotted", linewidth = glp_lw(.2), colour = z[["TPC"]]) +
    ggplot2::geom_point(data = d[named, ], ggplot2::aes(colour = category), size = 1.05, stroke = 0) +
    msp_placed_labels(d, GLP_GENE_PLACES, "gene", "plot_x", "plot_y", msp_zonal_colours, gap = .25, size = 7, face = "italic", line = glp_lw(.258)) +
    glp_text(data = counts, ggplot2::aes(x, y, label = n, colour = I(colour), hjust = hjust), fontface = "bold", vjust = .4, inherit.aes = FALSE) +
    ggplot2::scale_colour_manual(values = msp_zonal_colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = tick, labels = labels) + ggplot2::scale_y_continuous(breaks = tick, labels = labels) +
    ggplot2::coord_fixed(xlim = edge, ylim = edge, expand = FALSE) +
    ggplot2::labs(x = msp_sex_title("female", "zonation bias (t-statistic)"), y = msp_sex_title("male", "zonation bias (t-statistic)")) +
    msp_theme() + msp_markdown_titles() +
    ggplot2::theme(axis.title.y = ggtext::element_markdown(angle = 90, margin = ggplot2::margin(r = 1.3)))
  slice <- function(x, y, gonad, ...) msp_lobule_wedge(x, y, length = 61.8, width = 14.93, msp_wedge_colours(gonad), boundary = c(.512, .336),
    short = .883, label_at = c(PC = .227, PP = .766), label_across = .5, vein = c(5.69, 8.71), ...)
  list(plot = msp_page(194, 198, list(slice(16.7, 113.45, "Testes"), slice(125.03 - 61.8 / 2, 195.93, "Ovaries", towards = "right",
    long_side = "bottom")), plot, c(19, 0, 175, 192)), page = c(194, 198))
}

## ---- 6G: the lipid classes ------------------------------------------------------------

# Every line is 0.2 pt and drawn once. Bar edges, the zero lines and the crop stand on a grid of 0.72 pt, which the
# layout puts on the grid of the page, so that they print alike. Both halves of the y axis stop at 0.65, above the
# highest bar; the legend says so. Right of the bars, the double lobule of Figure 4A at 80% names the colors of the zones.
glp_classes <- function(tables) {
  a <- tables$lipid_class_associations; a <- a[a$class != "All", ]
  shown <- tables$lipid_class_order$class[tables$lipid_class_order$shown]
  a$colored <- a$lipids - a$no_association
  grid_pt <- .72; bar <- 10 * grid_pt; gap <- 6 * grid_pt; crop <- .65; ticks <- c(0, .3, .6); unit <- 140 * grid_pt; half <- crop * unit
  stopifnot("A class differs between the diets: add a star first" = all(a$q > .05),
    "A stack reaches the crop of the y axis" = max((a$colored / a$lipids)[a$class %in% shown]) < crop)
  axis <- 30.46; x0 <- axis + gap; title_x <- 10; lobule <- .8 * c(length = half, width = 20)
  top <- 28; key_below <- 18.805; female0 <- top + half; male0 <- female0 + 12 * grid_pt; end <- male0 + half
  bar_x <- function(i) x0 + (i - 1) * (2 * bar + gap)
  right <- bar_x(length(shown)) + 2 * bar; lobule_x <- right + 10
  page <- c(ceiling(lobule_x + lobule[["width"]] + 2), ceiling(end + key_below + 6))
  z <- ZONATION_GONAD_COLORS; fills <- list(Ovaries = c(z[["OPC"]], z[["OPP"]], "grey74"), Testes = c(z[["TPC"]], z[["TPP"]], "grey74"))
  parts <- lines <- NULL
  line <- function(x, y, xend, yend) lines <<- rbind(lines, data.frame(x, y, xend, yend))
  for (i in seq_along(shown)) for (h in names(fills)) {
    at <- function(v) if (h == "Ovaries") female0 - unit * v else male0 + unit * v
    for (k in 0:1) {
      r <- a[a$class == shown[i] & a$half == h & a$diet == c("SD", "WD")[k + 1L], ]; n <- unlist(r[c("pericentral", "periportal", "both")])
      stopifnot(nrow(r) == 1L, sum(n) + r$no_association == r$lipids)
      x <- bar_x(i) + k * bar; to <- cumsum(n) / r$lipids; v <- n > 0
      if (any(v)) parts <- rbind(parts, data.frame(x0 = x, x1 = x + bar, y0 = at((to - n / r$lipids)[v]), y1 = at(to[v]), fill = fills[[h]][v]))
      for (y in unique(c(0, to[v], crop))) line(x, at(y), x + bar, at(y))   # a border between two parts once
    }
    for (k in 0:2) line(bar_x(i) + k * bar, at(0), bar_x(i) + k * bar, at(crop))   # the edge that SD and WD share once
  }
  stopifnot("A line is drawn twice" = !anyDuplicated(round(lines, 6)))
  key_y <- end + key_below; key_x <- (x0 + right) / 2 - (202.3 + msp_width_pt("WD", size = 7)) / 2
  dots <- expand.grid(i = seq_along(shown), k = 0:1)
  dots <- rbind(data.frame(x = bar_x(dots$i) + (dots$k + .5) * bar, y = (female0 + male0) / 2, k = dots$k), data.frame(x = key_x + c(170, 198), y = key_y, k = 0:1))
  rings <- do.call(rbind, lapply(seq_len(nrow(dots)), function(j) { t <- seq(0, 2 * pi, length.out = 73L)[-73L]
    data.frame(x = dots$x[j] + 2.07 * cos(t), y = dots$y[j] + 2.07 * sin(t), id = j, fill = c("black", "white")[dots$k[j] + 1L]) }))
  boxes <- data.frame(x0 = key_x + c(0, 97.8), x1 = key_x + c(6.5, 104.3), y0 = key_y - 3.5, y1 = key_y + 3.5, fill = c("grey74", "white"))
  word <- function(x, label) msp_text_pt(key_x + x, key_y + 2.5, label, 7, hjust = 0)
  rects <- function(d, ...) ggplot2::geom_rect(data = d, ggplot2::aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill), ...)
  y_axis <- function(zero, end) { y <- zero + sign(end - zero) * ticks * unit
    list(msp_line_pt(axis, zero, axis, end, MSP_AXIS_PT, lineend = "square"), msp_line_pt(axis, y, axis - 2.2, y, MSP_AXIS_PT),
      msp_text_pt(axis - 3.6, y + 2.5, ifelse(ticks == .3, "", ticks), 7, hjust = 1)) }
  # As in Figure 5C: in the column of the axis title, level with the outer ends of the axis.
  sex <- function(k) { em <- MSP_INLINE_SEX_PT / 2048; base <- if (k == "female") top + 1507 * em else end - 262 * em; pt <- function(v) grid::unit(v, "bigpts")
    ggplot2::annotation_custom(grid::grobTree(grid::grobTree(msp_inline_symbol(k, 0, 0, MSP_SEX_COLORS[[k]], MSP_INLINE_SEX_PT),
      vp = grid::viewport(pt(title_x - 768 * em), grid::unit(1, "npc") - pt(base), pt(1), pt(1), just = c("left", "bottom"), clip = "off")))) }
  slice <- function(gonad) { up <- gonad == "Ovaries"
    ggplot2::annotation_custom(msp_lobule_wedge(lobule_x, (female0 + male0) / 2 + (if (up) -.4 else .4) * (male0 - female0), lobule[["length"]],
      lobule[["width"]], msp_wedge_colours(gonad), towards = if (up) "up" else "down", long_side = "left", label_at = c(PC = .39, PP = .75),
      vein = .8 * 1.4 * c(7.61, 11.2))) }
  p <- msp_artboard_panel(list(slice("Ovaries"), slice("Testes"), rects(parts),
    ggplot2::geom_segment(data = lines, ggplot2::aes(x, y, xend = xend, yend = yend), linewidth = glp_lw(.2), lineend = "square"),
    ggplot2::geom_polygon(data = rings, ggplot2::aes(x, y, group = id, fill = fill), colour = "black", linewidth = glp_lw(.2)),
    rects(boxes, colour = "black", linewidth = glp_lw(.2)), word(c(8.6, 106.4), c("PC- and PP-associated", "No association")),
    word(c(174.3, 202.3), c("SD", "WD")), y_axis(female0, top), y_axis(male0, end), sex("female"), sex("male"),
    ggplot2::annotate("text", x = bar_x(seq_along(shown)) + bar, y = top - 3, label = shown, angle = 90, hjust = 0, vjust = .5,
      size = 7, size.unit = "pt", family = manuscript_panel_font),
    ggplot2::annotate("text", x = title_x, y = (top + end) / 2, label = "Proportion of lipid species", angle = 90,
      size = 8, size.unit = "pt", family = manuscript_panel_font)), NULL, c(0, 0, page), "transparent")
  list(plot = p$plot, page = page)
}

## ---- 6H and 6I: the networks --------------------------------------------------------------

# The geometry of Figure 5D, one unit of 2.691 pt, with boxes of three lines because these lipid names run to 23
# characters. The heading stands GLP_HEAD points above the network.
GLP_UNIT <- 247.58 / 92; GLP_WIDE <- 92; GLP_HIGH <- 78.5; GLP_BOX <- c(14.85, 8.8); GLP_CHARACTERS <- 11L
GLP_HEAD <- 15; GLP_BASE <- 8.91   # the heading: room above the network, and its baseline below the page top
GLP_GENES <- data.frame(context = c("OPP", "TPP", "OPC", "TPC"), x = c(22.6, 69.4, 22.6, 69.4), y = GLP_HIGH - c(3.3, 3.3, 44.1, 44.1))
# The width and the shade of a link follow |r| on one scale for both diets, from the cutoff at n = 7 to 1; a dashed link is
# a negative r. These lines are data, so the weight of the connectors does not apply to them.
GLP_R <- c(.75, 1); GLP_PT <- c(.5, 2); GLP_GREYS <- c("grey78", "black")
glp_ramp <- function(r) { u <- (abs(r) - GLP_R[1L]) / diff(GLP_R); stopifnot("A link lies outside the scale of |r|" = all(u > -.001 & u <= 1)); pmin(1, pmax(0, u)) }
glp_link_pt <- function(r) GLP_PT[1L] + diff(GLP_PT) * glp_ramp(r)
glp_link_grey <- function(r) grDevices::rgb(grDevices::colorRamp(GLP_GREYS)(glp_ramp(r)), maxColorValue = 255)

glp_wrap <- function(s) {
  breaks <- gregexpr("[;_/( ]", s)[[1L]]; breaks <- breaks[breaks > 0]; i <- 1L; out <- character()
  while (nchar(s) - i + 1L > GLP_CHARACTERS) { q <- breaks[breaks >= i + 2L & breaks <= i + GLP_CHARACTERS - 1L]
    cut <- if (length(q)) max(q) else i + GLP_CHARACTERS - 1L; out <- c(out, substr(s, i, cut)); i <- cut + 1L }
  paste(c(out, substring(s, i)), collapse = "\n")
}

# A small lipid droplet, drawn: a slightly irregular circle with a pale highlight at the upper left. Centers in units.
GLP_DROPLET <- .95
glp_droplets <- function(d) {
  if (!nrow(d)) return(NULL)
  outline <- function(vx, vy) { n <- length(vx); data.frame(x = rep(d$x, each = n) + GLP_DROPLET * vx, y = rep(d$y, each = n) + GLP_DROPLET * vy, id = rep(seq_len(nrow(d)), each = n)) }
  t <- seq(0, 2 * pi, length.out = 73L); r <- 1 + .065 * cos(3 * t + .7) + .04 * sin(2 * t); vx <- r * cos(t); vy <- r * sin(t)
  a <- seq(105, 175, length.out = 16L) * pi / 180
  list(ggplot2::geom_polygon(data = outline(vx / max(abs(vx)), vy / max(abs(vy))), ggplot2::aes(x, y, group = id), fill = "#F2D04E", colour = "black", linewidth = glp_lw(.2)),
    ggplot2::geom_polygon(data = outline(c(.70 * cos(a), rev(.46 * cos(a))), c(.70 * sin(a), rev(.46 * sin(a)))), ggplot2::aes(x, y, group = id), fill = "#F7E07A", colour = NA))
}

glp_network <- function(tables, diet) {
  links <- tables$network_links; e <- links[links$diet == diet, ]; other <- links[links$diet == "SD", ]
  stopifnot(nrow(e) > 0L, all(abs(e$r) >= .75449223), all(table(e$context) <= 6L), all(e$slot %in% 1:6))
  at <- match(e$context, GLP_GENES$context); genes <- GLP_GENES; genes$gene <- e$gene[match(genes$context, e$context)]
  stopifnot("A context has more than one hub" = identical(e$gene, genes$gene[at]))
  genes$fill <- unname(ZONATION_GONAD_COLORS[genes$context]); column <- (e$slot - 1L) %% 3L; row <- (e$slot - 1L) %/% 3L
  n <- data.frame(e, gene_x = genes$x[at], gene_y = genes$y[at], x = genes$x[at] + (column - 1) * 15.35, y = genes$y[at] - 15.3 - row * 11.1, fill = genes$fill[at],
    label = vapply(e$lipid_label, glp_wrap, ""), sign = ifelse(e$r >= 0, "Positive r", "Negative r"))
  n <- n[order(match(n$context, GLP_GENES$context), n$slot), ]
  lines <- strsplit(n$label, "\n"); foot <- n$y - GLP_BOX[2L] / 2
  stopifnot("A lipid name does not fit its box" = max(lengths(lines)) <= 3L && max(nchar(unlist(lines))) <= GLP_CHARACTERS,
    "A box reaches the key or the network below it" = min(foot) > 2.9 && min(foot[n$gene_y == max(n$gene_y)]) > min(n$gene_y) + 2.7)
  # Western diet: a droplet at the top right of each lipid that is not drawn for that gene on standard diet. A link drawn on
  # both diets with opposite signs would need its own mark; the rule for shared links excludes it.
  new <- n[diet == "WD" & !paste(n$context, n$lipid) %in% paste(other$context, other$lipid), ]
  same <- match(paste(n$context, n$lipid), paste(other$context, other$lipid))
  stopifnot("A link changes its sign between the diets and has no mark" = all(is.na(same) | sign(n$r) == sign(other$r[same])))
  new$x <- new$x + GLP_BOX[1L] / 2 - GLP_DROPLET - .3; new$y <- new$y + GLP_BOX[2L] / 2 - GLP_DROPLET - .25
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = n[order(abs(n$r)), ], ggplot2::aes(gene_x, gene_y - 2.6, xend = x, yend = y + GLP_BOX[2L] / 2, linetype = sign,
      linewidth = I(glp_lw(glp_link_pt(r))), colour = I(glp_link_grey(r)))) +
    ggplot2::geom_polygon(data = msp_round_box(n, width = GLP_BOX[1L], height = GLP_BOX[2L], radius = 1), ggplot2::aes(x, y, group = box, fill = fill),
      colour = "black", linewidth = glp_lw(.14)) +
    glp_text(data = n, ggplot2::aes(x, y, label = label), colour = "white", lineheight = .84) +
    ggplot2::geom_polygon(data = msp_ellipse(genes, 7.6, 2.7), ggplot2::aes(x, y, group = gene, fill = fill), colour = "black", linewidth = .24) +
    glp_text(data = genes, ggplot2::aes(x, y, label = gene), colour = "white", fontface = "italic") + glp_droplets(new) +
    ggplot2::scale_linetype_manual(values = c(`Positive r` = "solid", `Negative r` = "22"), guide = "none") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::coord_fixed(xlim = c(0, GLP_WIDE), ylim = c(0, GLP_HIGH), expand = FALSE, clip = "off") + ggplot2::theme_void(base_family = manuscript_panel_font)
  key_y <- 1.6
  if (diet == "SD") {   # the key of the links stands once, under the first network: a wedge with the widths and shades of the links
    signs <- data.frame(x = c(.5, 27), y = key_y, sign = c("Positive r", "Negative r"))
    k <- seq(GLP_R[1L], GLP_R[2L], length.out = 61L); x <- 65 + 12 * (k - GLP_R[1L]) / diff(GLP_R); tall <- glp_link_pt(k) / GLP_UNIT / 2
    wedge <- data.frame(xmin = x[-61L], xmax = x[-1L] + .05, tall = tall[-61L], fill = glp_link_grey(k[-61L]))
    p <- p + ggplot2::geom_segment(data = signs, ggplot2::aes(x, y, xend = x + 6, yend = y, linetype = sign), linewidth = .24) +
      glp_text(data = signs, ggplot2::aes(x + 7, y, label = sign), hjust = 0) +
      ggplot2::geom_rect(data = wedge, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = key_y - tall, ymax = key_y + tall, fill = fill)) +
      glp_text(data = data.frame(x = c(64, 78), label = c("|r| 0.75", "1"), hjust = c(1, 0)), ggplot2::aes(x, key_y, label = label, hjust = hjust))
  } else if (nrow(new)) p <- p + glp_droplets(data.frame(x = 2.5, y = key_y)) +
    glp_text(data = data.frame(x = 2.5 + GLP_DROPLET + 1.3, y = key_y), ggplot2::aes(x, y, label = "New on the Western diet"), hjust = 0)
  page <- c(252, round(GLP_HIGH * GLP_UNIT + 1.55) + GLP_HEAD)
  # Over the middle of the ink, whose ends are the outer edges of the outer boxes; baseline GLP_BASE points below the page top.
  middle <- 2 + GLP_UNIT * mean(range(n$x)); head <- grid::textGrob(c(SD = "Standard diet", WD = "Western diet")[[diet]], grid::unit(middle, "bigpts"),
    grid::unit(page[2L] - GLP_BASE, "bigpts"), hjust = .5, vjust = 0, gp = grid::gpar(fontfamily = manuscript_panel_font, fontface = "bold", fontsize = 9, col = "black"))
  message(diet, ": ", paste(genes$context, genes$gene, collapse = ", "), "; ", nrow(n), " links, ", sum(n$stable), " stable, ", nrow(new), " new on WD")
  list(plot = msp_page(page[1L], page[2L], list(head), p, c(2, GLP_HEAD, 247.58, GLP_HIGH * GLP_UNIT)), page = page)
}

glp_run <- function(args = commandArgs(TRUE)) {
  value <- function(key) sub(paste0("^--", key, "="), "", grep(paste0("^--", key, "=."), args, value = TRUE))
  if (length(value("output")) != 1L || !all(grepl("^--(output|tables)=.", args))) stop("Usage: cf453_gene_lipid_by_diet_panels.R --output=DIR [--tables=DIR]", call. = FALSE)
  from <- if (length(value("tables"))) value("tables") else GLP_TABLES
  tables <- lapply(stats::setNames(nm = c("zonation_t_all_genes", "selected_genes", "lipid_class_associations", "lipid_class_order", "network_links")),
    function(name) utils::read.csv(file.path(from, paste0(name, ".csv")), stringsAsFactors = FALSE))
  dir.create(value("output"), recursive = TRUE, showWarnings = FALSE)
  panels <- list(Figure6F = glp_selection(tables), Figure6G = glp_classes(tables), Figure6H = glp_network(tables, "SD"), Figure6I = glp_network(tables, "WD"))
  for (name in names(panels)) manuscript_panel_graphics(panels[[name]]$plot, file.path(value("output"), name),
    msp_page_mm(panels[[name]]$page[1L]), msp_page_mm(panels[[name]]$page[2L]), "transparent")
  message("Wrote Figures 6F to 6I to ", value("output"))
}

if (sys.nframe() == 0L) glp_run()
