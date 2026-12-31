# Figure 3 scatter pages, set by the reorder of 30 December 2026 (see msp_lipid_validation below).
# The in vitro scatter is Figure 3F and the two in vivo scatters are the two pages of Figure 3G:
# "3G" is the female page, which carries the letter, and "3G_male" its continuation. All three
# are drawn on one page size, so the three plots of the row are the same width and height
# (James, 30 December 2026: "make the three scatter plots on the 2nd row the same width").
if (!exists("MSP_FIG4_SCATTER_PAGE")) MSP_FIG4_SCATTER_PAGE <- list(
  "3F" = c(156, 218), "3G" = c(156, 218), "3G_male" = c(156, 218))
if (!exists("MSP_FIG4_SCATTER_YPAD")) MSP_FIG4_SCATTER_YPAD <- list(
  "3F" = -2, "3G" = 0, "3G_male" = 0)
# December MOFA and validation panels from Workflow 04, Workflow 07 and Workflow 11.
msp_mofa_variance <- function(model) {
  if (requireNamespace("rhdf5", quietly = TRUE)) {
    matrix <- rhdf5::h5read(model, "variance_explained/r2_per_factor/single_group")
    views <- as.character(rhdf5::h5read(model, "views/views"))
    samples <- as.character(rhdf5::h5read(model, "samples/single_group"))
    stopifnot(ncol(matrix) == length(views), !anyDuplicated(views), !anyDuplicated(samples))
    return(data.frame(view = rep(views, each = nrow(matrix)),
      factor = paste0("Factor", seq_len(nrow(matrix))), variance_percent = as.vector(matrix), n_samples = length(samples)))
  }
  python <- Sys.getenv("FCG_PANEL_PYTHON", "python3")
  script <- "scripts/reports/read_mofa_panel_source.py"
  text <- suppressWarnings(system2(python, c(shQuote(script), shQuote(model)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(text, "status"))) {
    stop("Figure 3A needs R rhdf5 or an FCG_PANEL_PYTHON interpreter with h5py.\n", paste(text, collapse = "\n"), call. = FALSE)
  }
  utils::read.csv(text = paste(text, collapse = "\n"))
}

# Figures 3A-C in the layout of the artwork. The three panels had been restyled by hand in Illustrator; since
# 23 December 2026 the script draws that artwork, so that they can be links like the other panels. Everything is
# placed in points from the top left of the Figure 3 artboard, so each number can be compared with FCGL_Fig3.ai.
# page = left, top, width and height of the link on the artboard, in whole points because Cairo cuts a page down to
# whole points. Panel letters and the line from 3A to 3B stay in Illustrator. bg is the page behind the panel: white,
# which hides whatever the link covers, unless something drawn in Illustrator has to show through it.
msp_artboard_panel <- function(layers, data, page, bg = "white") {
  stopifnot(length(page) == 4L, page[3:4] == round(page[3:4]))
  plot <- ggplot2::ggplot() + layers + ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::scale_alpha_identity() + ggplot2::scale_y_reverse() +
    ggplot2::coord_fixed(xlim = page[1L] + c(0, page[3L]), ylim = page[2L] + c(page[4L], 0), expand = FALSE) +
    ggplot2::theme_void(base_family = manuscript_panel_font) + ggplot2::theme(plot.margin = ggplot2::margin())
  mm <- ceiling(page[3:4] * 2540 / 72) / 100
  msp_panel(plot, data, mm[1L], mm[2L], bg = bg)
}

# Text on its baseline, straight lines, and arrows with a filled equilateral head whose tip is at xend, yend.
msp_text_pt <- function(x, y, label, size = 8, hjust = .5, angle = 0, ...) {
  ggplot2::annotate("text", x = x, y = y, label = label, size = size, size.unit = "pt", hjust = hjust, vjust = 0,
    angle = angle, family = manuscript_panel_font, ...)
}

# The same, for a line that carries a superscript or an italic word: ggtext markdown rather than
# plain text, drawn by gridtext so the exponent of a p value is raised and reduced rather than
# written inline. This is how Figure 6 already sets its p values (msp_p_markdown), and it is the
# only way to set one here: the Arial this repository renders with carries superscript one, two and
# three and NO other superscript digit and no superscript minus, so a value such as 8.8 x 10^-7
# written in Unicode superscripts comes out of cairo as tofu boxes.
#
# The box is drawn with no fill, no border and no padding, so the label occupies exactly the space
# plain text would and the vjust = 0 of msp_text_pt() still means the same thing.
msp_richtext_pt <- function(x, y, label, size = 8, hjust = .5, colour = "black", ...) {
  d <- data.frame(x = x, y = y, label = label, ink = colour, stringsAsFactors = FALSE)
  ggtext::geom_richtext(data = d,
    ggplot2::aes(x = x, y = y, label = label, colour = I(ink)), inherit.aes = FALSE,
    size = size / ggplot2::.pt, hjust = hjust, vjust = 0, family = manuscript_panel_font,
    fill = NA, label.colour = NA, label.padding = grid::unit(rep(0, 4L), "pt"),
    label.r = grid::unit(0, "pt"), ...)
}

msp_line_pt <- function(x, y, xend, yend, pt, ...) {
  ggplot2::annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = msp_pt_to_linewidth(pt), ...)
}

# A picture placed in artboard points, for the stock instrument photographs of the design schematics. These are
# drawn illustrations of particular machines; no script or data in this repository can produce them, so they are
# cropped out of that artwork at 1200 dpi with transparency and placed here at the position they occupy on
# the artboard. x and y are the top left corner, as everywhere else in these panels.
#
# The rows are NOT flipped. These pages are drawn with scale_y_reverse(), and the first version of this helper
# reversed the raster to cancel it, reasoning that annotation_raster lays its first row at ymin. That was wrong and
# shipped both pictures of the Cyp2c38 hetKO design cartoon upside down, rotated by 180 degrees. annotation_raster already resolves ymin and ymax through the scale, so the reversal mirrored them.
# Checked numerically rather than by eye, which is what missed it the first time: rendered against the source crop,
# the drawn picture now matches it and not its mirror.
msp_picture_pt <- function(file, x, y, width, height) {
  stopifnot("An instrument picture of a design schematic is missing" = file.exists(file))
  ggplot2::annotation_raster(grDevices::as.raster(png::readPNG(file)),
    xmin = x, xmax = x + width, ymin = y, ymax = y + height, interpolate = TRUE)
}

msp_arrow_pt <- function(x, y, xend, yend, pt, head, colour = "black") {
  d <- data.frame(x, y, xend, yend)
  along <- (d[c("xend", "yend")] - d[c("x", "y")]) / sqrt((d$xend - d$x)^2 + (d$yend - d$y)^2)
  depth <- head * sqrt(3) / 2
  base <- d[c("xend", "yend")] - along * depth
  corners <- data.frame(arrow = rep(seq_len(nrow(d)), 3L),
    x = c(d$xend, base$xend - along$yend * head / 2, base$xend + along$yend * head / 2),
    y = c(d$yend, base$yend + along$xend * head / 2, base$yend - along$xend * head / 2))
  # The line runs a little way into the head so that no gap shows between them.
  end <- base + along * depth / 6
  list(msp_line_pt(d$x, d$y, end$xend, end$yend, pt, colour = colour),
    ggplot2::geom_polygon(data = corners, ggplot2::aes(x, y, group = arrow), fill = colour))
}

# Female and male symbols as drawn on Figure 3, a circle and strokes, placed by the centre of the circle. The arrow
# is steeper and the cross bar longer than in msp_sex_symbol().
msp_gonad_symbol <- function(gonad, x, y) {
  female <- gonad == "Ovaries"
  radius <- if (female) 2.04 else 2.11
  strokes <- if (female) {
    data.frame(path = c(1, 1, 2, 2), x = x + c(0, 0, -2.26, 2.26), y = y + c(2.04, 6.09, 3.91, 3.91))
  } else {
    data.frame(path = c(1, 1, 2, 2, 2), x = x + c(.84, 2.5, -.09, 2.5, 3.2),
      y = y + c(-2.06, -5.62, -4.37, -5.62, -2.84))
  }
  width <- msp_linewidth(MSP_SEX_LINE_PT)
  list(ggplot2::geom_polygon(data = msp_ellipse(data.frame(x, y), radius, radius), ggplot2::aes(x, y), fill = NA,
      colour = GONADAL_COLORS[[gonad]], linewidth = width),
    ggplot2::geom_path(data = strokes, ggplot2::aes(x, y, group = path), colour = GONADAL_COLORS[[gonad]],
      linewidth = width, linejoin = "mitre"))
}

# Empty grid that stands for a gene-by-lipid correlation matrix (Figures 3A and 5B). x, y is its centre; positions
# and sizes are grid units, and plain numbers are shares of the space it is drawn in.
msp_matrix_icon <- function(x, y, width, height, columns, rows, line_pt = .3) {
  npc <- function(v) if (grid::is.unit(v)) v else grid::unit(v, "npc")
  across <- npc(x) + npc(width) * (seq(0, columns) / columns - .5)
  down <- npc(y) + npc(height) * (seq(0, rows) / rows - .5)
  ends <- function(at, n) rep(at, n + 1L)
  grid::segmentsGrob(
    x0 = grid::unit.c(across, ends(across[1L], rows)), x1 = grid::unit.c(across, ends(across[columns + 1L], rows)),
    y0 = grid::unit.c(ends(down[1L], columns), down), y1 = grid::unit.c(ends(down[rows + 1L], columns), down),
    gp = grid::gpar(lwd = line_pt * 96 / 72, lineend = "square"))
}

msp_mofa_factors <- function(io, paths) {
  d <- io$read(file.path(paths$mofa, "RNA/mofa_res_12factor.hdf5"), msp_mofa_variance, "MOFA variance")
  enrichment <- io$rdata(file.path(paths$mofa, "factor_analysis/factor_enrichment_gonadal.RData"), "factor_enrichment")
  views <- c(Hepatocytes = "Hep RNA", `Endothelial cells` = "End RNA", `Immune cells` = "Imm RNA",
    `Stellate cells` = "Ste RNA", Cholangiocytes = "Cho RNA", lipidomic = "Lipids")
  msp_require(d, c("variance_percent", "n_samples"), c("view", "factor"))
  msp_require(enrichment, c("r_squared", "p_value"), "factor")
  n <- unique(d$n_samples)
  stopifnot(length(n) == 1L, n > 2L, setequal(d$view, names(views)), setequal(d$factor, enrichment$factor),
    nrow(d) == length(views) * nrow(enrichment), all(is.finite(d$variance_percent) & d$variance_percent >= 0),
    all(enrichment$r_squared >= 0 & enrichment$r_squared < 1))
  factors <- rev(enrichment$factor[order(as.integer(sub("^Factor", "", enrichment$factor)))])
  # For a binary predictor with an intercept, this is the absolute t of the
  # saved gonadal enrichment fit; the two gonad indicators have opposite signs.
  enrichment$absolute_ULM <- sqrt((n - 2L) * enrichment$r_squared / (1 - enrichment$r_squared))
  enrichment$n_samples <- n
  stopifnot(all(abs(2 * stats::pt(-enrichment$absolute_ULM, df = n - 2L) - enrichment$p_value) < 1e-10))
  d$view <- factor(d$view, levels = names(views))
  d$factor <- factor(d$factor, levels = factors)
  # Drawing in the layout of the artwork: factor 1 on top, one row per factor across heatmap, arrow and bars.
  number <- function(factor) as.integer(sub("^Factor", "", factor))
  stopifnot("Figure 3A is laid out for factors 1 to 10" = setequal(number(enrichment$factor), 1:10),
    "A bar of Figure 3A is longer than its axis" = max(enrichment$absolute_ULM) < 38.12)
  tile <- c(16.863, 13.576)
  column_x <- 42.31 + tile[1L] * (seq_along(views) - .5)
  row_y <- 72.92 + tile[2L] * (1:10 - .5)
  # The artwork set the heatmap, the arrows, the factor boxes, their numbers and the bars as five separate
  # columns of objects, so each kept its own row pitch when placed: 13.576 pt for the heatmap and the boxes, 13.520 for
  # the arrows, 13.546 for the numbers and 13.542 for the bars. Measured from FCGL_Fig3.ai; a single pitch leaves a
  # row up to 0.45 pt from the artwork. Each is the centre of the object, except number_y, which is a text baseline.
  arrow_y <- 80.33 + 13.52 * (0:9)
  box_y <- 79.79 + 13.5756 * (0:9)
  number_y <- 82.758 + 13.5456 * (0:9)
  bar_y <- 80.475 + 13.542 * (0:9)
  ink <- scales::gradient_n_pal(c("white", "grey70", "black"),
    scales::rescale(c(min(d$variance_percent), stats::median(d$variance_percent), max(d$variance_percent))))
  shade <- function(percent) ink(scales::rescale(percent, from = range(d$variance_percent)))
  heat <- data.frame(x = column_x[as.integer(d$view)], y = row_y[number(d$factor)], fill = shade(d$variance_percent))
  # Colour key from the highest whole ten down to 0; every step reaches to the bottom, so no seams show between them.
  key_top <- 10 * floor(max(d$variance_percent) / 10)
  key <- data.frame(top = seq(166.15, 206.06, length.out = 101L)[-101L],
    fill = shade(seq(key_top, 0, length.out = 100L)))
  bars <- data.frame(y = bar_y[number(enrichment$factor)], end = 180.78 + 2.184 * enrichment$absolute_ULM)
  bar <- function(gonad, top) ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = 180.78, xmax = end, ymin = y + top,
    ymax = y + top + 4.5), fill = GONADAL_COLORS[[gonad]], colour = "black", linewidth = msp_pt_to_linewidth(.305))
  ticks <- c(0, 10, 20, 30)
  tick_x <- 180.78 + 2.184 * ticks
  page <- c(16, 17.5, 249, 192)
  matrix_icon <- msp_matrix_icon((232.45 - page[1L]) / page[3L], 1 - (140.58 - page[2L]) / page[4L], 48.1 / page[3L],
    44.87 / page[4L], columns = 10, rows = 6, line_pt = .313)
  # In the artwork the ninth and tenth column lines of the icon were left in front of the white box, so they cross
  # the end of "Correlation" while the other seven are hidden. Drawn again here, so the link matches the artwork.
  over_box <- 232.45 + 4.81 * c(3, 4)
  layers <- list(
    msp_text_pt(152.65, 25.05, "MULTICELLULAR FACTOR ANALYSIS", 9),
    # Variance explained per view and factor
    ggplot2::geom_tile(data = heat, ggplot2::aes(x, y, fill = fill), width = tile[1L], height = tile[2L],
      colour = "black", linewidth = msp_pt_to_linewidth(.2)),
    msp_text_pt(column_x + 2.42, 70.62, views, hjust = 0, angle = 90, fontface = c("bold", rep("plain", 4L), "bold")),
    ggplot2::geom_rect(data = key, ggplot2::aes(xmin = 28.08, xmax = 35.91, ymin = top, ymax = 206.06, fill = fill)),
    msp_text_pt(28.08, 163.2, "R\u00b2", hjust = 0),
    msp_text_pt(26.53, c(171.97, 208.51), c(key_top, 0), hjust = 1),
    # Factor numbers
    # In the artwork these arrows are black under one 70% group opacity, which is grey30 on white. Drawn as grey30,
    # so that the short overlap where the shaft runs into the head does not darken, as it would with a per-object alpha.
    msp_arrow_pt(148.47, arrow_y, 162.06, arrow_y, .4, 1.99, "grey30"),
    msp_text_pt(174.84, 70.63, "Factor", hjust = 0, angle = 90),
    ggplot2::annotate("rect", xmin = 166.64, xmax = 177.32, ymin = box_y - 5.795, ymax = box_y + 5.795, fill = NA,
      colour = "black", linewidth = msp_pt_to_linewidth(.5)),
    msp_text_pt(171.98, number_y, 1:10),
    # Gonadal enrichment: the two indicators share one |t|, ovaries above testes
    bar("Ovaries", -5.635), bar("Testes", 1.135),
    msp_line_pt(180.78, 71.83, 264.04, 71.83, .305),
    msp_line_pt(tick_x, 71.83, tick_x, 70.33, .305), msp_text_pt(tick_x, 68.58, ticks),
    msp_text_pt(222.4, 58.2, "Gonad enrichment"),
    msp_gonad_symbol("Ovaries", 218.34, 44.69), msp_gonad_symbol("Testes", 225.3, 48.56),
    # How the network of Figure 3B is made from the correlations. The two shafts were 0.6 pt, measured
    # in the artwork, until 27 December 2026, when James asked that connector arrows be one thickness
    # across every figure; they are 0.4 pt now, as every other flow arrow in the paper is. Only the
    # shaft changed - these two keep the artwork's own 5.98 pt arrowhead, which is not a flow head.
    msp_arrow_pt(232.45, 89.64, 232.45, 104.5, .4, 5.98),
    msp_text_pt(232.45, 112.8, "gene"), msp_text_pt(203.36, 141.08, "lipid", angle = 90),
    ggplot2::annotation_custom(matrix_icon),
    ggplot2::annotate("rect", xmin = 212.05, xmax = 252.74, ymin = 127.98, ymax = 153.19, fill = "white", alpha = .8),
    msp_line_pt(over_box, 118.145, over_box, 163.015, .313),
    msp_text_pt(232.45, c(137.95, 147.55), c("Correlation", "matrix")),
    msp_arrow_pt(232.45, 165.94, 232.45, 180.96, .4, 5.98),
    msp_text_pt(232.45, c(189.86, 199.46), c("Top 3 correlated", "genes per lipid")))
  msp_artboard_panel(layers, list(variance = d, gonadal_enrichment = enrichment), page)
}

msp_cytoscape_full_layout <- function(session) {
  members <- utils::unzip(session, list = TRUE)$Name
  stem <- "hepatocyte_TF_gene_lipid_network_full_SIF\\.csv\\.xgmml$"
  read_xgmml <- function(prefix) {
    member <- grep(paste0(prefix, stem), members, value = TRUE)
    if (length(member) != 1L) stop("Expected one full-network Cytoscape member matching ", prefix)
    input <- unz(session, member, open = "rb")
    on.exit(close(input))
    xml2::xml_ns_strip(xml2::read_xml(input))
  }
  view <- read_xgmml("/views/[0-9]+-[0-9]+-")
  network_id <- xml2::xml_attr(view, "cy:networkId", ns = c(cy = "http://www.cytoscape.org"))
  stopifnot(!is.na(network_id), grepl("^[0-9]+$", network_id))
  network <- read_xgmml("/networks/[0-9]+-")
  graph <- xml2::xml_find_all(network, sprintf(".//graph[@id='%s']", network_id))
  stopifnot(length(graph) == 1L)
  nodes <- xml2::xml_find_all(graph, "./node")
  ids <- xml2::xml_attr(nodes, "id")
  labels <- xml2::xml_attr(nodes, "label")
  points <- xml2::xml_find_all(view, "./node")
  point_ids <- xml2::xml_attr(points, "cy:nodeId", ns = c(cy = "http://www.cytoscape.org"))
  at <- match(point_ids, ids)
  stopifnot(!anyDuplicated(ids), !anyDuplicated(labels), !anyDuplicated(point_ids),
    setequal(point_ids, ids), identical(labels[at], xml2::xml_attr(points, "label")))
  xy <- xml2::xml_find_first(points, "./graphics")
  edges <- xml2::xml_find_all(graph, "./edge")
  list(nodes = data.frame(node = labels[at],
      cytoscape_x = as.numeric(xml2::xml_attr(xy, "x")),
      cytoscape_y = as.numeric(xml2::xml_attr(xy, "y"))),
    edges = data.frame(node1 = labels[match(xml2::xml_attr(edges, "source"), ids)],
      node2 = labels[match(xml2::xml_attr(edges, "target"), ids)]))
}

msp_network_tables <- function(io, paths) {
  edges <- io$csv(file.path(paths$mofa_tables, "TableS8_sparse_gene_lipid_TF_edges.csv"))
  nodes <- io$csv(file.path(paths$mofa, "networks/hepatocyte_TF_gene_lipid_network_full_ATT.csv"))
  t <- io$csv(file.path(paths$lipid_tables, "TableS1_FCG_lipids_as_run.csv"))
  msp_require(edges, "mor", c("node1", "node2"))
  msp_require(nodes, c("type", "weight"), "node")
  msp_require(t, "Testes vs Ovaries_tval", "ID")
  stopifnot(setequal(nodes$node, c(edges$node1, edges$node2)), all(is.finite(edges$mor) & abs(edges$mor) <= 1))
  lipids <- nodes$type == "lipid"
  nodes$gonadal_t <- t[["Testes vs Ovaries_tval"]][match(nodes$node, t$ID)]
  stopifnot(all(is.finite(nodes$weight)), all(sign(nodes$weight[lipids]) == sign(nodes$gonadal_t[lipids])))
  nodes$bias <- ifelse(ifelse(lipids, nodes$gonadal_t, nodes$weight) > 0, "Testes", "Ovaries")
  nodes$fill <- unname(GONADAL_COLORS[nodes$bias])
  # Edge opacity as in the artwork of Figures 2G and old 3C (its positive end was 216, not 255; 23 December 2026).
  edges$opacity <- stats::approx(c(-.9403, .0032, .9467), c(133, 194, 216) / 255, edges$mor, rule = 2)$y
  list(nodes = nodes, edges = edges)
}

# A node without a drawn position goes to the free spot that comes closest to 7 pt from each of its neighbours, about
# the length of the outer edges in the artwork; between similar spots the one further from the centre wins, so that
# single nodes point outwards. Free means within the outline of the drawn network and clear of every other node and of
# `taken`. Five rounds, because new nodes can be linked to each other.
msp_place_new_nodes <- function(nodes, edges, taken, edge_length = 7, clearance = 1.5) {
  half <- list(x = nodes$width / 2, y = nodes$height / 2)
  spots_along <- function(axis, i) {
    outline <- range(nodes[[axis]] - half[[axis]], nodes[[axis]] + half[[axis]], na.rm = TRUE)
    seq(outline[1L] + half[[axis]][i], outline[2L] - half[[axis]][i], by = .5)
  }
  centre <- colMeans(nodes[c("x", "y")], na.rm = TRUE)
  for (i in rep(which(is.na(nodes$x)), 5L)) {
    partners <- c(edges$node2[edges$node1 == nodes$node[i]], edges$node1[edges$node2 == nodes$node[i]])
    near <- which(nodes$node %in% partners & !is.na(nodes$x))
    if (!length(near)) next
    spots <- expand.grid(x = spots_along("x", i), y = spots_along("y", i))
    distance <- function(x, y) sqrt(outer(spots$x, x, `-`)^2 + outer(spots$y, y, `-`)^2)
    others <- rbind(taken, nodes[-i, names(taken)])
    others <- others[!is.na(others$x), ]
    free <- Reduce(`&`, Map(function(x, y, width, height) {
      abs(spots$x - x) >= width / 2 + half$x[i] + clearance | abs(spots$y - y) >= height / 2 + half$y[i] + clearance
    }, others$x, others$y, others$width, others$height))
    stopifnot(any(free))
    cost <- rowSums(abs(distance(nodes$x[near], nodes$y[near]) - edge_length)) - distance(centre[1L], centre[2L])[, 1L] / 2
    nodes[i, c("x", "y")] <- spots[free, ][which.min(cost[free]), ]
  }
  stopifnot(!anyNA(nodes$x))
  nodes
}

msp_species_network <- function(io, paths) {
  network <- msp_network_tables(io, paths)
  nodes <- network$nodes
  edges <- network$edges
  # This network was laid out by hand in Cytoscape and no saved session holds that view. The table gives the centre
  # of the nodes in FCGL_Fig3.ai, named by matching shape, colour, neighbours and edge opacity to the networks in
  # cor_networks_MOFA.cys. It also keeps drawn nodes that have since left the network. A node without a row is placed
  # below; a row added to the table puts it anywhere else.
  layout <- io$csv("support/Fig3B_network_layout.csv")
  msp_require(layout, c("x_pt", "y_pt"), "node")
  shape <- data.frame(width = c(7.6, 3.995, 3.605), height = c(1.22, 1.775, 1.386), edge_gap = c(.08, .08, .25),
    row.names = c("lipid", "enzyme", "TF"))
  stopifnot(all(nodes$type %in% row.names(shape)))
  loc <- match(nodes$node, layout$node)
  nodes <- cbind(nodes, shape[nodes$type, ], x = layout$x_pt[loc], y = layout$y_pt[loc],
    position = ifelse(is.na(loc), "beside its neighbours", "artwork"))
  arrow <- data.frame(x = 340.2, y = 39.68, width = 28, height = 4)
  nodes <- msp_place_new_nodes(nodes, edges, arrow)
  page <- c(326.3, 6.2, 199, 55)  # the lower edge meets the page of Figure 3C
  stopifnot(!anyDuplicated(nodes[c("x", "y")]),
    all(abs(nodes$x - page[1L] - page[3L] / 2) + nodes$width / 2 < page[3L] / 2),
    all(abs(nodes$y - page[2L] - page[4L] / 2) + nodes$height / 2 < page[4L] / 2))
  message(sprintf("3B: %d of %d nodes at their drawn position, %d placed beside their neighbours (%s); %d edges",
    sum(!is.na(loc)), nrow(nodes), sum(is.na(loc)), paste(nodes$node[is.na(loc)], collapse = ", "), nrow(edges)))
  # Edges run from centre to centre and stop just outside the node, as Cytoscape drew them.
  leave <- function(from, to) {
    dx <- nodes$x[to] - nodes$x[from]
    dy <- nodes$y[to] - nodes$y[from]
    a <- nodes$width[from] / 2 + nodes$edge_gap[from]
    b <- nodes$height[from] / 2 + nodes$edge_gap[from]
    share <- ifelse(nodes$type[from] == "lipid", pmin(a / abs(dx), b / abs(dy)), 1 / sqrt((dx / a)^2 + (dy / b)^2))
    list(x = nodes$x[from] + share * dx, y = nodes$y[from] + share * dy)
  }
  start <- match(edges$node1, nodes$node)
  dest <- match(edges$node2, nodes$node)
  stopifnot(!anyNA(start), !anyNA(dest))
  edges[c("x", "y")] <- leave(start, dest)
  edges[c("xend", "yend")] <- leave(dest, start)
  boxes <- msp_round_box(nodes[nodes$type == "lipid", ], shape["lipid", "width"], shape["lipid", "height"], .153)
  ellipses <- lapply(c("enzyme", "TF"), function(type) msp_ellipse(nodes[nodes$type == type, ],
    shape[type, "width"] / 2, shape[type, "height"] / 2))
  shapes <- do.call(rbind, lapply(c(list(boxes), ellipses), `[`, c("node", "fill", "x", "y")))
  thin <- msp_pt_to_linewidth(.2)
  layers <- list(
    ggplot2::geom_segment(data = edges, ggplot2::aes(x, y, xend = xend, yend = yend, alpha = opacity),
      linewidth = thin),
    # The fill covers the inner half of the outline, as in the artwork.
    ggplot2::geom_polygon(data = shapes, ggplot2::aes(x, y, group = node), fill = NA, colour = "#666666",
      linewidth = thin),
    ggplot2::geom_polygon(data = shapes, ggplot2::aes(x, y, group = node, fill = fill)),
    msp_text_pt(477.56, c(20.59, 31.39), c("FULL SPECIES-LEVEL", "NETWORK"), 9),
    # The end of the line from Figure 3A, and the line on to the frame of Figure 3C
    msp_arrow_pt(288.78, 39.68, 354.17, 39.68, .4, 3.98),
    ggplot2::annotate("path", x = c(418.86, 524.83, 524.83), y = c(39.68, 39.68, 61.42),
      linewidth = msp_pt_to_linewidth(.4), linejoin = "mitre"))
  msp_artboard_panel(layers, list(nodes = nodes, edges = edges), page)
}

# The yellow of the sphingolipid border in Figure 3C, which marks the ceramides more plainly than the
# earlier highlight did. Yellow is free to take this job: Figure 3 is drawn in the gonadal red and blue, grey,
# black and white and in nothing else, so a yellow border cannot be read as a value on either scale.
# #FFBC00 since later the same evening, a slightly lighter shade and one
# step up from the #E0A500 drawn first: the same hue (H 44) at the same full saturation, taken to
# full value. The earlier reasoning against a lighter yellow -- that it loses weight against white
# paper -- was made when the border was a band sitting OUTSIDE the tile, with white on both sides of
# it. The border now runs on the tile's own edge, with saturated red or blue inside it, so the
# brighter yellow gains contrast on the inner side and loses almost none on the outer.
MSP_SPHINGOLIPID_BORDER <- "#FFBC00"

msp_cyp_subnetwork <- function(io, paths) {
  network <- msp_network_tables(io, paths)
  genes <- c("Cyp2d9", "Cyp2c38", "Cyp2b13", "Cyp2b9")
  chosen <- c("PS(20:0_22:6)", "FA(15:2)", "Cer(18:0;O2/24:4)", "ST(29:2;O;S)", "TG(16:0_15:2_22:6)",
    "PG(18:1_15:2)", "DG(22:0_22:6)", "HexCer(18:1;O2/18:0)", "FA(15:2;O)", "SHexCer(34:2;O2)")
  loc <- match(c(genes, chosen), network$nodes$node)
  stopifnot(!anyNA(loc))
  nodes <- network$nodes[loc, ]
  nodes$x <- c(373.57, 421.79, 472.36, 521.54, c(350.25, 414.78, 479.27, 543.66)[c(1:4, 1:4, 2:3)])
  nodes$y <- c(rep(106.79, 4L), rep(c(143.97, 167.59, 190.84), c(4L, 4L, 2L)))
  nodes$label <- nodes$node
  split_labels <- c("Cer(18:0;O2/\n24:4)", "TG(16:0_15:2_\n22:6)", "HexCer(18:1;\nO2/18:0)", "SHexCer(34:2;\nO2)")
  nodes$label[match(chosen[c(3, 5, 8, 10)], nodes$node)] <- split_labels
  edges <- subset(network$edges, node1 %in% chosen & node2 %in% genes)
  stopifnot(nrow(edges) > 0L)
  # Edges fan out from the foot of the gene and end just inside the top of the lipid box, hidden under both.
  start <- match(edges$node1, chosen)
  edges$x <- c(349.83, 414.78, 479.98, 541.81, 350.25, 414.78, 479.27, 543.55, 412.62, 478)[start]
  edges$y <- c(rep(135.75, 4L), 159.92, 160.77, 160.77, 159.92, 183.96, 183.96)[start]
  edges$xend <- c(373.57, 421.79, 472.99, 522.49)[match(edges$node2, genes)]
  edges$yend <- 116.03
  gene_nodes <- nodes[seq_along(genes), ]
  lipid_nodes <- nodes[-seq_along(genes), ]
  # 24 December 2026. The two perturbations of the hepatocytes have to be readable against this panel: the Cyp2c38
  # knockdown is obvious here, the applied ceramide is not, because it is not clearly shown in this
  # panel. So the
  # sphingolipids among the ten lipids drawn here are marked. The marking was a second black outline
  # inside the tile, which was invisible once the panel was printed. That became a yellow band
  # outside the tile, in addition to the thin black
  # outline every tile carries, which was still too subtle and read as two separate things. So the yellow is now the
  # OUTLINE of the three marked tiles rather than a ring around them -- the same rounded rectangle the
  # tile itself is drawn on, stroked yellow and heavily enough to cover the 0.2 pt black beneath it.
  # A tile with a yellow border reads as one of a kind; a tile with a black border and a yellow
  # necklace read as two things. No node, edge or coordinate moves. Red and blue stay untouched, because they
  # carry the Workflow 03 gonadal t on the lipids and the Factor 1 direction on the genes and TFs in
  # 3B and 3C alike. It marks a class, not a chain: three of the ten lipids here are sphingolipids,
  # which is a minority of the excerpt, and no C22 ceramide edges Cyp2c38 anywhere in the network --
  # its ceramides are 17:0, 18:0, 24:4, 24:5, 26:4 and 26:5. The C22 chain comes from the FCG mice
  # (Figures 3J and S7D), never from the network.
  sphingo <- grepl("Cer", harmonised_lipid_class(lipid_nodes$node), fixed = TRUE) |
    harmonised_lipid_class(lipid_nodes$node) %in% c("SM", "SPB", "SPBP")
  # The border has to be the panel's sphingolipids and all of them, so a changed network cannot leave
  # one unmarked or mark something that is not one.
  stopifnot("The bordered nodes are not exactly the sphingolipids of the Figure 3C excerpt" =
    setequal(lipid_nodes$node[sphingo],
      c("Cer(18:0;O2/24:4)", "HexCer(18:1;O2/18:0)", "SHexCer(34:2;O2)")))
  # The tile of the artwork, and the weight of the border the marked ones are outlined in. The border
  # is stroked on the tile's own rounded rectangle, so it is centred on the tile edge and only
  # border / 2 of it falls outside. 1.4 pt: heavy enough to bury the 0.2 pt black outline underneath
  # it (0.7 pt of cover a side against 0.1 pt) and to survive anti-aliasing at the size the panel
  # prints, which is what made the 1 pt band look see-through. Half of it falling inward eats 0.7 pt
  # off a 21.56 pt tile, nowhere near the white species name.
  # Half the stroke is what has to fit the space the artwork leaves between tiles -- 1.69 pt between
  # rows at their closest, 1.91 pt between columns -- so assert on border / 2 and not on the whole
  # width, as was right when the band sat wholly outside. The assertion stays, so a layout change
  # that packs the tiles tighter fails here instead of printing one node's border over its neighbour.
  tile <- c(width = 62.59, height = 21.56, radius = 1.9)
  border <- 1.4
  neighbours <- subset(expand.grid(marked = which(sphingo), other = seq_len(nrow(lipid_nodes))),
    marked != other)
  clear <- pmax(abs(lipid_nodes$x[neighbours$marked] - lipid_nodes$x[neighbours$other]) - tile[["width"]],
    abs(lipid_nodes$y[neighbours$marked] - lipid_nodes$y[neighbours$other]) - tile[["height"]])
  stopifnot("A Figure 3C sphingolipid border would reach a neighbouring tile" = min(clear) > border / 2)
  lines <- strsplit(lipid_nodes$label, "\n", fixed = TRUE)
  baseline <- lapply(lengths(lines), function(n) if (n == 1L) 2.13 else c(-2.66, 6.94))
  lipid_names <- data.frame(x = rep(lipid_nodes$x, lengths(lines)), y = rep(lipid_nodes$y, lengths(lines)) + unlist(baseline),
    label = unlist(lines))
  layers <- list(
    # 0.2 pt, the house weight for a rule, since 25 December 2026: it was 0.3 pt and read heavy beside
    # the 0.2 pt tile outlines inside it, the same fault as in Figures 4I and 4J.
    ggplot2::annotate("polygon", x = c(310.13, 310.13, 451.3, 451.3, 598.36, 598.36), fill = NA, colour = "black",
      y = c(208.73, 74.15, 74.15, 61.42, 61.42, 208.73), linewidth = msp_pt_to_linewidth(.2), linejoin = "mitre"),
    msp_text_pt(524.84, 72.84, "CYP SUBNETWORK", 9),
    ggplot2::geom_segment(data = edges, ggplot2::aes(x, y, xend = xend, yend = yend, alpha = opacity),
      linewidth = msp_pt_to_linewidth(.8)),
    ggplot2::geom_polygon(data = msp_ellipse(gene_nodes, 23.52, 10.45), ggplot2::aes(x, y, group = node, fill = fill)),
    ggplot2::geom_polygon(data = msp_round_box(lipid_nodes, tile[["width"]], tile[["height"]], tile[["radius"]]),
      ggplot2::aes(x, y, group = node, fill = fill), colour = "black", linewidth = msp_pt_to_linewidth(.2)),
    # The sphingolipid border goes in AFTER the tiles, on the tile's own geometry, so it covers the
    # 0.2 pt black outline those three were given with every other tile: that is what makes it the
    # tile's border rather than a second ring around it. Drawing it here also settles what looked like
    # transparency. The band it replaces went in first, under everything, so that the network edges
    # would cross it rather than be cut by it -- but 0.8 pt black edges running over a yellow line is
    # precisely what made the yellow look see-through at print size. The tiles already sit above the
    # edges, so on the tile edge nothing crosses the yellow and there is nothing left to see through.
    ggplot2::geom_polygon(data = msp_round_box(lipid_nodes[sphingo, ], tile[["width"]], tile[["height"]],
      tile[["radius"]]), ggplot2::aes(x, y, group = node), fill = NA,
      colour = MSP_SPHINGOLIPID_BORDER, linewidth = msp_pt_to_linewidth(border)),
    msp_text_pt(gene_nodes$x, gene_nodes$y + 2.14, gene_nodes$node, colour = "white", fontface = "italic"),
    msp_text_pt(lipid_names$x, lipid_names$y, lipid_names$label, colour = "white"),
    msp_line_pt(583.39, c(92.69, 133.1), 583.39, c(120.87, 202.01), 1),
    msp_text_pt(587.21, c(106.78, 167.55), c("Genes", "Lipids"), angle = 270),
    msp_gonad_symbol("Testes", 335, 193.66), msp_text_pt(338.19, 195.29, "-biased", 9, hjust = 0),
    msp_gonad_symbol("Ovaries", 528.36, 190.05), msp_text_pt(531.59, 195.29, "-biased", 9, hjust = 0))
  nodes$sphingolipid_border <- c(rep(FALSE, length(genes)), sphingo)
  msp_artboard_panel(layers, list(nodes = nodes, edges = edges), c(309.7, 61.2, 289, 148))
}

# Printed width of each label, in inches, measured with the panel's own font on a cairo device, as
# msp_place_labels() in saved_panels_common.R measures the labels it places, so that a label can be
# compared with the shape it has to fit. msp_type_rules() clamps every panel's type into MSP_TEXT_PT,
# so `size` is the size that reaches the page, not the size the layer asks for.
msp_label_width_in <- function(labels, size = MSP_TEXT_PT[1L], face = "plain") {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = 10, height = 10)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  })
  gp <- grid::gpar(fontfamily = manuscript_panel_font, fontsize = size, fontface = face)
  vapply(labels, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE), 0)
}

# A lipid species name that is wider than its tile goes on two lines, broken after the separator that
# leaves the two halves closest in length. This is how Figure 3C already fits the long names into its
# boxes (its split_labels), and it keeps the name white inside the tile instead of running it out onto
# the page. Names that fit are left on one line.
msp_wrap_species <- function(labels, fits) {
  vapply(seq_along(labels), function(i) {
    if (fits[i]) return(labels[i])
    at <- unlist(gregexpr("[_/;(]", labels[i]))
    at <- at[at > 0]
    stopifnot("A long S9A species name has nowhere to break" = length(at) > 0)
    best <- at[which.min(abs(at - (nchar(labels[i]) - at)))]
    paste(substr(labels[i], 1L, best), substr(labels[i], best + 1L, nchar(labels[i])), sep = "\n")
  }, "")
}

# Free places for the nodes of one layer of Figure S9A, whose saved positions are closer together than the
# nodes are wide. The layer has fixed rows (`rows`, their heights on the page). The node with the most
# neighbours too close to it goes first, and each takes the free place nearest its saved position, at least
# `gap` from every node placed before it. Nothing is random; ties go by name.
msp_spread_nodes <- function(nodes, rows, gap, left, right) {
  close <- abs(outer(nodes$x, nodes$x, `-`)) < outer(nodes$width, nodes$width, `+`) / 2 + gap &
    abs(outer(nodes$y, nodes$y, `-`)) < outer(nodes$height, nodes$height, `+`) / 2 + gap
  placed <- integer()
  for (i in order(-rowSums(close), nodes$node)) {
    spots <- expand.grid(x = seq(left + nodes$width[i] / 2, right - nodes$width[i] / 2, by = .5), y = rows)
    free <- rep(TRUE, nrow(spots))
    for (j in placed) free <- free & (abs(spots$x - nodes$x[j]) >= (nodes$width[i] + nodes$width[j]) / 2 + gap |
      abs(spots$y - nodes$y[j]) >= (nodes$height[i] + nodes$height[j]) / 2 + gap)
    stopifnot("A node of Figure S9A has nowhere free to go" = any(free))
    spots <- spots[free, ]
    nodes[i, c("x", "y")] <- spots[which.min((spots$x - nodes$x[i])^2 + (spots$y - nodes$y[i])^2), ]
    placed <- c(placed, i)
  }
  nodes
}

# An edge that runs behind an ellipse it does not belong to reads as an edge of that ellipse. Move the TFs and
# genes of Figure S9A one at a time, along the rows of their own layer, to the free place that hides the fewest
# edges; `reach` points from the saved position weigh as much as one hidden edge, so the saved arrangement
# holds. Every move lowers the total, so this ends, and it has no random part.
msp_uncover_edges <- function(nodes, start, dest, rows, gap, left, right, reach = 25, sweeps = 20L) {
  free_nodes <- which(nodes$type != "lipid")
  home <- nodes[c("x", "y")]
  # Whether the lines from (x1, y1) to (x2, y2) cross the ellipses centred on (x, y).
  crosses <- function(x1, y1, x2, y2, x, y, width, height) {
    ax <- (x1 - x) / (width / 2)
    ay <- (y1 - y) / (height / 2)
    dx <- (x2 - x1) / (width / 2)
    dy <- (y2 - y1) / (height / 2)
    along <- pmin(pmax(-(ax * dx + ay * dy) / (dx^2 + dy^2), 0), 1)
    (ax + along * dx)^2 + (ay + along * dy)^2 < 1
  }
  for (sweep in seq_len(sweeps)) {
    moved <- FALSE
    for (i in free_nodes) {
      others <- setdiff(free_nodes, i)
      spots <- expand.grid(x = seq(left + nodes$width[i] / 2, right - nodes$width[i] / 2, by = 3), y = rows[[nodes$type[i]]])
      spots <- rbind(nodes[i, c("x", "y")], spots[abs(spots$x - home$x[i]) < 3 * reach, ])
      for (j in others) spots <- spots[abs(spots$x - nodes$x[j]) >= (nodes$width[i] + nodes$width[j]) / 2 + gap - 1e-6 |
        abs(spots$y - nodes$y[j]) >= (nodes$height[i] + nodes$height[j]) / 2 + gap - 1e-6, ]
      mine <- start == i | dest == i
      partner <- ifelse(start == i, dest, start)[mine]
      behind_others <- expand.grid(partner = partner, other = others)
      behind_others <- behind_others[behind_others$partner != behind_others$other, ]
      cost <- vapply(seq_len(nrow(spots)), function(s) {
        x <- spots$x[s]
        y <- spots$y[s]
        sum(crosses(x, y, nodes$x[behind_others$partner], nodes$y[behind_others$partner], nodes$x[behind_others$other],
          nodes$y[behind_others$other], nodes$width[behind_others$other], nodes$height[behind_others$other])) +
          sum(crosses(nodes$x[start[!mine]], nodes$y[start[!mine]], nodes$x[dest[!mine]], nodes$y[dest[!mine]], x, y,
            nodes$width[i], nodes$height[i])) + ((x - home$x[i])^2 + (y - home$y[i])^2) / reach^2
      }, 0)
      if (min(cost) < cost[1L] - 1e-6) {
        nodes[i, c("x", "y")] <- spots[which.min(cost), ]
        moved <- TRUE
      }
    }
    if (!moved) break
  }
  nodes
}

msp_full_network <- function(io, paths) {
  network <- msp_network_tables(io, paths)
  nodes <- network$nodes
  edges <- network$edges
  lipids <- nodes$type == "lipid"
  tfs <- nodes$type == "TF"
  layout <- io$read(file.path(paths$mofa, "networks/cor_networks_MOFA.cys"),
    msp_cytoscape_full_layout, "full Cytoscape network view")
  loc <- match(nodes$node, layout$nodes$node)
  edge_key <- function(df) paste(pmin(df$node1, df$node2), pmax(df$node1, df$node2), sep = "\t")
  # The session was laid out for the 112-node network of the 1,254-lipid matrix. The network of the
  # deduplicated matrix (98 nodes) has no node outside it, so every node starts from its saved position;
  # the edges are drawn from the released table (22 December 2026).
  stopifnot(!anyNA(loc), !anyDuplicated(edge_key(edges)))
  message(sprintf("S9A: %d of %d saved nodes; %d edges, %d also in the saved session", nrow(nodes),
    nrow(layout$nodes), nrow(edges), sum(edge_key(edges) %in% edge_key(layout$edges))))
  nodes$cytoscape_x <- layout$nodes$cytoscape_x[loc]
  nodes$cytoscape_y <- layout$nodes$cytoscape_y[loc]
  stopifnot(all(is.finite(nodes$cytoscape_x)), all(is.finite(nodes$cytoscape_y)))
  # Everything below is in printed points, y upwards. Nodes are twice as big and never on
  # top of each other, wider and with smaller gaps between the three layers if that needs room, and TFs told
  # from genes by a border. The page is 180 mm wide and stays 368 pt high, because Figure S9 with S9B and S9C under
  # it is then 839.5 pt, just inside a 297 mm sheet.
  page <- c(width = 510, height = 368)
  # The ellipses are twice as wide and twice as high as the 14.83 x 8.21 pt they were, which is enough to hold
  # the names. The species tiles are twice their former 43.2 x 14.04 pt in area (x sqrt(2) each way): at twice
  # the width and height, 54 of them take five columns and eleven rows, 309 of the 368 pt, and the four rows of
  # ellipses that TFs and genes need at least do not fit in the rest.
  ellipse <- 2 * 2 * 72 * c(width = .103, height = .057)
  tile <- sqrt(2) * 72 * c(width = .60, height = .195)
  tf_border <- .9
  nodes$width <- ifelse(lipids, tile[["width"]], ellipse[["width"]] + ifelse(tfs, tf_border, 0))
  nodes$height <- ifelse(lipids, tile[["height"]], ellipse[["height"]] + ifelse(tfs, tf_border, 0))
  # Species in rows, in the order of the saved lipid cluster; a last row that is not full is centred.
  nodes$x <- nodes$y <- NA_real_
  n_cols <- 8L
  tile_gap <- 2.4
  edge <- 1
  lipid_order <- which(lipids)[order(-nodes$cytoscape_y[lipids], nodes$cytoscape_x[lipids])]
  lipid_rows <- split(lipid_order, (seq_along(lipid_order) - 1L) %/% n_cols)
  pitch <- (page[["width"]] - 2 * edge - tile[["width"]]) / (n_cols - 1L)
  for (row in seq_along(lipid_rows)) {
    ids <- lipid_rows[[row]]
    ids <- ids[order(nodes$cytoscape_x[ids])]
    nodes$x[ids] <- page[["width"]] / 2 + (seq_along(ids) - (length(ids) + 1) / 2) * pitch
    nodes$y[ids] <- edge + tile[["height"]] / 2 + (row - 1L) * (tile[["height"]] + tile_gap)
  }
  # TFs and genes keep their saved arrangement, stretched to the page and to one band each, and are then moved
  # only as far as the bigger ellipses need.
  grid_top <- max(nodes$y[lipids]) + tile[["height"]] / 2
  node_gap <- 3
  bands <- list(TF = c(page[["height"]] - 86, page[["height"]] - edge), enzyme = grid_top + c(26, 94))
  n_rows <- c(TF = 4L, enzyme = 3L)
  rows <- list()
  across <- range(nodes$cytoscape_x[!lipids])
  for (band in names(bands)) {
    ids <- which(if (band == "TF") tfs else !lipids & !tfs)
    size <- c(max(nodes$width[ids]), max(nodes$height[ids])) / 2
    nodes$x[ids] <- scales::rescale(nodes$cytoscape_x[ids], c(edge + size[1L], page[["width"]] - edge - size[1L]), across)
    # Cytoscape's y-axis increases downwards.
    nodes$y[ids] <- scales::rescale(-nodes$cytoscape_y[ids], bands[[band]] + c(1, -1) * size[2L])
    rows[[band]] <- seq(bands[[band]][1L] + size[2L], bands[[band]][2L] - size[2L], length.out = n_rows[[band]])
    nodes[ids, c("x", "y")] <- msp_spread_nodes(nodes[ids, ], rows[[band]], node_gap, edge, page[["width"]] - edge)[c("x", "y")]
  }
  start <- match(edges$node1, nodes$node)
  dest <- match(edges$node2, nodes$node)
  stopifnot(!anyNA(start), !anyNA(dest))
  nodes <- msp_uncover_edges(nodes, start, dest, rows, node_gap, edge, page[["width"]] - edge)
  apart <- function(centre, size) abs(outer(centre, centre, `-`)) >= outer(size, size, `+`) / 2
  clear <- apart(nodes$x, nodes$width) | apart(nodes$y, nodes$height)
  stopifnot("Two nodes of Figure S9A overlap" = all(clear[upper.tri(clear)]),
    "A node of Figure S9A runs off the page" = all(nodes$x - nodes$width / 2 >= 0 & nodes$y - nodes$height / 2 >= 0 &
      nodes$x + nodes$width / 2 <= page[["width"]] & nodes$y + nodes$height / 2 <= page[["height"]]))
  nodes$border <- ifelse(tfs, "black", NA_character_)
  # The supplementary legend encodes strength independently of sign.
  edges$opacity <- scales::rescale(abs(edges$mor), to = c(.24, .70), from = c(0, 1))
  edges <- transform(edges, x = nodes$x[start], y = nodes$y[start], xend = nodes$x[dest], yend = nodes$y[dest])
  # Every name is white inside its node. A species name too wide for its tile goes on two lines; a gene or TF
  # name has to fit the ellipse at the height of its capitals (.716 of the type size in Arial).
  type <- MSP_TEXT_PT[1L]
  room <- tile[["width"]] - 3
  nodes$label <- nodes$node
  nodes$label[lipids] <- msp_wrap_species(nodes$node[lipids], 72 * msp_label_width_in(nodes$node[lipids]) <= room)
  inside <- ifelse(tfs, tf_border, 0)[!lipids]
  chord <- (ellipse[["width"]] - inside) * sqrt(1 - (.716 * type / (ellipse[["height"]] - inside))^2)
  stopifnot("An S9A species name is wider than its tile" =
      max(72 * msp_label_width_in(unlist(strsplit(nodes$label[lipids], "\n", fixed = TRUE)))) <= room,
    "An S9A gene or TF name is wider than its ellipse" =
      all(72 * msp_label_width_in(nodes$node[!lipids], face = "italic") <= chord))
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edges, ggplot2::aes(x, y, xend = xend, yend = yend, alpha = opacity),
      linewidth = .077) + ggplot2::scale_alpha_identity() +
    ggplot2::geom_tile(data = nodes[lipids, ], ggplot2::aes(x, y, fill = fill), width = tile[["width"]],
      height = tile[["height"]], colour = NA_character_) +
    ggplot2::geom_polygon(data = msp_ellipse(nodes[!lipids, ], ellipse[["width"]] / 2, ellipse[["height"]] / 2),
      ggplot2::aes(x, y, group = node, fill = fill, colour = border), linewidth = msp_linewidth(tf_border)) +
    ggplot2::scale_colour_identity(na.value = NA) + ggplot2::scale_fill_identity() +
    ggplot2::coord_fixed(xlim = c(0, page[["width"]]), ylim = c(0, page[["height"]]), expand = FALSE) +
    ggplot2::theme_void(base_family = manuscript_panel_font) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x, y, label = label, fontface = ifelse(type == "lipid", "plain", "italic")),
      size = type, size.unit = "pt", colour = "white", family = manuscript_panel_font, lineheight = 1)
  nodes$label <- NULL
  msp_panel(p, list(nodes = nodes, edges = edges), msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
}

msp_lipid_validation <- function(panel, io, paths) {
  if (panel %in% c("3F", "S9C")) {
    # Workflow 07 labels the knockdown rows by panel letter, and those letters are the data's, not the
    # figure's: F = Cyp2d9, G = Cyp2c38. In the paper the Cyp2c38 scatter is Figure 3F and the Cyp2d9
    # scatter Figure S9C: that knockdown is null on its own network set -- ULM +0.72, p = 0.47 on the
    # deduplicated lipid panel -- so it earns a supplementary panel and not a main one. The map is kept
    # because everything below keys off the data letter, whatever the figure does next.
    letter <- c("3F" = "G", "S9C" = "F")[[panel]]
    data <- subset(io$csv(file.path(paths$global, "Fig3FG_matched_lipids.csv")), panel == letter)
    stats <- subset(io$csv(file.path(paths$global, "Fig3FG_matched_ULM.csv")), panel == letter)
    points <- transform(data, x = pearson_r, t = knockdown_t, plot_t = display_t)
    score <- stats$ULM_score
    nominal <- stats$nominal_ULM_p
    gene <- stats$gene
    colour <- GONADAL_COLORS[[if (letter == "F") "Testes" else "Ovaries"]]
    # Headroom keeps S9C's score box off the points capped at 10. The Cyp2c38 scatter stops just above 10
    # (James, 30 December 2026); its box stands clear to the right of the named species.
    limits <- c(-1, 1, -10.7, if (letter == "G") 10.8 else 14.8)
    stopifnot("A point of Figure 3F lies above its axis" = max(points$plot_t) <= limits[4L])
    ticks <- list(x = c(-1, 0, 1), y = c(-10, 0, 10))
    stopifnot(nrow(points) == stats$n_matched_lipids,
      all(abs(pmax(-10, pmin(10, points$t)) - points$plot_t) < 1e-12),
      sum(points$t != points$plot_t) == stats$n_capped_for_display, all(points$gene == gene))
    labels <- if (letter == "F") "PC(18:0_20:4)" else c("PI(36:3)", "PC(16:0_16:1)", "PE(16:0_16:1)",
      "HexCer(18:0;O2/24:1)", "SM(18:1;O2/16:0)", "SM(18:0;O2/16:0)")
    y_axis <- c("in vitro", "knockdown effect (t-statistic)")
    placement <- if (letter == "G") data.frame(lipid = labels, label_x = c(-.60, -.50, -.50, .22, .06, .06),
      label_y = c(10.7, 9.1, 7.8, -7.6, -9.0, -10.4), hjust = c(0, 0, 0, 1, 1, 1)) else
      data.frame(lipid = labels, label_x = -.66, label_y = 11.2, hjust = 0)
  } else if (panel %in% c("3G", "3G_male")) {
    sex <- if (panel == "3G") "female" else "male"
    comparison <- paste0(sex, "_KO_vs_WT")
    data <- subset(io$csv(file.path(paths$vivo, "ULM_matched_lipid_edges.csv")),
      reference_universe == "full" & contrast == comparison & reference_set == sex)
    stats <- subset(io$csv(file.path(paths$vivo, "ULM_summary.csv")),
      reference_universe == "full" & contrast == comparison & reference_set == sex & primary_comparison)
    points <- transform(data, x = reference_r, lipid = canonical_lipid, plot_t = t)
    score <- stats$ULM_score
    nominal <- stats$ULM_p_value
    gene <- "Cyp2c38"
    colour <- GONADAL_COLORS[[if (sex == "female") "Ovaries" else "Testes"]]
    limits <- c(-1, 1, -5.4, 4.8)
    stopifnot("A point of Figure 3G lies outside the y axis its two pages share" =
      min(points$t) >= limits[3L] && max(points$t) <= limits[4L])
    ticks <- list(x = c(-1, 0, 1), y = c(-4, 0, 4))
    # Male page: the KO run calls the SM 39:1;O2 peak SM 18:1;O2/21:0; the RT-checked crosswalk (Workflow 50)
    # gives it its FCG name, SM 17:1;O2/22:0 (22 December 2026)
    labels <- if (sex == "female") c("Cer(18:0;O2/19:0)", "Cer(18:0;O2/16:0)", "PS(20:4_22:6)") else
      c("Cer(18:1;O2/26:4)", "SM(17:1;O2/22:0)", "TG(16:0_18:1_24:5)")
    y_axis <- c("in vivo hetKO", sprintf("effect in %ss (t-statistic)", sex))
    placement <- if (sex == "female") data.frame(lipid = labels, label_x = c(.70, .98, -.95),
      label_y = c(-4.45, -5.15, 3.1), hjust = c(1, 1, 0), lead_x = c(.44, .95, -.42), lead_y = c(-4.2, -4.9, 2.85)) else
      data.frame(lipid = labels, label_x = c(.70, -.95, .98), label_y = c(-3.8, 3.6, -4.6), hjust = c(1, 0, 1),
        lead_x = c(.49, -.54, .95), lead_y = c(-3.55, 3.35, -4.35))
    stopifnot(nrow(points) == stats$n_matched_lipids)
  } else {
    data <- io$csv(file.path(paths$zonal_validation, "Mtmr11_male_PP_prespecified_source.csv"))
    stats <- io$csv(file.path(paths$zonal_validation, "Mtmr11_male_PP_prespecified_ULM.csv"))
    points <- transform(data, x = r, t = KD_t, plot_t = pmax(-15, pmin(15, KD_t)))
    stopifnot(nrow(points) == stats$n_lipids, all(points$n_animals == stats$n_reference_animals),
      all(points$gene == "Mtmr11" & points$context == "TPP"), stats$n_KD_background >= nrow(points))
    score <- stats$score
    nominal <- stats$p_value
    gene <- "Mtmr11"
    colour <- ZONATION_GONAD_COLORS[["TPP"]]
    limits <- c(-.75, .75, -19, 17)
    ticks <- list(x = c(-.7, 0, .7), y = c(-15, 0, 15))
    labels <- c("BMP(22:6_22:6)", "PC(18:0_18:1)", "PI(18:0_18:1)", "PI(36:1)", "PS(18:0_18:1)")
    y_axis <- c("in vitro knockdown effect", "(t-statistic, siMtmr11 \u2212 siCtrl)")
    # The three PI/PS points sit together at the lower cap, so their labels are spread down the left and
    # right margins instead of stacking on top of one another as they did in the revised draft.
    placement <- data.frame(lipid = labels, label_x = c(-.70, .74, -.18, .74, -.18), label_y = c(15.5, -13.3, -18.4, -16.2, -16.6),
      hjust = c(0, 1, 1, 1, 1), lead_x = c(-.45, .50, NA, .55, NA), lead_y = c(14.5, -12.3, NA, -15.4, NA))
  }
  msp_require(points, c("x", "t", "plot_t"), "lipid")
  stopifnot(nrow(stats) == 1L, all(is.finite(points$x) & abs(points$x) <= 1 & is.finite(points$t)),
    all(labels %in% points$lipid))
  if (panel != "5F") {
    correlation <- stats::cor(points$t, points$x)
    check <- correlation * sqrt((nrow(points) - 2) / (1 - correlation^2))
    stopifnot(abs(check - score) < 1e-8, abs(2 * stats::pt(-abs(check), nrow(points) - 2L) - nominal) < 1e-9)
  }
  points$labelled <- points$lipid %in% labels
  # The Mtmr11 display trend follows the capped points. Other display trends
  # follow the original t statistics. The displayed score always comes from upstream.
  points$trend_t <- if (panel == "5F") points$plot_t else points$t
  # First-submission layout: no in-panel title, the coloured gene name opens both two-line axis titles,
  # only the end and zero ticks are labelled, and the score box is centred text.
  name <- msp_gene_markdown(gene, colour)
  box_x <- limits[2L] - .16 * diff(limits[1:2])
  # Main-figure scatters: 67 mm tall to fill the Figure 3 rows. The C22:0 ceramide panel left this
  # set on 24 December 2026, when it took the letter the Cyp2c38 scatter had held.
  fig3 <- panel %in% c("3F", "3G", "3G_male")
  # Black and regular on the three Figure 3 scatters (James, 30 December 2026); italic because it is a gene.
  if (fig3) name <- paste0("*", gene, "*")
  # The setting is written above each plot (fig4_heading); the in vivo pair is a heterozygous knockout.
  fig4_y <- list("3F" = "*Cyp2c38* depletion effect (t-statistic)", "3G" = NULL, "3G_male" = NULL)
  # Scores to two significant figures on the Figure 3 scatters and on the Cyp2d9 scatter that
  # left Figure 3 for the supplement the same day, so the two Cyp knockdowns stay readable
  # against each other wherever they are printed.
  two_sf <- fig3 || panel == "S9C"
  p <- ggplot2::ggplot(points, ggplot2::aes(x, plot_t)) +
    ggplot2::geom_smooth(ggplot2::aes(y = trend_t), method = "lm", formula = y ~ x,
      colour = "grey50", fill = "grey65", alpha = .45,
      linewidth = if (panel == "5F") msp_pt_to_linewidth(.187) else .35) +  # 5F: the weight of the trend line of Figure 1C
    ggplot2::geom_point(colour = colour, shape = 16, size = .95) +
    ggplot2::annotate("label", x = box_x, y = limits[4L], label = sprintf("ULM score\n%s", sub("^-", "\u2212", sprintf(if (two_sf) "%.2g" else "%.3g", score))),
      family = manuscript_panel_font, size = 7, size.unit = "pt", hjust = .5, vjust = 1, linewidth = .16,
      label.padding = grid::unit(1, "mm"), label.r = grid::unit(0, "mm")) +
    ggplot2::scale_x_continuous(breaks = seq(ticks$x[1L], ticks$x[3L], length.out = 5L), labels = msp_sparse_labels(ticks$x)) +
    ggplot2::scale_y_continuous(breaks = seq(ticks$y[1L], ticks$y[3L], length.out = 5L), labels = msp_sparse_labels(ticks$y)) +
    ggplot2::coord_cartesian(xlim = limits[1:2], ylim = limits[3:4], clip = "off") +
  # The x axis names the cohort, not the assay: on the in vivo pair the y axis is also an in vivo
  # measurement (the Cyp2c38 hetKO livers), so "in vivo association" on the x read as if both
  # axes came from the knockdown mice, so the axis says "FCG correlation" instead, to avoid
  # confusion with the Cyp2c38 KO in vivo data. Every x here is a Pearson r
  # computed in the FCG cohort - 43 mice pooled, 21 female or 22 male for the sex-specific
  # references, and the 22 FCG males for 4F's pericentral reference.
    ggplot2::labs(x = paste0(name, " FCG correlation<br>(Pearson coefficient)"),
      y = if (fig3) fig4_y[[panel]] else paste0(name, " ", y_axis[1L], "<br>", y_axis[2L])) + msp_theme() + msp_markdown_titles()
  # The page is 14 pt taller than the plot needs, which is the room of the heading.
  if (fig3) p <- p + fig4_heading(c("3F" = "IN VITRO", "3G" = "IN VIVO", "3G_male" = "IN VIVO")[[panel]], colour,
      c("3F" = NA, "3G" = "female", "3G_male" = "male")[[panel]]) +
    ggplot2::theme(plot.margin = ggplot2::margin(2 + 14 / 72 * 25.4, 2, 2, 2, "mm"))
  # The male scatter shares the y axis of the female one beside it and draws none of its own (James, 30 December
  # 2026), so the two keep the same limits and stand level.
  if (panel == "3G_male") {
    p <- p + ggplot2::theme(axis.title.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(), axis.line.y = ggplot2::element_blank())
  }
  # The no-relationship line: no effect of the perturbation on the lipid, in the paper's dashed zero-line style.
  # It is the first layer and msp_reference_lines_under() keeps it there, behind the points, the fit and the labels.
  zero <- ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey32", linewidth = .24)
  p$layers <- c(list(zero), p$layers)
  tables <- list(points = points, ULM = stats)
  if (length(labels)) {
    p <- p + msp_placed_labels(points, placement, "lipid", "x", "plot_t", colour, gap = .012 * diff(limits[1:2]),
      line = if (panel == "5F") msp_pt_to_linewidth(.258) else .2)  # 5F: the leader weight of Figure 1C
    tables$fixed_labels <- merge(points, placement, by = "lipid")[c("lipid", "x", "plot_t", "label_x", "label_y")]
  }
  # The Mtmr11 scatter (24 December 2026) was drawn 59 x 62 mm
  # (167 x 175 pt) and placed at 106.43% in FCGL_Fig5.ai, which holds it in a 177.744 x 186.259 pt
  # frame, so its 7 pt labels printed at 7.45 pt and its 8 pt axis titles at 8.51 pt - inside the
  # 7-9 pt band, but half a point larger than 4E and 4H beside it, which link at 100%. It is now
  # drawn 178 x 186 pt, the frame it already occupies, so a 100% link prints what the clamp
  # promises; this link must be set to 100% too, and the printed area then moves by 0.26 pt.
  # The Cyp2d9 scatter is a supplementary panel from 24 December 2026. Supplementary figures are
  # assembled by script and never placed in Illustrator, so it keeps the 59 x 67 mm page it was
  # drawn at on 18 December rather than the 1.162 x frame the Figure 3 scatters need.
  if (panel == "S9C") return(msp_panel(msp_reference_lines_under(p), tables, 59, 67))
  # 199 pt tall since 29 December 2026, when Figure 5's three rows were set to one height; 200 pt wide since
  # 30 December 2026, with the 22 pt that 5E gave up.
  if (!fig3) return(msp_panel(msp_reference_lines_under(p), tables, msp_page_mm(200), msp_page_mm(199)))
  # Figure 3's three scatters stand side by side in row 2 on one 156 x 218 pt page.
  # MSP_FIG4_SCATTER_YPAD is a right-hand margin on the rotated y-axis title, which moves the title
  # against the plot without moving the panel's ink edge. msp_assert_labels_clear() below reads each
  # species name's printed rectangle off the drawn panel and stops if two of them crowd.
  size <- MSP_FIG4_SCATTER_PAGE[[panel]]
  pad <- MSP_FIG4_SCATTER_YPAD[[panel]]
  if (pad != 0) p <- p + ggplot2::theme(axis.title.y = ggtext::element_markdown(
    margin = ggplot2::margin(r = pad, unit = "bigpts")))
  tables$placement <- placement
  msp_assert_labels_clear(p, points, placement, "lipid", "x", "plot_t", size[[1L]], size[[2L]],
    paste0("Figure ", sub("_", " ", panel)))
  msp_panel(msp_reference_lines_under(p), tables, msp_page_mm(size[[1L]]), msp_page_mm(size[[2L]]))
}

# The setting of a Figure 3 scatter, written above its plot in bold in the colour of its points, after the
# sex symbol of the in vivo pair: msp_sex_symbol() at the size of Figure 3E.
fig4_heading <- function(label, colour, sex = NA, size = .72) {
  mm <- function(v) grid::unit(v * size, "mm")
  pt <- function(v) grid::unit(v, "bigpts")
  top <- grid::unit(1, "npc") + pt(3)
  text <- function(x, hjust) grid::textGrob(label, x, top + pt(6), hjust = hjust, vjust = .5,
    gp = grid::gpar(col = colour, fontsize = 8, fontface = "bold", fontfamily = manuscript_panel_font))
  middle <- grid::unit(.5, "npc")
  if (is.na(sex)) return(ggplot2::annotation_custom(grid::grobTree(text(middle, .5))))
  x <- middle - pt(18)
  y <- top + pt(6) + mm(c(female = .95, male = -.5)[[sex]])   # the middle of the symbol on the middle of the words
  ggplot2::annotation_custom(grid::grobTree(msp_sex_symbol(sex, x, y, colour, size)$geom_params$grob,
    text(middle - pt(10), 0)))
}

msp_networks <- function(panel, io, paths) {
  if (panel == "3A") return(msp_mofa_factors(io, paths))
  if (panel == "3B") return(msp_species_network(io, paths))
  if (panel == "3C") return(msp_cyp_subnetwork(io, paths))
  if (panel == "S9A") return(msp_full_network(io, paths))
  msp_lipid_validation(panel, io, paths)
}
