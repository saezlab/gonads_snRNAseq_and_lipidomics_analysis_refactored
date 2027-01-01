# Figures 6E and S20C, and the reference views of the class and network panels.
cf6_revised_font <- "Arial"
# The type size of the names in the panels: the floor manuscript_panel_io.R holds every string to at save.
cf6_revised_label_pt <- 7
# The axis titles of 6D and 6E, as in every other figure.
cf6_revised_title_pt <- 8
cf6_revised_colours <- stats::setNames(
  unname(ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")]), cf6_revised_contexts
)

# msp_theme() with a 1 mm margin in place of its 2 mm: 6E is dense and needs the width.
cf6_revised_theme <- function() {
  ggplot2::theme_classic(base_size = 7, base_family = cf6_revised_font) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(colour = "black"),
      axis.line = ggplot2::element_line(linewidth = .25),
      axis.ticks = ggplot2::element_line(linewidth = .25),
      axis.ticks.length = grid::unit(.8, "mm"),
      plot.title = ggplot2::element_text(size = 8.5, hjust = .5),
      plot.margin = ggplot2::margin(1, 1, 1, 1, "mm")
    )
}

# Axis break labels with the typographic minus of the other figures.
cf6_revised_minus <- function() scales::label_number(style_negative = "minus")

cf6_revised_plot_b <- function(data) {
  colours <- c(other = "#C8C8C8", female = GONADAL_COLORS[["Ovaries"]], male = GONADAL_COLORS[["Testes"]])
  data <- data[order(match(data$larger_diet_effect, names(colours))), ]
  xlim <- max(1, max(abs(data$diet_sex_male_minus_female)) * 1.08)
  ylim <- max(-log10(cf6_revised_q), data$minus_log10_q) * 1.32
  labels <- subset(data, larger_diet_effect != "other")
  labels$plot_label <- ifelse(labels$labelled, labels$lipid_label, "")
  # Three labelled points a side, the three smallest BH q of each, every one with a leader that is easy to follow. Most
  # of these names are as wide as half the panel and ggrepel runs leaders through other labels, so the six are placed
  # by hand: x and y are where the text ends (hjust 1) or starts (hjust 0), lead_x and lead_y where its leader leaves
  # it. The left limit is a little wider than the right one so that the CoQ8 leader clears the PC label. A lipid that
  # is not listed here, after a change in the data, still gets a repelled label.
  place <- data.frame(
    lipid_label = c("SM(38:1;O2(FA 18:0))", "PC(20:0_20:4)", "CoQ8", "PE(17:0_20:3)", "PE(18:0_22:1)", "PI(17:0_20:3)"),
    x = c(-1.6, -.42, -.2, 3.3, 6.45, .25), y = c(4.05, 5.3, 6.08, 6.92, 7.74, 4.85), hjust = c(1, 1, 1, 1, 1, 0),
    lead_x = c(-1.72, -.95, -.3, 1.38, 3.65, 1.78), lead_y = c(3.22, 4.83, 5.72, 6.44, 7.26, 5.2))
  place$text <- sub("(FA", "\n(FA", place$lipid_label, fixed = TRUE)
  # These six positions were tuned against the limits this data gives, xlim 6.128 and ylim 8.094, on a plot rectangle
  # 90 pt wide. Two names run off the page as xlim shrinks: PE(18:0_22:1), which ends past the axis end in the 1.5 mm
  # right margin, and PI(17:0_20:3). The topmost name leaves the panel if ylim falls below it. Fail here instead, so
  # that a change in the lipid data asks for the six positions to be tuned again rather than clipping the page.
  stopifnot(
    "Figure 6E's right-hand lipid names no longer fit the page: re-tune the six hand-placed positions" = xlim >= 5.85,
    "Figure 6E's topmost lipid name is outside the panel: re-tune the six hand-placed positions" = ylim >= max(place$y))
  place <- merge(place, labels[labels$labelled, c("lipid_label", "diet_sex_male_minus_female", "minus_log10_q", "larger_diet_effect")])
  labels$plot_label[labels$lipid_label %in% place$lipid_label] <- ""
  ggplot2::ggplot(data, ggplot2::aes(diet_sex_male_minus_female, minus_log10_q)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey77", linewidth = .2) +
    ggplot2::geom_hline(yintercept = -log10(cf6_revised_q), linetype = "dashed", colour = "black", linewidth = .2) +
    ggplot2::geom_point(ggplot2::aes(colour = larger_diet_effect), shape = 16, size = .8) +
    ggplot2::geom_segment(data = place, ggplot2::aes(x = lead_x, y = lead_y, colour = larger_diet_effect,
      xend = diet_sex_male_minus_female + (lead_x - diet_sex_male_minus_female) * .06,
      yend = minus_log10_q + sign(lead_y - minus_log10_q) * .11), linewidth = .22) +
    ggplot2::geom_text(data = place, ggplot2::aes(x, y, label = text, hjust = hjust, colour = larger_diet_effect),
      lineheight = .8, size = cf6_revised_label_pt, size.unit = "pt", family = cf6_revised_font) +
    # The sex in which the diet effect is more positive, under each end of the axis. The counts are in the legend.
    msp_x_end_symbols("female", "male", below = 20) +
    ggplot2::annotation_custom(msp_sex_text("Diet effect difference\n(log2 WD/SD)", grid::unit(.5, "npc"),
      grid::unit(-25.3, "bigpts"), cf6_revised_title_pt, lineheight = .872)) +
    ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = plot_label, colour = larger_diet_effect),
      size = cf6_revised_label_pt / ggplot2::.pt, family = cf6_revised_font, seed = 1606, point.size = .53,
      point.padding = grid::unit(.35, "mm"), box.padding = grid::unit(.75, "mm"), segment.size = .22,
      min.segment.length = 0, max.overlaps = Inf, max.iter = 5000, max.time = Inf) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_width(3), labels = cf6_revised_minus()) +
    ggplot2::coord_cartesian(xlim = c(-1.24 * xlim, xlim), ylim = c(-.04 * ylim, ylim), expand = FALSE, clip = "off") +
    # q is the BH-adjusted q of the diet x sex interaction; the dashed line is -log10(0.05).
    ggplot2::labs(x = "\u00a0<br>\u00a0",  # two empty lines: the title is drawn above
      y = "Lipid significance (\u2212log10 q)") +  # plain text: plotmath subscripts split apart in Illustrator
    # The right margin holds the rightmost x tick label, which overhangs the axis end by about 2.5 pt.
    cf6_revised_theme() + ggplot2::theme(axis.title.x = ggtext::element_markdown(lineheight = 1.05),
      axis.title.y = ggplot2::element_text(size = cf6_revised_title_pt),
      plot.margin = ggplot2::margin(1, 1.5, 1, 1, "mm"))
}

# Figure 6D, the gene counterpart of 6E in its format. ggrepel places the six names, each towards its own side.
cf6_revised_plot_genes <- function(data) {
  colours <- c(other = "#C8C8C8", female = GONADAL_COLORS[["Ovaries"]], male = GONADAL_COLORS[["Testes"]])
  data <- data[order(match(data$larger_diet_effect, names(colours))), ]
  labels <- data[data$labelled, ]; labels <- labels[order(match(labels$larger_diet_effect, c("female", "male")), labels$q), ]
  xlim <- max(abs(data$diet_sex_male_minus_female_log2)) * 1.08
  ylim <- max(-log10(cf6_revised_q), data$minus_log10_q) * 1.32
  ggplot2::ggplot(data, ggplot2::aes(diet_sex_male_minus_female_log2, minus_log10_q)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey77", linewidth = .2) +
    ggplot2::geom_hline(yintercept = -log10(cf6_revised_q), linetype = "dashed", colour = "black", linewidth = .2) +
    ggplot2::geom_point(ggplot2::aes(colour = larger_diet_effect), shape = 16, size = .8) +
    msp_x_end_symbols("female", "male", below = 20) +
    ggplot2::annotation_custom(msp_sex_text("Diet effect difference\n(log2 WD/SD)", grid::unit(.5, "npc"),
      grid::unit(-25.3, "bigpts"), cf6_revised_title_pt, lineheight = .872)) +
    ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = gene, colour = larger_diet_effect),
      size = cf6_revised_label_pt / ggplot2::.pt, family = cf6_revised_font, fontface = "italic", seed = 1606, point.size = .53,
      point.padding = grid::unit(.35, "mm"), box.padding = grid::unit(.6, "mm"), segment.size = .22, min.segment.length = 0,
      max.overlaps = Inf, nudge_x = ifelse(labels$larger_diet_effect == "male", xlim * .55, -xlim * .55), nudge_y = .6,
      max.iter = 8000, max.time = Inf) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_width(2), labels = cf6_revised_minus()) +
    ggplot2::coord_cartesian(xlim = c(-xlim, xlim), ylim = c(-.04 * ylim, ylim), expand = FALSE, clip = "off") +
    ggplot2::labs(x = "\u00a0<br>\u00a0",  # two empty lines: the title is drawn above
      y = "Gene significance (\u2212log10 q)") +
    cf6_revised_theme() + ggplot2::theme(axis.title.x = ggtext::element_markdown(lineheight = 1.05),
      axis.title.y = ggplot2::element_text(size = cf6_revised_title_pt),
      plot.margin = ggplot2::margin(1, 1.5, 1, 1, "mm"))
}

# Figure S20C. One column per tracked gene, its PP-versus-PC t in females (top) and in males (bottom), standard diet
# filled and Western diet open. All 35 genes of the 40 selections are named and drawn at full strength; the ones with a
# direct diet x sex x zone interaction at q <= 0.05 have their name in bold and carry a black star in the gap between
# the two panels. What the symbols and the bold type mean is in the legend.
cf6_revised_genes <- function(data) {
  fields <- c("context", "gene", "x_SD", "x_WD", "y_SD", "y_WD", "threeway_q", "labelled")
  genes <- unique(data[fields])
  stopifnot(!anyDuplicated(genes$gene))
  female <- startsWith(genes$context, "female")
  own <- ifelse(female, genes$x_SD + genes$x_WD, genes$y_SD + genes$y_WD) / 2
  genes <- genes[order(match(genes$context, cf6_revised_contexts), own), ]
  # The four sex-by-zone classes are set one column apart.
  genes$column <- seq_len(nrow(genes)) + match(genes$context, cf6_revised_contexts) - 1
  genes
}

cf6_revised_plot_c <- function(data) {
  genes <- cf6_revised_genes(data)
  sexes <- c("Female", "Male")
  one <- function(sex, sd, wd) data.frame(genes[c("context", "gene", "labelled", "column")],
    sex = factor(sex, sexes), SD = genes[[sd]], WD = genes[[wd]])
  lines <- rbind(one("Female", "x_SD", "x_WD"), one("Male", "y_SD", "y_WD"))
  # Red and blue are sex and their light and dark shades zone, so significance is carried by the black stars and not by
  # a third strength of the same hues.
  lines$colour <- unname(cf6_revised_colours[lines$context])
  # Filled circles are drawn last, over the open ones.
  points <- rbind(data.frame(lines, y = lines$WD, fill = "white"), data.frame(lines, y = lines$SD, fill = lines$colour))
  lines <- lines[order(lines$labelled), ]
  limits <- c(-23, 23)
  stopifnot("A zonation t of Figure S20C is outside its axis" = max(abs(points$y)) < 22.5)
  middle <- tapply(genes$column, factor(genes$context, cf6_revised_contexts), mean)
  # SYMBOLS, 28 December 2026 (James: "throughout all figures in the paper... use the male and
  # female symbols instead of writing Male and Female"). These column heads read "Female PC" ...
  # "Male PP" until then, while the row labels below and S20F's own column heads already carried the
  # glyphs, so one figure printed both. The glyph is narrower than the word, so nothing widens.
  classes <- data.frame(column = as.numeric(middle), label = c("\u2640 PC", "\u2640 PP", "\u2642 PC", "\u2642 PP"),
    colour = unname(cf6_revised_colours[cf6_revised_contexts]), sex = factor("Female", sexes))
  # Gene names: italic in the class colour, bold for a direct diet x sex x zone interaction. These asterisks are
  # markdown, not glyphs: one pair is italic and three pairs are bold italic. Nothing of them is printed.
  star <- ifelse(genes$labelled, "***", "*")
  # The one printed star, black, in the gap between the two panels, over every gene whose direct diet x sex x zone
  # BH q is 0.05 or less. It is anchored to the foot of the upper panel with vjust, not to a y value, so it keeps
  # its place in the gap whatever height the two panels end up with. An asterisk's ink sits at the top of its line
  # box, so vjust = 1 drops the ink just clear of the panel and leaves the baseline below it unused.
  stars <- data.frame(column = genes$column[genes$labelled], sex = factor("Female", sexes))
  stopifnot("Figure S20C marks a number of genes other than the ten with a direct interaction" = nrow(stars) == 10L)
  # The row each gene is MEASURED in, named in the top left corner of that row. The columns are headed by the sex and
  # zone a gene was SELECTED in ("\u2640 PC" ... "\u2642 PP"), so without this the two readings of sex collide. The base
  # sex red and blue of 6E, not one of the four class shades. The corner is empty in both rows, because the leftmost
  # genes are the strongly pericentral ones and all of their points sit below zero. Placed in points
  # from the corner, so it does not widen the x range.
  rows <- data.frame(sex = factor(sexes, sexes), label = c("\u2640", "\u2642"),
    colour = unname(c(GONADAL_COLORS[["Ovaries"]], GONADAL_COLORS[["Testes"]])))
  # Both sets of names carry their sex as the drawn symbol. A head stands at y = 27 over its own columns.
  across <- range(genes$column) + c(-.8, .8)
  upper <- data.frame(sex = factor("Female", sexes))
  heads <- lapply(seq_len(nrow(classes)), function(i) msp_sex_heading(classes$label[i], upper,
    grid::unit((classes$column[i] - across[1L]) / diff(across), "npc"),
    grid::unit((27 - limits[1L]) / diff(limits), "npc") - grid::unit(.358 * 7, "bigpts"), colour = classes$colour[i],
    symbols = c(female = classes$colour[i], male = classes$colour[i])))
  corners <- lapply(seq_len(nrow(rows)), function(i) msp_sex_heading(rows$label[i], rows["sex"][i, , drop = FALSE],
    grid::unit(6.7, "bigpts"), grid::unit(1, "npc") - grid::unit(5.2 + .358 * 7, "bigpts"),
    symbols = c(female = rows$colour[1L], male = rows$colour[2L])))
  ggplot2::ggplot(lines) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .2) +
    ggplot2::geom_segment(ggplot2::aes(column, SD, xend = column, yend = WD, colour = colour), linewidth = .45) +
    ggplot2::geom_point(data = points, ggplot2::aes(column, y, colour = colour, fill = fill), shape = 21, size = 1.4, stroke = .4) +
    # Beside the sex symbol of the upper row, over the pericentral genes, whose points all lie below zero.
    msp_diet_key(16, 5.5, facet = data.frame(sex = factor("Female", sexes))) +
    heads + corners +
    # 9 pt and bold: the star carries significance on its own, so it has to be seen.
    ggplot2::geom_text(data = stars, ggplot2::aes(column, y = limits[1], label = "*"), colour = "black",
      vjust = 1, size = 9, size.unit = "pt", fontface = "bold", family = cf6_revised_font) +
    ggplot2::facet_wrap(~sex, ncol = 1) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(breaks = genes$column, expand = ggplot2::expansion(add = .8),
      labels = sprintf("<span style='color:%s'>%s%s%s</span>", cf6_revised_colours[genes$context], star, genes$gene, star)) +
    ggplot2::scale_y_continuous(breaks = c(-20, -10, 0, 10, 20), labels = msp_sparse_labels(c(-20, 0, 20)), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = limits, clip = "off") +
    ggplot2::labs(x = NULL, y = "Zonation bias (t-statistic)") +
    msp_theme(8) +
    ggplot2::theme(axis.text.x = ggtext::element_markdown(size = 7, angle = 90, hjust = 1, vjust = .5),
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(2.2, "mm"), plot.margin = ggplot2::margin(4.5, 1, 1, 1, "mm"))
}

# A two-block reference view of the class estimates, saved as Heatmap6J_two_blocks.pdf; no figure uses it. old Figure 6L is
# gls_panel_classes() in scripts/reports/cf453_gene_lipid_stability.R. The grey ramp is capped at 25 percentage points
# here and at 15 in the published panel.
cf6_revised_reference_6j <- function(data) {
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
