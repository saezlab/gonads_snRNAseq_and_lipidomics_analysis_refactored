# December Figure 6 panel layouts adapted from James's figure_6.R.
cf6_revised_font <- "Arial"
# Figure 7F's lipid species labels. This asked for 6 pt, and the sex counts below for 6.5, between
# 24 December 2026 (James: "please make the red/blue lipid labels slightly smaller so they arent so
# crowded and are nicely contained within the white space between the axes and the cloud of points")
# and 25 December. Neither size ever reached the page: MSP_TEXT_PT = c(7, 9) in manuscript_panel_io.R
# clamps every string up to 7 pt at save, so the panel has always printed at 7 pt, and the six
# hand-placed names were tuned against that printed output, not against 6 pt.
#
# The constant is therefore set to what is drawn. Nothing moves: 7 pt clamped is 7 pt. What this
# fixes is ggrepel, which is given this size for any species NOT in the hand-placed list and would
# otherwise resolve collisions for 6 pt type that prints at 7. Nothing is repelled today, so the
# page is unchanged; if the lipid data move, the repelled labels will now be laid out at the size
# they print. Fewer labels, not smaller ones, remains the next move if 6F crowds again.
cf6_revised_label_pt <- 7
cf6_revised_colours <- stats::setNames(
  unname(ZONATION_GONAD_COLORS[c("OPC", "OPP", "TPC", "TPP")]), cf6_revised_contexts
)

# msp_theme() with a 1 mm margin in place of its 2 mm: 6F is dense and
# needs the width. Tick length follows msp_theme (0.8 mm), so the ticks
# match every other panel of the paper; it was 0.75 mm until 24 December 2026.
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

# Axis break labels with the typographic minus of Figures 1-5 and of 7G, 7K, S25D, S25E and S25F,
# rather than a hyphen (24 December 2026).
cf6_revised_minus <- function() scales::label_number(style_negative = "minus")

cf6_revised_plot_b <- function(data) {
  colours <- c(other = "#C8C8C8", female = GONADAL_COLORS[["Ovaries"]], male = GONADAL_COLORS[["Testes"]])
  data <- data[order(match(data$larger_diet_effect, names(colours))), ]
  xlim <- max(1, max(abs(data$diet_sex_male_minus_female)) * 1.08)
  ylim <- max(-log10(cf6_revised_q), data$minus_log10_q) * 1.32
  labels <- subset(data, larger_diet_effect != "other")
  labels$plot_label <- ifelse(labels$labelled, labels$lipid_label, "")
  # Three labelled points a side, each with a leader that is easy to follow (James, 23 December 2026:
  # "i want 3 points on each side ... clear connectors"). Even at 6 pt most of these names are as wide
  # as half the panel, and ggrepel ran leaders through other labels, so the six are placed by hand: x and y
  # are where the text ends (hjust 1) or starts (hjust 0), lead_x and lead_y where its leader leaves it.
  # The left limit is a little wider than the right one so that the CoQ8 leader clears the PC label. A lipid
  # that is not listed here, after a change in the data, still gets a repelled label.
  # The three left-hand positions were re-tuned when the type dropped to 6 pt on 24 December 2026, so each
  # name sits in the white space between the y axis and the point cloud rather than against the axis rule.
  # The six names are the three smallest BH q a side and are not chosen for their length: the long
  # SM(38:1;O2(FA 18:0)) stays because its nearest shorter neighbour, PC(16:0_20:4), is a weaker result
  # (q = 0.0019 against 0.0014, and -0.68 against -1.62 log2), so trading it would flatter the panel.
  place <- data.frame(
    lipid_label = c("SM(38:1;O2(FA 18:0))", "PC(20:0_20:4)", "CoQ8", "PE(17:0_20:3)", "PE(18:0_22:1)", "PI(17:0_20:3)"),
    x = c(-1.6, -.42, -.2, 3.3, 6.45, .25), y = c(4.05, 5.3, 6.08, 6.92, 7.74, 4.85), hjust = c(1, 1, 1, 1, 1, 0),
    lead_x = c(-1.72, -.95, -.3, 1.38, 3.65, 1.78), lead_y = c(3.22, 4.83, 5.72, 6.44, 7.26, 5.2))
  place$text <- sub("(FA", "\n(FA", place$lipid_label, fixed = TRUE)
  # These six positions were tuned against the limits this data gives, xlim 6.128 and ylim 8.094,
  # and the panel has no room left on the right: measured at 1200 dpi on 25 December 2026, the
  # widest right-hand name, PI(17:0_20:3), ends 0.68 pt short of the 119 pt page. Two names run off the
  # page as xlim shrinks. PE(18:0_22:1) goes first: it ends at data x = 6.45 (hjust 1), past the axis end,
  # and the 1.5 mm right margin holds that overhang only while xlim is at least 5.84 (rendered: its box
  # ends at 116.8 pt today, 118.5 pt at xlim 5.90, 119.2 pt at 5.80 and 122.6 pt at 4.61). PI(17:0_20:3)
  # starts at x = .25 (hjust 0) and follows below about 4.6. Illustrator would show either one cut, with
  # nothing in the build to say so. The topmost name sits at y = 7.7 and leaves the panel if ylim falls
  # below it. Fail here instead, so that a change in the lipid data asks for the six positions to be
  # re-tuned rather than clipping the page.
  stopifnot(
    "Figure 7F's right-hand lipid names no longer fit the page: re-tune the six hand-placed positions" = xlim >= 5.85,
    "Figure 7F's topmost lipid name is outside the panel: re-tune the six hand-placed positions" = ylim >= max(place$y))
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
    ggplot2::annotate("text", x = -1.2 * xlim, y = .07, hjust = 0, vjust = 0, size = cf6_revised_label_pt,
      size.unit = "pt", colour = colours[["female"]], family = cf6_revised_font,
      label = paste("\u2640", sum(data$larger_diet_effect == "female"))) +
    ggplot2::annotate("text", x = xlim * .97, y = .07, hjust = 1, vjust = 0, size = cf6_revised_label_pt,
      size.unit = "pt", colour = colours[["male"]], family = cf6_revised_font,
      label = paste("\u2642", sum(data$larger_diet_effect == "male"))) +
    ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = plot_label, colour = larger_diet_effect),
      size = cf6_revised_label_pt / ggplot2::.pt, family = cf6_revised_font, seed = 1606, point.size = .53,
      point.padding = grid::unit(.35, "mm"), box.padding = grid::unit(.75, "mm"), segment.size = .22,
      min.segment.length = 0, max.overlaps = Inf, max.iter = 5000, max.time = Inf) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_width(3), labels = cf6_revised_minus()) +
    ggplot2::coord_cartesian(xlim = c(-1.24 * xlim, xlim), ylim = c(-.04 * ylim, ylim), expand = FALSE, clip = "off") +
    # No in-panel title (the legend names the bulk lipidome); two-line x title. The axis titles of
    # Figure 6 are plain, without the bold keyword of Figures 1-5 (James, 24 December 2026).
    # The y title names what is being tested, so the panel reads as a lipid panel at a glance
    # (James, 24 December 2026); each point is one whole-liver lipid species. It stays on one line
    # ("why not a single line Y axis title, as is but without the species"), so it needs no markdown
    # and the plot area keeps the line a second one would have cost it; only the two-line x title does.
    # "Lipid significance" is plain language for the same quantity (James: "can the complicated
    # -log10BHq be replaced with something simpler"). The axis is still -log10 of the BH-adjusted q
    # of the diet x sex interaction, unchanged, and nothing on it is an abundance or an effect size:
    # the breaks are -log10 values and the dashed line is -log10(0.05). The legend must say so.
    ggplot2::labs(x = "Diet effect<br>male \u2212 female (log2 WD/SD)",
      y = "Lipid significance") +  # plain text: plotmath subscripts split apart in Illustrator
    # 6F sits directly under 6E, and until 25 December 2026 the two plot rectangles did not line up:
    # measured off the panel PDFs at 1200 dpi and mapped onto the artboard, 6E's ran 510.42 to 602.16 pt
    # and 6F's 504.32 to 600.56, so the left rules stood 6.10 pt apart and the right ends 1.60 pt. The
    # left step was plain at print size. 6E cannot move: cohort_panels_cf453.R draws 6B, 6C and 6E from
    # one function, so its margins belong to all three. 6F is therefore the panel that adapts, and it
    # adapts inside its own page: the left margin takes the whole 6.10 pt, which puts 6F's left rule on
    # 6E's at 510.42. The page is 119 pt wide whatever its height,
    # so the two left rules agree wherever main_figure_layout.csv puts the row.
    #   1 mm + 6.10 pt = 3.152 mm (1 mm = 2.834646 pt).
    # The right margin is deliberately NOT reduced to close the remaining 1.60 pt. Giving that back to
    # the plot pushes the rightmost x tick label ("6"), which overhangs the axis end by about 2.5 pt,
    # onto the page edge: measured, the ink then reached the last pixel of the 119 pt page. 1.5 mm is
    # the air that label needs. So the left rules now agree to within the 0.06 pt the measurement can
    # resolve, and the right ends keep the 1.60 pt they always had.
    cf6_revised_theme() + ggplot2::theme(axis.title.x = ggtext::element_markdown(lineheight = 1.05),
      plot.margin = ggplot2::margin(1, 1.5, 1, 3.152, "mm"))
}

# Figure 7H. One column per tracked gene, its PP-versus-PC t in females (top) and in males (bottom), standard diet
# filled and Western diet open. All 35 genes of the 40 selections are drawn at full strength; the ones with a direct
# diet x sex x zone interaction at q <= 0.05 have their name in bold and carry a black star in the gap between the two
# panels (James, 24 December 2026:
# every gene is named, and what the symbols and the bold type mean is in the legend, not on the panel). Until that day
# this was two female-against-male scatters of 40 arrows: a gene is selected for having no zonation in the other sex,
# so every arrow lay on one of the two axes, on top of the others.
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
  # Every gene is drawn at full strength (James, 24 December 2026: "because we are already using shades of red
  # and blue the transparency is confusing. all 100% opacity please"). The panel already spends red and blue on
  # sex and their light and dark shades on zone, so a third strength of the same hues was read as a fourth
  # variable rather than as significance. Significance moves to the black stars below, which are achromatic and
  # therefore cannot be confused with any of the four classes.
  lines$colour <- unname(cf6_revised_colours[lines$context])
  # Filled circles are drawn last, over the open ones.
  points <- rbind(data.frame(lines, y = lines$WD, fill = "white"), data.frame(lines, y = lines$SD, fill = lines$colour))
  lines <- lines[order(lines$labelled), ]
  limits <- c(-23, 23)
  stopifnot("A zonation t of Figure 7H is outside its axis" = max(abs(points$y)) < 22.5)
  middle <- tapply(genes$column, factor(genes$context, cf6_revised_contexts), mean)
  classes <- data.frame(column = as.numeric(middle), label = c("Female PC", "Female PP", "Male PC", "Male PP"),
    colour = unname(cf6_revised_colours[cf6_revised_contexts]), sex = factor("Female", sexes))
  # Gene names: italic in the class colour, bold for a direct diet x sex x zone interaction. These asterisks are
  # markdown, not glyphs: one pair is italic and three pairs are bold italic. Nothing of them is printed.
  star <- ifelse(genes$labelled, "***", "*")
  # The one printed star, black, in the gap between the two panels, over every gene whose direct diet x sex x zone
  # BH q is 0.05 or less. It is anchored to the foot of the upper panel with vjust, not to a y value, so it keeps
  # its place in the gap whatever height the two panels end up with. An asterisk's ink sits at the top of its line
  # box, so vjust = 1 drops the ink just clear of the panel and leaves the baseline below it unused.
  stars <- data.frame(column = genes$column[genes$labelled], sex = factor("Female", sexes))
  stopifnot("Figure 7H marks a number of genes other than the ten with a direct interaction" = nrow(stars) == 10L)
  # The row each gene is MEASURED in, named in the top left corner of that row. The columns are headed by the
  # sex and zone a gene was SELECTED in ("Female PC" ... "Male PP"), so without this the two readings of sex
  # collide and the panel cannot be decoded from itself: a reader meets "Female PC" over a column and has no
  # way to know that the upper row is the same genes measured in females and the lower row the same genes
  # measured in males. The rows were unnamed from 24 December 2026, with the legend carrying it alone;
  # James reversed that on 25 December once the clash with the column headings was shown to him.
  # A bare glyph, as in 6J's row labels, not a word: it costs one character of in-panel text per row.
  # The base sex red and blue of 6F, not one of the four class shades, so it reads as the sex of the
  # measurement and not as a fifth class; 9 pt as the significance star, because like the star it is the only
  # thing carrying its variable. The corner is empty ink in both rows, because the leftmost genes are the
  # strongly pericentral ones and all of their points sit below zero.
  #
  # Positioned at -Inf / Inf, not at a data x and y. An infinite position is dropped from the scale's
  # training, so the glyph lands in the panel corner without widening the x range. Placing it at a real
  # x (min(column) - .8, the left edge the .8 expansion makes) instead ADDS that value to the scale's
  # data, so the range grew by 0.8 of a column and every gene in the panel shifted left -- measured at
  # 600 dpi, 344k pixels moved and the whole panel was compressed, for two glyphs.
  rows <- data.frame(sex = factor(sexes, sexes), label = c("\u2640", "\u2642"),
    colour = unname(c(GONADAL_COLORS[["Ovaries"]], GONADAL_COLORS[["Testes"]])))
  text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = cf6_revised_font)
  ggplot2::ggplot(lines) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .2) +
    ggplot2::geom_segment(ggplot2::aes(column, SD, xend = column, yend = WD, colour = colour), linewidth = .45) +
    ggplot2::geom_point(data = points, ggplot2::aes(column, y, colour = colour, fill = fill), shape = 21, size = 1.4, stroke = .4) +
    # Beside the sex symbol of the upper row, over the pericentral genes, whose points all lie below zero.
    msp_diet_key(18, 5, facet = data.frame(sex = factor("Female", sexes))) +
    text(data = classes, ggplot2::aes(column, 27, label = label, colour = colour)) +
    # 9 pt and bold, not the 7 pt of the class labels (James, 24 December 2026): the star now carries
    # significance on its own, so it has to be seen.
    ggplot2::geom_text(data = stars, ggplot2::aes(column, y = limits[1], label = "*"), colour = "black",
      vjust = 1, size = 9, size.unit = "pt", fontface = "bold", family = cf6_revised_font) +
    ggplot2::geom_text(data = rows, ggplot2::aes(x = -Inf, y = Inf, label = label, colour = colour),
      hjust = -.5, vjust = 1.3, size = 9, size.unit = "pt", family = cf6_revised_font) +
    ggplot2::facet_wrap(~sex, ncol = 1) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(breaks = genes$column, expand = ggplot2::expansion(add = .8),
      labels = sprintf("<span style='color:%s'>%s%s%s</span>", cf6_revised_colours[genes$context], star, genes$gene, star)) +
    ggplot2::scale_y_continuous(breaks = c(-20, -10, 0, 10, 20), labels = msp_sparse_labels(c(-20, 0, 20)), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = limits, clip = "off") +
    ggplot2::labs(x = NULL, y = "Zonation bias (t-value)") +
    msp_theme(8) +
    ggplot2::theme(axis.text.x = ggtext::element_markdown(size = 7, angle = 90, hjust = 1, vjust = .5),
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(2.2, "mm"), plot.margin = ggplot2::margin(4.5, 1, 1, 1, "mm"))
}

# NOT FIGURE 7K. This is the staged two-block reference view, saved as Heatmap6J_two_blocks.pdf for
# comparison only; no main figure, no supplementary figure and no Illustrator link reads it.
#
# **Figure 7K as published is gls_panel_7k() in scripts/reports/cf453_gene_lipid_stability.R**, at
# 318 x 130 pt, the size main_figure_layout.csv places. The two differ in what the
# shading means, so reading the wrong one gives the wrong legend: this view caps the grey ramp at
# **25** percentage points, the published panel at **15** (three tiles exceed 15, the largest 20.0),
# which is the cap the Figure 6 legend and results/current_panels.md state. It was renamed from
# cf6_revised_plot_d on 25 December 2026, because sitting between cf6_revised_plot_b (6F) and
# cf6_revised_plot_c (6H) in this file, under a letter name, it read as the next panel along.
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
