# Shared pieces of Figure 1 (31 December 2026): the page grid of its connector lines, the sex symbols and words at the ends of the
# 1J and 1K axes, the one color key of 1E-1H, plain-weight sex symbols, and the pinning of each plotting area to its place.
# Sourced by manuscript_panel_io.R; used by saved_panels_lipids.R, cohort_panels_plasma.R, sphingolipid_chain_length_panels.R,
# figure_connectors.R, fcg_design_schematic.R and figure_1i_design_schematic.R. Nothing here draws by itself.
#
# Connectors: the nearest line of the grid 0.72 n + 0.24 pt of the final page (one phase at 100, 200 and 300 dpi). A panel's
# own lines need its place on the page, from main_figure_layout.csv.
fig1_snap <- function(v) round((v - .24) / .72) * .72 + .24
fig1_layout_at <- function(reference) {
  at <- utils::read.csv("results/figure_panels/main_figure_layout.csv", stringsAsFactors = FALSE)
  unlist(at[at$reference == reference, c("left_pt", "top_pt")])
}
# Sex symbols at the axis ends, drawn as every other symbol of the paper and at one size. Male stands at the positive end.
FIG1_SYMBOL_PT <- 9.5
FIG1_TITLE_DROP_J <- 2; FIG1_TITLE_DROP_K <- 1.7      # the x titles of 1J and 1K: the normal distance, and level
FIG1K_LEFT <- 33.3    # 1K: 3.9 pt less than before, the width its longest tick label lost
fig1_symbol <- function(sex, facet, x, middle, hjust) {   # middle: the height of the symbol's middle
  layer <- ggplot2::annotation_custom(msp_sex_text(c(male = "\u2642", female = "\u2640")[[sex]], x,
    middle - grid::unit(.358 * FIG1_SYMBOL_PT, "bigpts"), FIG1_SYMBOL_PT, hjust = hjust))
  layer$data <- facet; layer
}
fig1_facet <- function(k, levels) data.frame(contrast = factor(k, levels = levels))
# 1J: the two directions of each column above the ends of its plot, all with their middle on one height. Columns 1 and 2: female left,
# male right. Column 3 is log2(post / pre) (beyene_read_effects() checks the label): before left, after right, in the point colors.
FIG1J_TOP_PT <- 5.9; FIG1J_DOWN <- 5.76   # everything in 1J but its headings was moved down by this much
fig1_top_ends <- function(levels, palette) {
  middle <- grid::unit(1, "npc") + grid::unit(FIG1J_TOP_PT, "bigpts")
  word <- function(label, x, hjust, colour) {
    layer <- ggplot2::annotation_custom(grid::textGrob(label, grid::unit(x, "npc"), middle - grid::unit(.358 * 7, "bigpts"), hjust = hjust,
      vjust = 0, gp = grid::gpar(fontsize = 7, col = colour, fontfamily = manuscript_panel_font)))
    layer$data <- fig1_facet(levels[3L], levels); layer
  }
  c(unlist(lapply(levels[1:2], function(k) list(fig1_symbol("female", fig1_facet(k, levels), grid::unit(0, "npc"), middle, 0),
    fig1_symbol("male", fig1_facet(k, levels), grid::unit(1, "npc"), middle, 1))), recursive = FALSE),
    list(word("before", 0, 0, palette[["negative"]]), word("after", 1, 1, palette[["post_menopause"]])))
}
# 1K: male in the top right and female in the bottom right corner of each plot, 1.5 pt clear of its edge. Both y axes symmetric about 0.
fig1_corner_sexes <- function(facets) unlist(lapply(facets, function(k) list(
  fig1_symbol("male", fig1_facet(k, facets), grid::unit(1, "npc"), grid::unit(1, "npc") - grid::unit(6.2, "bigpts"), 1),
  fig1_symbol("female", fig1_facet(k, facets), grid::unit(1, "npc"), grid::unit(7.4, "bigpts"), 1))), recursive = FALSE)
fig1k_symmetric <- function(d) ggplot2::geom_blank(data = do.call(rbind, lapply(split(d, d$contrast), function(s)
  data.frame(n_acyl = 21, log2FC = c(-1, 1) * max(abs(s$log2FC)), contrast = s$contrast[1L]))))
fig1k_breaks <- function(limits) {
  tick <- if (max(limits) > 1) 2.5 else .2
  stopifnot("Figure 1K's y axis is not symmetric, or its ticks no longer suit it" = abs(sum(limits)) < 1e-9 && tick < max(limits) && tick > .6 * max(limits))
  c(-tick, 0, tick)
}
# The color key of 1E-1H on the connector page (page points): title, bar (the panels' own scale), three labels below, the outer two
# with the sign of the cut at -1 and 1. The last label ends at right.
fig1_fc_key <- function(right, top, width = 38, height = 5) {
  at_x <- function(v) grid::unit(v, "bigpts"); at_y <- function(v) grid::unit(1, "npc") - grid::unit(v, "bigpts")
  left <- right - msp_width_pt("\u22651", 7) / 2 - width
  scale <- ggplot2::scale_fill_gradient2(low = GONADAL_COLORS[["Ovaries"]], high = GONADAL_COLORS[["Testes"]], mid = "white", limits = c(-1, 1))
  text <- function(label, x, y, hjust = .5) grid::textGrob(label, at_x(x), at_y(y), hjust = hjust, vjust = 0,
    gp = grid::gpar(fontsize = 7, fontfamily = manuscript_panel_font))
  base <- top + height + 2 + .716 * 7
  grid::grobTree(text("log2FC", left - 4, top + height / 2 + .358 * 7, 1),
    grid::rasterGrob(matrix(scale$map(seq(-1, 1, length.out = 201L)), 1L), at_x(left), at_y(top), at_x(width), at_x(height), just = c("left", "top"), interpolate = FALSE),
    text("\u2264\u22121", left, base), text("0", left + width / 2, base), text("\u22651", left + width, base))
}
# A black line of text with sex symbols in the weight of plain type (Arial's own two glyphs are as heavy as bold): strokes near
# the width of a plain stem (0.5 pt at 7 pt), the ring 0.19 of the type size, the middle of each symbol on the middle of the capitals, one space between pieces. Page points, y down.
fig1_plain_sex_line <- function(label, centre, baseline, size, stroke = .072 * size, ring = .19 * size) {
  pieces <- strsplit(label, " ", fixed = TRUE)[[1L]]; sex <- c("\u2642" = "male", "\u2640" = "female")[pieces]
  width <- ifelse(is.na(sex), vapply(pieces, msp_width_pt, 0, size = size), c(male = 3, female = 2)[sex] * ring + stroke)
  left <- centre - (sum(width) + .278 * size * (length(pieces) - 1L)) / 2 + cumsum(c(0, width + .278 * size))[seq_along(pieces)]
  line <- function(x, y) ggplot2::geom_path(data = data.frame(x = x, y = y), ggplot2::aes(x, y), inherit.aes = FALSE, colour = "black",
    linewidth = msp_pt_to_linewidth(stroke), lineend = "butt", linejoin = "mitre")
  unlist(lapply(seq_along(pieces), function(i) {
    if (is.na(sex[i])) return(list(msp_text_pt(left[i] + width[i] / 2, baseline, pieces[i], size)))
    x <- left[i] + stroke / 2 + ring; y <- baseline - .358 * size + c(male = .5, female = -.95)[[sex[i]]] * ring
    a <- seq(0, 2 * pi, length.out = 121L)
    c(list(line(x + ring * cos(a), y + ring * sin(a))), if (sex[i] == "female")
      list(line(c(x, x), y + c(1, 2.9) * ring), line(x + c(-1, 1) * ring, rep(y + 1.95 * ring, 2L))) else
      list(line(x + c(.71, 2) * ring, y - c(.71, 2) * ring), line(x + c(.7, 2, 2) * ring, y - c(2, 2, .7) * ring)))
  }), recursive = FALSE)
}
fig1_heading <- function(label, facet) {
  layer <- ggplot2::annotation_custom(grid::textGrob(label, grid::unit(.5, "npc"), grid::unit(1, "npc") + grid::unit(5.2, "bigpts"),
    vjust = 0, gp = grid::gpar(fontsize = 9, fontface = "bold", fontfamily = manuscript_panel_font)))
  layer$data <- facet; layer
}
# From the measurements: gonadal males minus females, for every feature, against the saved contrast behind the mouse column of
# Figures 1J and 1K. (The human effects are men relative to women: beyene_read_effects() checks the label.)
fig1_mouse_is_male_minus_female <- function(lipids, overview, reference) {
  suppressPackageStartupMessages(source("scripts/core/data_loading.R", local = TRUE))
  m <- load_lipidomic_data(lipids, verbose = FALSE); s <- load_metadata(overview, verbose = FALSE)
  s <- s[s$group %in% c("XXO", "XXT", "XYO", "XYT") & s$sample %in% colnames(m), ]
  raw <- rowMeans(m[, s$sample[s$gonadal_type == "Testes"]]) - rowMeans(m[, s$sample[s$gonadal_type == "Ovaries"]])
  saved <- new.env(parent = emptyenv()); load(reference, envir = saved)
  e <- saved$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
  same <- mean(sign(raw[e$ID]) == sign(e$logFC))
  message(sprintf("mouse direction: %d mice; raw male - female has the sign of the saved contrast in %.1f%% of %d features",
    nrow(s), 100 * same, nrow(e)))
  isTRUE(same > .9)
}
# The plotting area of each panel stays where it was before the type sizes changed: what the text gives up or takes goes into the
# margin. Distances in points from the page edges; facets count as one block.
FIG1_RECTS <- list(   # top, right, bottom, left
  "1B" = c(top = 21.3229, right = 5.4795, bottom = 27.971, left = 33.3611),
  "1C" = c(top = 0, right = 0, bottom = 31.0557, left = 29.9821),
  "1D" = c(top = 3.9851, right = 3.9851, bottom = 36.3046, left = 92.4101),
  "1E-1H" = c(top = 17.7417, right = 5.6693, bottom = 24.7303, left = 26.0326),
  "1J" = c(top = 29.6894, right = 5.6693, bottom = 28.7961, left = 41.1232),
  "1K" = c(top = 28.3394, right = 5.6693, bottom = 26.7922, left = 37.1895))
fig1_edges <- function(plot, page) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = page[1L] / 72, height = page[2L] / 72, family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) })
  g <- ggplot2::ggplotGrob(plot); at <- g$layout[grepl("^panel", g$layout$name), ]
  w <- grid::convertWidth(g$widths, "bigpts", TRUE); h <- grid::convertHeight(g$heights, "bigpts", TRUE)
  c(top = sum(h[seq_len(min(at$t) - 1L)]), right = sum(w[-seq_len(max(at$r))]),
    bottom = sum(h[-seq_len(max(at$b))]), left = sum(w[seq_len(min(at$l) - 1L)]))
}
fig1_pin <- function(plot, panel, page) {
  ruled <- msp_type_rules(plot); now <- fig1_edges(ruled, page)
  to <- FIG1_RECTS[[panel]][names(now)]; if (panel == "1K") { to[["left"]] <- FIG1K_LEFT; to[["bottom"]] <- to[["bottom"]] + 1 }   # the page is 1 pt taller, the axes stay
  if (panel == "1J") to <- to + c(top = FIG1J_DOWN, right = 0, bottom = 6 - FIG1J_DOWN, left = 0)[names(to)]
  old <- grid::convertUnit(ggplot2::calc_element("plot.margin", ggplot2:::plot_theme(plot)), "bigpts", valueOnly = TRUE)
  m <- old + to - now
  plot <- plot + ggplot2::theme(plot.margin = ggplot2::margin(m[1L], m[2L], m[3L], m[4L], "bigpts"))
  stopifnot("A plotting area moved" = max(abs(fig1_edges(msp_type_rules(plot), page) - to)) < .02)
  message(sprintf("%s pinned; margins (t r b l) %s pt", panel, paste(round(m, 2), collapse = " ")))
  plot
}
