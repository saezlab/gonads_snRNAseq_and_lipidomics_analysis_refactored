# The lines, frames and heading that lie between the linked panels of Figures 1, 3 and 4, and of the old Figure 2.
#
#   Rscript scripts/reports/figure_connectors.R                 # to Figure1/, Figure3/, Figure4/ and orphaned_panels/
#   Rscript scripts/reports/figure_connectors.R --output=DIR    # to a scratch directory
#
# Until 25 December 2026 these were the last hand-drawn parts of the main figures apart from the panel
# letters. None belongs to one panel: each runs from one linked page to another, or heads several, so a
# panel's own PDF cannot hold it. They are drawn here on a transparent page of the whole artboard, 612 x
# 792 pt, so that the link goes in at 100% with its top left corner on the artboard's, below the panels:
#
#   Figure1_connectors.pdf   gonadal sex columns of 1A to the labels of 1B; the class brackets of 1D, their
#                            lines, the frames of 1E to 1H and their one color key
#   old_Figure2_connectors.pdf   the sci-RNA-seq arm of old 2A to the five cell types of old 2B; it left the figure with
#                            them and is kept in results/figure_panels/orphaned_panels/
#   Figure3_connectors.pdf   "Top 3 correlated genes per lipid" of 3A to the network of 3B
#   Figure4_connectors.pdf   the box and heading SCI-RNA-SEQ of 4A to 4C; the headings XENIUM over 4D and 4E and SPATIAL LIPIDOMICS over 4F; the box
#                            round the Xenium panels 4D and 4E and the L round 4F to 4K; the
#                            lines from the two lipid rows of 4I to the axis titles of their plots in 4J
#
# They are not manuscript panels, so they have no entry in docs/manuscript_index.json. Their checksums are in
# results/figure_panels/connector_manifest.csv, which this script writes and
# scripts/maintenance/build_analysis_index.py checks.
#
# WHAT THE DATA DECIDE. The rows of 1D are the lipid classes in the order of their enrichment score, so the
# four brackets are placed from the panel itself: its plot is rebuilt and the rows of SM, BMP, PG and TG are
# read from its layout. The hand-drawn brackets had drifted up to 1.3 pt from their rows. The five arrows of
# Figure 2 need the five cell types of old 2B in the order the panel draws them, which is asserted.
#
# WHAT THE ARTWORK'S LAYOUT DECIDES. Everything else is geometry from FCGL_Fig1.ai to FCGL_Fig4.ai (saved 25
# December 2026), in artboard points. If a panel is moved in Illustrator, its position below has to follow.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/reports/render_saved_manuscript_panels.R")   # the readers and Figures 1D-1H; runs nothing here

CONNECTOR_PAGE <- c(0, 0, 612, 792)

connector_path <- function(x, y, pt = .5) {
  ggplot2::annotate("path", x = x, y = y, linewidth = msp_linewidth(pt), linejoin = "mitre", lineend = "butt")
}

# SUB-PIXEL PHASE, 27 December 2026. James: "1e: the first segment of the line connecting the panel to D
# has a different thickness to the rest." It is not in the vector - every segment of the 1E connector is
# drawn at pt = .5 and measures 0.5 pt at 400 dpi - it is in the raster the manuscript Google Doc is
# given. That render is 200 dpi (publish_supp_figure_pngs.py, and the Stop hook that renders the main
# figures), where 0.5 pt is 1.389 px, so where a stroke's centre falls on the pixel grid decides whether
# it is laid down as one pixel row or two. Measured on the committed page: the horizontal at the 1D end
# of the 1E connector sits at y = 88.2 pt, exactly a pixel boundary, and covers two full pixel rows,
# while 1F's sits at y = 136.8 pt, inside a pixel, and covers one. Two rows against one is a doubling,
# and it is what reads as a thicker first segment.
#
# connector_snap_pt() moves a coordinate to the centre of the pixel row it already falls in, which is at
# most half a pixel, 0.18 pt. Figure 1 has used fig1_snap() and 0.4 pt since 31 December 2026 (figure_1_helpers.R): its grid gives every
# line one phase at 100, 200 and 300 dpi. The coordinates that go through either function land on the same phase and are laid down as one pixel row each - the way the segments
# James is content with already render. The 0.5 pt weight is unchanged, and so is the PDF the printer
# gets, to within 0.18 pt.
CONNECTOR_DOC_DPI <- 200
connector_snap_pt <- function(v) (floor(v * CONNECTOR_DOC_DPI / 72) + .5) * 72 / CONNECTOR_DOC_DPI

# PAINTED OVER, 28 December 2026. assemble_main_figures.py merges the connector page first and the
# panels on top of it ("connectors underneath"), so any connector ink that falls inside the PAGE
# rectangle of a panel - not its ink, its whole rectangle, blank margins included - is hidden the
# moment that panel's background is opaque. Figure 1's four class brackets were lost this way from
# the day they were drawn: the spine at x 407.58 is 0.8 pt inside Figure 1D's page, which ends at
# 408.40, and 1D's blank right margin painted the column out. The cure was to give 1D a transparent
# page (saved_panels_lipids.R), and this is the check that would have caught it.
#
# A panel may be exempted BY NAME, and 1D is: its bracket column is deliberately inside 1D's page
# and shows through it. An exemption that has to be written down is what makes the next instance of
# this visible rather than silent.
connector_assert_not_painted_over <- function(ink, figure, exempt = character(),
                                              layout = "results/figure_panels/main_figure_layout.csv") {
  if (!file.exists(layout)) return(invisible(NULL))
  rows <- utils::read.csv(layout, stringsAsFactors = FALSE)
  rows <- rows[rows$figure == figure & rows$kind != "connectors", ]
  rows$panel <- sub("^Fig", "", rows$reference)
  rows <- rows[!rows$panel %in% paste0(figure, exempt) & !rows$panel %in% exempt, ]
  hidden <- vapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i, ]
    any(ink$x > r$left_pt & ink$x < r$left_pt + r$width_pt &
      ink$y > r$top_pt & ink$y < r$top_pt + r$height_pt)
  }, logical(1L))
  if (any(hidden)) stop("Connector ink of Figure ", figure, " falls inside the page of ",
    paste(rows$reference[hidden], collapse = ", "),
    ", which the assembler draws over it; move the connector, give that panel a transparent page, ",
    "or exempt it by name here.", call. = FALSE)
  invisible(NULL)
}

## ---- Figure 1 ----------------------------------------------------------------

FIG1D_AT <- c(left = 225.40, top = 19.69)              # the link of Figure 1D on the artboard
# The bracket at each class row of Figure 1D. x is the artwork's. The arms were 1.5 pt deep and the
# span a fixed 12.54 pt until 27 December 2026, which read as a tick rather than a bracket and bore no
# relation to the row it marked. James: "please add a square bracket (as in 3b and 3c to the right of the
# hepatocyte part of the ridge plots) of the same width as the lipid species cloud", and "they should be
# vertical, one per row and 4 rows in total, facing toward D and away from E-H" - which is the orientation
# this bracket already had, so the work was depth and span.
#
# DEPTH is copied from the brackets this paper already draws beside ridge-style rows: the inner
# pericentral and outer periportal brackets of fcg_composition_panel() in cohort_panels_fcg.R, Figure 4A.
# Measured on the committed results/figure_panels/Figure4/Figure4A.pdf, their spines stand at x = 153.668
# and 171.125 and every arm is 1.871 pt long. (Figure 2E is now a gonadectomy scatter and old 3D a design
# schematic, so the brackets James remembers are these.)
#
# SPAN is no longer a constant: each bracket is as tall as the ink of its own class's species cloud in
# Figure 1D, measured from the rebuilt panel by connector_class_rows() - the jitter the points actually
# take, plus a point's diameter - rather than typed in.
FIG1_BRACKET <- c(x = 407.58, depth = 1.871)
FIG1_BUS_X <- 442.21                                   # the vertical run between brackets and frames
FIG1_FRAMES <- data.frame(class = c("TG", "PG", "BMP", "SM"), panel = c("1E", "1F", "1G", "1H"),
  top = c(21.264, 155.460, 289.656, 423.852), entry = c(70.45, 208.40, 346.35, 484.30), stringsAsFactors = FALSE)
FIG1_FRAME <- c(left = 456.623, width = 144.729, height = 125)
# From the columns "ovaries" and "testes" of 1A down to "Gonadal female" and "Gonadal male" in 1B.
FIG1_COLUMNS <- data.frame(x = c(68.079, 114.401), y = 144.704 + 13.68, xend = c(84.1, 144.1), yend = 181.137 + 10.525)

# The artboard height of each class row of Figure 1D, and the height of its species cloud, from the
# layout ggplot2 gives the rebuilt panel. Returns a data frame: class, row (the artboard y of the row's
# centre) and half (half the ink height of that class's cloud, in points).
#
# The cloud's ink is the jitter the points were actually given - position_jitter is seeded, so this is a
# measurement and not a bound - plus one point's diameter, half above the topmost centre and half below
# the bottom one. A point is drawn at 0.75 of its fontsize, which is ggplot's size * .pt + stroke *
# .stroke / 2; at Figure 1D's size = .95 that is 2.74 pt, against 2.64 pt measured on the committed
# panel rasterised at 600 dpi, the difference being the soft edge the threshold cuts off.
connector_class_rows <- function(result, at = FIG1D_AT) {
  page <- floor(c(result$width, result$height) / 25.4 * 72)       # cairo cuts a page to whole points
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = page[1L] / 72, height = page[2L] / 72, family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) })
  plot <- msp_reference_lines_on_top(result$plot)
  built <- ggplot2::ggplot_build(plot)
  table <- ggplot2::ggplot_gtable(built)
  cell <- table$layout[table$layout$name == "panel", ]
  heights <- grid::convertHeight(table$heights, "pt", valueOnly = TRUE) * 72 / 72.27
  above <- sum(heights[seq_len(cell$t - 1L)])
  below <- sum(heights[-seq_len(cell$b)])
  range <- built$layout$panel_params[[1L]]$y.range
  classes <- built$layout$panel_params[[1L]]$y$get_labels()
  classes <- sub(".*[*][*][(](.+)[)][*][*]$", "\\1", classes)
  row <- (range[2L] - seq_along(classes)) / diff(range)
  points <- Filter(function(d) all(c("y", "size", "stroke", "shape") %in% names(d)), built$data)
  stopifnot("Figure 1D no longer has a layer of points to measure its species clouds on" =
    length(points) >= 1L)
  points <- points[[which.max(vapply(points, nrow, integer(1L)))]]
  per_pt <- (page[2L] - above - below) / diff(range)              # page points per class row
  diameter <- .75 * (points$size * ggplot2::.pt + points$stroke * ggplot2::.stroke / 2)
  index <- seq_along(classes)
  half <- vapply(index, function(i) {
    ink <- abs(points$y - i) * per_pt + diameter / 2
    stopifnot("A class of Figure 1D has no species to measure" = any(points$y > i - .5 & points$y < i + .5))
    max(ink[points$y > i - .5 & points$y < i + .5])
  }, numeric(1L))
  data.frame(class = classes, row = at[["top"]] + above + row * (page[2L] - above - below),
    half = half, stringsAsFactors = FALSE)
}

connectors_1 <- function(io, paths) {
  rows <- connector_class_rows(msp_lipids("1D", io, paths))
  d <- FIG1_FRAMES
  stopifnot("A class with its own panel is not a row of Figure 1D" = all(d$class %in% rows$class))
  d$row <- rows$row[match(d$class, rows$class)]
  d$half <- rows$half[match(d$class, rows$class)]
  # Every axis-parallel coordinate lands on the page grid of 0.72 n + 0.24 pt nearest to it, so that no
  # segment of a connector is rasterised twice as wide as the segment beside it. See
  # fig1_snap() in figure_1_helpers.R; the shift is at most 0.36 pt and nothing else about the geometry moves.
  bracket_x <- fig1_snap(FIG1_BRACKET[["x"]])
  bracket_arm <- fig1_snap(FIG1_BRACKET[["x"]] - FIG1_BRACKET[["depth"]])
  bus_x <- fig1_snap(FIG1_BUS_X)
  frame_left <- fig1_snap(FIG1_FRAME[["left"]])
  frame_right <- fig1_snap(FIG1_FRAME[["left"]] + FIG1_FRAME[["width"]])
  d$entry <- ifelse(abs(d$entry - d$row) < 3, d$row, d$entry)   # no step too small to read as one
  d$row <- fig1_snap(d$row)
  d$entry <- fig1_snap(d$entry)
  d$bracket_top <- fig1_snap(d$row - d$half)
  d$bracket_bottom <- fig1_snap(d$row + d$half)
  frame_top <- fig1_snap(d$top)
  frame_bottom <- fig1_snap(d$top + FIG1_FRAME[["height"]])
  stopifnot(
    "Figures 1E to 1H are not in the order of their rows in Figure 1D, so their lines would cross" =
      !is.unsorted(d$row, strictly = TRUE),
    "The line of one class runs into the next in Figure 1" =
      all(utils::head(pmax(d$row, d$entry), -1L) + 1 < utils::tail(pmin(d$row, d$entry), -1L)),
    "A line of Figure 1 misses its frame" = all(d$entry > d$top & d$entry < d$top + FIG1_FRAME[["height"]]),
    "A bracket of Figure 1 is shorter than the tick it replaced" = all(2 * d$half > 12.54),
    "A bracket of Figure 1 reaches into the row above or below it" =
      all(utils::head(d$bracket_bottom, -1L) < utils::tail(d$bracket_top, -1L)),
    "A bracket of Figure 1 is wider than it is tall" = FIG1_BRACKET[["depth"]] < min(2 * d$half),
    "Figure 1's connector coordinates are not all on the page grid" =
      all(abs(((c(bracket_x, bracket_arm, bus_x, frame_left, frame_right, d$row, d$entry,
        d$bracket_top, d$bracket_bottom, frame_top, frame_bottom) - .24) / .72 + .5) %% 1 - .5) < 1e-6))
  layers <- c(
    lapply(seq_len(nrow(FIG1_COLUMNS)), function(i) with(FIG1_COLUMNS[i, ], connector_path(c(x, xend), c(y, yend), .4))),
    lapply(seq_len(nrow(d)), function(i)
      connector_path(c(bracket_arm, bracket_x, bracket_x, bracket_arm),
        c(d$bracket_top[i], d$bracket_top[i], d$bracket_bottom[i], d$bracket_bottom[i]), .4)),
    lapply(seq_len(nrow(d)), function(i)
      connector_path(c(bracket_x, bus_x, bus_x, frame_left),
        c(d$row[i], d$row[i], d$entry[i], d$entry[i]), .4)),
    list(ggplot2::annotate("rect", xmin = frame_left, xmax = frame_right,
      ymin = frame_top, ymax = frame_bottom, fill = NA, colour = "black",
      linewidth = msp_linewidth(.2), linejoin = "mitre")))
  # Every segment above, sampled densely enough that a segment crossing a panel's page cannot slip
  # between two samples: the narrowest panel of Figure 1 is 109 pt wide, and no sample is more than
  # a point from the next.
  #
  # Two panels are exempt, and a panel qualifies ONLY when its saved page is transparent, so that
  # connector ink under it still reaches the reader. 1D: given a transparent page on 28 December
  # 2026 precisely so the four class brackets show through its right margin. 1A: its page carries no
  # background fill at all (checked in Figure1A.pdf - the content stream opens straight on the
  # schematic's rectangles), and the two column connectors start 2.56 pt inside its lower edge at
  # y 144.704, at the schematic's own ink; both are visible in the assembled figure from y 145.5
  # down. Any other panel named here would be hiding ink, which is the bug this check exists for.
  segment <- function(x, y) {
    n <- max(2L, ceiling(max(abs(diff(x)), abs(diff(y)))))
    data.frame(x = stats::approx(seq_along(x), x, n = n * length(x))$y,
      y = stats::approx(seq_along(y), y, n = n * length(y))$y)
  }
  ink <- do.call(rbind, c(
    lapply(seq_len(nrow(FIG1_COLUMNS)), function(i)
      segment(c(FIG1_COLUMNS$x[i], FIG1_COLUMNS$xend[i]), c(FIG1_COLUMNS$y[i], FIG1_COLUMNS$yend[i]))),
    lapply(seq_len(nrow(d)), function(i) segment(c(bracket_arm, bracket_x, bracket_x, bracket_arm),
      c(d$bracket_top[i], d$bracket_top[i], d$bracket_bottom[i], d$bracket_bottom[i]))),
    lapply(seq_len(nrow(d)), function(i) segment(c(bracket_x, bus_x, bus_x, frame_left),
      c(d$row[i], d$row[i], d$entry[i], d$entry[i]))),
    lapply(seq_along(frame_top), function(i) segment(
      c(frame_left, frame_right, frame_right, frame_left, frame_left),
      c(frame_top[i], frame_top[i], frame_bottom[i], frame_bottom[i], frame_top[i])))))
  layers <- c(layers, list(ggplot2::annotation_custom(fig1_fc_key(frame_right, max(frame_bottom) + 6.5))))
  connector_assert_not_painted_over(ink, figure = 1L, exempt = c("1A", "1D"))
  msp_artboard_panel(layers, list(brackets = d), CONNECTOR_PAGE, bg = "transparent")
}

## ---- Figure 2 ----------------------------------------------------------------

FIG2_TREE <- c(start = 212.756, bus = 244.348, tip = 279.700)
# 28 December 2026: the five arrows take the one connector arrow of the paper - a 0.4 pt line and
# msp_page_arrow's head, 2.76 pt long and 1.6 pt half-width. They were a 0.5 pt line with a 3.454 x 3.989 pt
# head, the last weight left from the artwork.
FIG2_HEAD <- c(width = 3.2, depth = 2.76)
FIG2_LINE <- .4
FIG2_ROWS <- c(Hep = 32.610, End = 59.823, Imm = 87.037, Ste = 114.250, Cho = 141.464)
FIG2_TRUNK <- "Ste"          # the sci-RNA-seq pictogram of old 2A stands at the height of this row

connectors_2 <- function() {
  stopifnot("old Figure 2B does not draw the five cell types in the order its arrows expect" =
    identical(unname(msp_cell_types), names(FIG2_ROWS)),
    # These five are built from a line and a polygon rather than from msp_page_arrow(), so
    # tests/test_panel_arrow_weight.R, which reads the arrow helpers' arguments, cannot see them.
    # They are held to the same rule here: one 0.4 pt shaft and that helper's head.
    "The arrows of the old Figure 2 are no longer the paper's one connector arrow" =
      FIG2_LINE == .4 && FIG2_HEAD[["depth"]] == 2.76 && FIG2_HEAD[["width"]] == 2 * 1.6)
  y <- unname(FIG2_ROWS)
  tip <- FIG2_TREE[["tip"]]
  base <- tip - FIG2_HEAD[["depth"]]
  heads <- data.frame(arrow = rep(seq_along(y), each = 3L), x = rep(c(base, tip, base), length(y)),
    y = rep(y, each = 3L) + rep(c(-.5, 0, .5) * FIG2_HEAD[["width"]], length(y)))
  layers <- c(
    list(msp_line_pt(FIG2_TREE[["start"]], FIG2_ROWS[[FIG2_TRUNK]], FIG2_TREE[["bus"]], FIG2_ROWS[[FIG2_TRUNK]], FIG2_LINE),
      connector_path(c(base + .5, FIG2_TREE[["bus"]], FIG2_TREE[["bus"]], base + .5), rep(range(y), each = 2L), FIG2_LINE),
      msp_line_pt(FIG2_TREE[["bus"]], y[2:4], base + .5, y[2:4], FIG2_LINE),
      ggplot2::geom_polygon(data = heads, ggplot2::aes(x, y, group = arrow), fill = "black")))
  msp_artboard_panel(layers, list(rows = data.frame(cell_type = names(FIG2_ROWS), y = y)), CONNECTOR_PAGE,
    bg = "transparent")
}

## ---- Figures 3 and 4 ---------------------------------------------------------

connectors_3 <- function() {
  # Its last stretch, with the arrowhead, is drawn inside Figure 3B, 33.48 pt below the top of its page. Each segment
  # sits in the middle of a band of the 0.72 pt lattice shared by 200 and 300 dpi where a 0.4 pt line is always 1 px
  # and 2 px wide (0.18 to 0.30 or 0.42 to 0.54 pt), so the whole arrow rasterises to one weight.
  line <- data.frame(x = c(266.27, 288.96, 288.96, 329.18), y = c(186.96, 186.96, 50.88, 50.88))
  msp_artboard_panel(list(connector_path(line$x, line$y, .4)), list(line = line), CONNECTOR_PAGE, bg = "transparent")
}

# FIGURE 4'S TWO BOXES, 28 December 2026. James: "put a box (theme-wise the same as the ones around I
# and J) around F-G; put a box around D-J (get rid of the ones currently around I and J)" - in the letters
# of that morning, which the relettering of the same day turned into the merged Xenium panel D and the whole
# of D to I. The boxes the theme is copied from were drawn inside the two MALDI image panels by
# scripts/core/maldi_msi/figure_4ij_expt4.py and are gone from there; a box that spans several panels cannot
# live in one panel's page, so both are drawn here, on the whole-artboard connector page. Theme: no fill,
# black, 0.2 pt, mitred corners - the frames of Figures 1E to 1H above, and as near as this page can come to
# the 0.24 pt (one 300 dpi pixel) the removed frames were drawn at.
#
# WHAT THE NUMBERS ARE. The ink extent of every panel inside each box, measured with
# gs -sDEVICE=bbox on the committed panel PDFs and offset by that panel's place in
# results/figure_panels/main_figure_layout.csv, together with the panel letters and the two 12 pt assay
# headings, which the boxes have to enclose as well. On 28 December 2026 those extents were:
#
#   inner, round the Xenium panels D and E     x 233.579 (letter D) to 590.640 (the scatter)
#                                              y 256.110 (the cap of letter D) to 443.738 (the scatter)
#   outer, round F to L                        x  12.157 (letter F) to 590.572
#                                              y 256.110 to 738.662 (the two MALDI image panels)
#
# THE OUTER BOX IS AN L SINCE 28 DECEMBER 2026. James: "fig5: i dont want a rectangle around the entire
# E-I... i want one around D (leave as is) and a second, L-shaped one curving around the left side of D".
# So the outer ring is the same rectangle with its top-right corner cut away where D sits: it runs down the
# left column, turns under D and carries on along the foot of the figure, and D is outside it. The Xenium
# pair is no longer boxed twice; it stands in the notch, with the two rules 5 pt apart on both of the
# notch's edges, which is the clearance they already keep elsewhere on this page.
#
# The notch is DERIVED from the Xenium box rather than written down, so that moving Figure 4D moves the
# notch with it and the 5 pt clearance cannot go stale: FIG5_NOTCH_CLEARANCE_PT out from the padded Xenium
# box on its left and its underside. The Xenium box itself moved on the same day - James, answer 17: "move
# Figure 5D right into the white space ... and loosen the Xenium box, which is too tight around its content
# today" - so its left edge follows 4D's letter from 213.579 to 233.579 and its pad goes from 2 pt to 6 pt.
# Its top and right edges, padding included, are level with those of the L.
#
# The padding is 6 pt on the inner box and 7 pt on the outer. The outer box reaches 597.57 pt, past the
# 590.64 pt that Figure 4's panel ink shares with the other main figures; Figure 1's frames already run to
# 601.35 pt, so a frame is allowed out there where a panel is not, and the artboard's art span ends at
# 598.92 pt.
FIG5_BOXES <- data.frame(
  box = c("xenium", "outer"),
  left = c(233.579, 12.157), top = c(255.110, 256.110),
  right = c(591.572, 590.572), bottom = c(443.738, 738.662),
  pad = c(6, 7), stringsAsFactors = FALSE)

# What a heading is centred on, in points from the left of the panel's own page: the middle of the plot of 4D, and
# the middle of the ink of 4F (gs -sDEVICE=bbox).
FIG5_INK_CENTRE_PT <- c(Fig4D = 102.30, Fig4F = 78.30)

# The lines from 4I to 4J, in points on the page of each panel: the right edge of the male images and the middles of the
# two lipid rows of 4I, and where the lines end on 4J's page, just before the y axis title.
FIG5_I_TO_J <- list(image_right = 164.44, row_middle = c(130.16, 214.04), end = 2.6)

# How far the L's notch stands off the Xenium box, on both of the notch's edges.
FIG5_NOTCH_CLEARANCE_PT <- 5

# Ray casting on the ring itself, so that the test and the drawn path can never drift apart: a letter is
# inside the L if the polygon actually drawn encloses it. x and y are the ring's vertices, open (the drawing
# closes it); the ring is rectilinear here but nothing below assumes that.
fig5_point_in_ring <- function(px, py, x, y) {
  vapply(seq_along(px), function(k) {
    j <- length(x); inside <- FALSE
    for (i in seq_along(x)) {
      if ((y[i] > py[k]) != (y[j] > py[k]) &&
          px[k] < (x[j] - x[i]) * (py[k] - y[i]) / (y[j] - y[i]) + x[i])
        inside <- !inside
      j <- i
    }
    inside
  }, logical(1L))
}

connectors_4 <- function(layout = "results/figure_panels/main_figure_layout.csv") {
  # The two assay headings, 12 pt Arial Bold on one baseline, each centred on what stands under it (James, 29 December
  # 2026): SPATIAL LIPIDOMICS on the left arm of the L, which 4F is centred in, and XENIUM on 4D's plot. XENIUM was in the scatter's own page until 29 December 2026, when the Cyp2c38 images became panel D and
  # took the left of the box: a heading that names both panels stands at the start of their row. SCI-RNA-SEQ is
  # centred on the box of the top row, whose three panels it names. Drawn as grobs because the 7 to 9 pt rule for panel text applies to text layers.
  letters <- utils::read.csv(layout)
  letters <- letters[letters$figure == "4" & nzchar(trimws(letters$letter)), ]
  pages <- utils::read.csv(layout)
  images <- pages[pages$reference == "Fig4E", ]
  plot_top <- pages$top_pt[pages$reference == "Fig4D"] + 27.5   # the ink of the scatter (gs -sDEVICE=bbox)
  centre_of <- function(reference) pages$left_pt[pages$reference == reference] + FIG5_INK_CENTRE_PT[[reference]]
  boxes <- FIG5_BOXES
  boxes$left <- connector_snap_pt(boxes$left - boxes$pad)
  boxes$top <- connector_snap_pt(boxes$top - boxes$pad)
  boxes$right <- connector_snap_pt(boxes$right + boxes$pad)
  boxes$bottom <- connector_snap_pt(boxes$bottom + boxes$pad)
  xenium <- which(boxes$box == "xenium")
  outer <- which(boxes$box == "outer")

  # The L, clockwise from its top left corner, open; connector_path() closes it. The notch's two edges are
  # the Xenium box's left edge and underside, each moved FIG5_NOTCH_CLEARANCE_PT out, and the corner between
  # them is square and mitred - answer 14, matching the box round D and every other rule in the paper.
  notch_x <- connector_snap_pt(boxes$left[xenium] - FIG5_NOTCH_CLEARANCE_PT)
  notch_y <- connector_snap_pt(boxes$bottom[xenium] + FIG5_NOTCH_CLEARANCE_PT)
  # The box of the top row spans the two below it and stands off them by the clearance of the notch.
  top_row <- c(left = boxes$left[outer], top = connector_snap_pt(4.4), right = boxes$right[outer],
    bottom = connector_snap_pt(boxes$top[outer] - FIG5_NOTCH_CLEARANCE_PT))
  heading <- data.frame(
    centre = c((boxes$left[outer] + notch_x) / 2, centre_of("Fig4D"), (top_row[["left"]] + top_row[["right"]]) / 2),
    baseline = c(267.61, 267.61, 22.9), label = c("SPATIAL LIPIDOMICS", "XENIUM", "SCI-RNA-SEQ"))
  heading_widths <- vapply(heading$label, msp_width_pt, numeric(1L), size = 12, face = "bold")
  heading$x <- heading$centre - heading_widths / 2
  heading_width <- heading_widths[[1L]]
  text <- msp_page_text(heading$label, heading$x, heading$baseline, 12, face = "bold")
  ring_x <- c(boxes$left[outer], notch_x, notch_x, boxes$right[outer], boxes$right[outer], boxes$left[outer])
  ring_y <- c(boxes$top[outer], boxes$top[outer], notch_y, notch_y, boxes$bottom[outer], boxes$bottom[outer])

  # A letter counts as held by the L when both the foot and the cap top of its first glyph are inside the
  # ring; the letters are set in their own sizes, so the cap line is taken from the layout.
  cap <- .716 * letters$letter_size_pt
  held <- fig5_point_in_ring(letters$letter_x_pt, letters$letter_baseline_pt, ring_x, ring_y) &
    fig5_point_in_ring(letters$letter_x_pt, letters$letter_baseline_pt - cap, ring_x, ring_y)
  stopifnot(
    "Figure 4F is not centred in the left arm of the L" = abs(centre_of("Fig4F") - heading$centre[1L]) < .3,
    "A box of Figure 4 is wider than the artboard's art span" = all(boxes$right < 598.92),
    "A box of Figure 4 runs off the page" = all(boxes$left > 0 & boxes$top > 0 & boxes$bottom < 792),
    # The notch is cut out of the ring, so the Xenium box now stands OUTSIDE the L, in the cut-out, and the
    # two rules run alongside each other only on the notch's two edges. 5 pt there, as everywhere else on
    # this page, and the Xenium box must not reach past the cut-out into the L's own ground.
    "The Figure 4 notch does not clear the Xenium box by 5 pt on both edges" =
      isTRUE(all.equal(boxes$left[xenium] - notch_x, FIG5_NOTCH_CLEARANCE_PT, tolerance = .2)) &&
      isTRUE(all.equal(notch_y - boxes$bottom[xenium], FIG5_NOTCH_CLEARANCE_PT, tolerance = .2)),
    "The Xenium box of Figure 4 leaves the notch the L cuts for it" =
      boxes$top[xenium] == boxes$top[outer] & boxes$right[xenium] == boxes$right[outer],
    "A box of Figure 4 clips the SPATIAL LIPIDOMICS heading" =
      all(fig5_point_in_ring(heading$x[1L] + c(0, heading_width), rep(heading$baseline[1L], 2L), ring_x, ring_y)) &&
      all(fig5_point_in_ring(heading$x[1L] + c(0, heading_width), rep(heading$baseline[1L] - .716 * 12, 2L),
        ring_x, ring_y)),
    # The boxes are drawn from measurements, so the thing that moves them is a panel moving in the layout.
    # F to K must all be inside the L and D and E outside it, and it fails here if a letter is added, moved or
    # relettered without the boxes being measured again.
    "The L of Figure 4 does not hold exactly F to K" =
      identical(sort(letters$letter[held]), c("F", "G", "H", "I", "J", "K")),
    "Figure 4E's images hang below the L's underside" =
      nrow(images) == 1L && images$top_pt + images$height_pt < notch_y,
    "The top row of Figure 4 does not hold exactly A to C" = identical(sort(letters$letter[
      letters$letter_baseline_pt < top_row[["bottom"]] & letters$letter_baseline_pt - cap > top_row[["top"]]]), c("A", "B", "C")),
    "The XENIUM heading of Figure 4 runs into the plot under it" =
      heading$baseline[2L] + 2 < plot_top)
  # THE SAME CHECK FIGURE 1 HAS, extended to Figure 4 on 28 December 2026, because Figure 4 had the
  # same fault and nobody was looking: the L's bottom rule at 745.66 pt sits inside Figure 4H's page
  # (571.024 to 746.02) and 4H's opaque white page painted it out, which is exactly what James saw
  # ("4G: the box is cropped below the plot"). 4H's page is transparent now (24_maldi_msi.R), so it
  # is exempt by name as Figure 1D is; every other panel of the figure must keep clear of the rules.
  # The ring and the Xenium box are sampled on a fine grid, as Figure 1's brackets are.
  edge <- function(x0, y0, x1, y1) {
    n <- max(2L, ceiling(max(abs(x1 - x0), abs(y1 - y0))))
    data.frame(x = seq(x0, x1, length.out = n), y = seq(y0, y1, length.out = n))
  }
  closed_x <- c(ring_x, ring_x[1L]); closed_y <- c(ring_y, ring_y[1L])
  box_x <- boxes[xenium, c("left", "right", "right", "left", "left")]
  box_y <- boxes[xenium, c("top", "top", "bottom", "bottom", "top")]
  at <- function(reference) unlist(pages[pages$reference == reference, c("left_pt", "top_pt")])
  top_x <- unname(top_row[c("left", "right", "right", "left", "left")])
  top_y <- unname(top_row[c("top", "top", "bottom", "bottom", "top")])
  link <- FIG5_I_TO_J
  start_x <- at("Fig4I")[[1L]] + link$image_right
  end_x <- connector_snap_pt(at("Fig4J")[[1L]] + link$end)
  bus_x <- connector_snap_pt((start_x + end_x) / 2)
  row_y <- connector_snap_pt(at("Fig4I")[[2L]] + link$row_middle)
  plot_y <- connector_snap_pt(at("Fig4J")[[2L]] + MSP_PC_PP_TOP + unname(MSP_PC_PP_ZERO))
  stopifnot("The lines from Figure 4I to 4J have no room between the panels" = end_x - start_x > 12)
  links <- lapply(1:2, function(i)
    connector_path(c(start_x, bus_x, bus_x, end_x), c(row_y[i], row_y[i], plot_y[i], plot_y[i])))
  link_ink <- do.call(rbind, lapply(1:2, function(i) rbind(edge(start_x + .1, row_y[i], bus_x, row_y[i]),
    edge(bus_x, row_y[i], bus_x, plot_y[i]), edge(bus_x, plot_y[i], end_x, plot_y[i]))))
  ink <- do.call(rbind, c(list(link_ink),
    lapply(seq_len(length(closed_x) - 1L), function(i)
      edge(closed_x[i], closed_y[i], closed_x[i + 1L], closed_y[i + 1L])),
    lapply(1:4, function(i)
      edge(box_x[[i]], box_y[[i]], box_x[[i + 1L]], box_y[[i + 1L]])),
    lapply(1:4, function(i) edge(top_x[i], top_y[i], top_x[i + 1L], top_y[i + 1L]))))
  connector_assert_not_painted_over(ink, figure = 4L, exempt = c("4D", "4H", "4I", "4J"))
  rect <- ggplot2::annotate("rect", xmin = boxes$left[xenium], xmax = boxes$right[xenium],
    ymin = boxes$top[xenium], ymax = boxes$bottom[xenium], fill = NA, colour = "black",
    linewidth = msp_linewidth(.2), linejoin = "mitre")
  msp_artboard_panel(list(ggplot2::annotation_custom(text), rect,
      connector_path(c(ring_x, ring_x[1L]), c(ring_y, ring_y[1L]), .2),
      connector_path(top_x, top_y, .2), links),
    list(heading = heading, boxes = boxes,
      ring = data.frame(x = ring_x, y = ring_y)),
    CONNECTOR_PAGE, bg = "transparent")
}

## ---- run ----------------------------------------------------------------------

connectors_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_connectors.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels"
  index <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
  sections <- stats::setNames(vapply(index$sections, `[[`, character(1L), "folder"),
    vapply(index$sections, `[[`, character(1L), "id"))
  pages <- list(connectors_1(msp_readers(), msp_file_paths(analysis_current(), sections)),
    connectors_2(), connectors_3(), connectors_4())
  # The figure each page belongs to. The second page left the figures with the panels it linked; the
  # merged Figure 2 has no connector page.
  belongs_to <- c("Figure1", "orphaned_panels", "Figure3", "Figure4")
  stems <- c("Figure1_connectors", "old_Figure2_connectors", "Figure3_connectors", "Figure4_connectors")
  stopifnot(length(belongs_to) == length(pages), length(stems) == length(pages))
  for (i in seq_along(pages)) {
    folder <- if (length(args)) output else file.path(output, belongs_to[i])
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    manuscript_panel_graphics(pages[[i]]$plot, file.path(folder, stems[i]),
      pages[[i]]$width, pages[[i]]$height, pages[[i]]$bg)
  }
  if (!length(args)) {
    files <- file.path(belongs_to, paste0(stems, ".pdf"))[belongs_to != "orphaned_panels"]
    utils::write.csv(data.frame(file = files, sha256 = vapply(file.path(output, files),
      function(file) digest::digest(file = file, algo = "sha256"), character(1L))),
      file.path(output, "connector_manifest.csv"), row.names = FALSE, quote = FALSE)
  }
  print(pages[[1L]]$data$brackets)
  message("Four connector pages, for Figures 1, 3 and 4 and the old Figure 2, 612 x 792 pt, top left 0, 0 on each artboard")
  invisible(pages)
}

if (sys.nframe() == 0L) connectors_run()
