# The lines, frames and heading that lie between the linked panels of Figures 1, 2, 4 and 5.
#
#   Rscript scripts/reports/figure_connectors.R                 # to results/figure_panels/Figure1/ ... Figure5/
#   Rscript scripts/reports/figure_connectors.R --output=DIR    # to a scratch directory
#
# Until 25 December 2026 these were the last hand-drawn parts of the main figures apart from the panel
# letters. None belongs to one panel: each runs from one linked page to another, or heads several, so a
# panel's own PDF cannot hold it. They are drawn here on a transparent page of the whole artboard, 612 x
# 792 pt, so that the link goes in at 100% with its top left corner on the artboard's, below the panels:
#
#   Figure1_connectors.pdf   gonadal sex columns of 1A to the labels of 1B; the class brackets of 1D, their
#                            lines, and the frames of 1E to 1H
#   Figure2_connectors.pdf   the sci-RNA-seq arm of 2A to the five cell types of 2B
#   Figure4_connectors.pdf   "Top 3 correlated genes per lipid" of 4A to the network of 4B
#   Figure5_connectors.pdf   the heading "MALDI-MS IMAGING" over 5E, 5F, 5H and 5I; the box round the
#                            merged Xenium panel 5D and the box round 5D to 5I
#
# They are not manuscript panels, so they have no entry in docs/manuscript_index.json. Their checksums are in
# results/figure_panels/connector_manifest.csv, which this script writes and
# scripts/maintenance/build_analysis_index.py checks.
#
# WHAT THE DATA DECIDE. The rows of 1D are the lipid classes in the order of their enrichment score, so the
# four brackets are placed from the panel itself: its plot is rebuilt and the rows of SM, BMP, PG and TG are
# read from its layout. The hand-drawn brackets had drifted up to 1.3 pt from their rows. The five arrows of
# Figure 2 need the five cell types of 2B in the order the panel draws them, which is asserted.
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
# most half a pixel, 0.18 pt. Every axis-parallel coordinate of Figure 1's connectors goes through it, so
# all of them land on the same phase and are laid down as one pixel row each - the way the segments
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
# pericentral and outer periportal brackets of fcg_composition_panel() in cohort_panels_fcg.R, Figure 5A.
# Measured on the committed results/figure_panels/Figure5/Figure5A.pdf, their spines stand at x = 153.668
# and 171.125 and every arm is 1.871 pt long. (Figure 3B is now a gonadectomy scatter and 3C a design
# schematic, so the brackets James remembers are these.)
#
# SPAN is no longer a constant: each bracket is as tall as the ink of its own class's species cloud in
# Figure 1D, measured from the rebuilt panel by connector_class_rows() - the jitter the points actually
# take, plus a point's diameter - rather than typed in.
FIG1_BRACKET <- c(x = 407.58, depth = 1.871)
FIG1_BUS_X <- 442.21                                   # the vertical run between brackets and frames
FIG1_FRAMES <- data.frame(class = c("SM", "BMP", "PG", "TG"), panel = c("1E", "1F", "1G", "1H"),
  top = c(21.264, 155.460, 289.656, 423.852), entry = c(70.45, 208.40, 346.35, 484.30), stringsAsFactors = FALSE)
FIG1_FRAME <- c(left = 456.623, width = 144.729, height = 125)
# From the columns "ovaries" and "testes" of 1A down to "Gonadal female" and "Gonadal male" in 1B.
FIG1_COLUMNS <- data.frame(x = c(68.079, 114.401), y = 144.704, xend = c(78.852, 149.587), yend = 181.137)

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
  # Every axis-parallel coordinate lands on the 200 dpi pixel-row centre nearest to it, so that no
  # segment of a connector is rasterised twice as wide as the segment beside it. See
  # connector_snap_pt() above; the shift is at most 0.18 pt and nothing else about the geometry moves.
  bracket_x <- connector_snap_pt(FIG1_BRACKET[["x"]])
  bracket_arm <- connector_snap_pt(FIG1_BRACKET[["x"]] - FIG1_BRACKET[["depth"]])
  bus_x <- connector_snap_pt(FIG1_BUS_X)
  frame_left <- connector_snap_pt(FIG1_FRAME[["left"]])
  frame_right <- connector_snap_pt(FIG1_FRAME[["left"]] + FIG1_FRAME[["width"]])
  d$row <- connector_snap_pt(d$row)
  d$entry <- connector_snap_pt(d$entry)
  d$bracket_top <- connector_snap_pt(d$row - d$half)
  d$bracket_bottom <- connector_snap_pt(d$row + d$half)
  frame_top <- connector_snap_pt(d$top)
  frame_bottom <- connector_snap_pt(d$top + FIG1_FRAME[["height"]])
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
    "Figure 1's connector coordinates are not all on one 200 dpi phase" =
      all(abs((c(bracket_x, bracket_arm, bus_x, frame_left, frame_right, d$row, d$entry,
        d$bracket_top, d$bracket_bottom, frame_top, frame_bottom) * CONNECTOR_DOC_DPI / 72) %% 1 - .5) < 1e-9))
  layers <- c(
    list(msp_line_pt(FIG1_COLUMNS$x, FIG1_COLUMNS$y, FIG1_COLUMNS$xend, FIG1_COLUMNS$yend, .5)),
    lapply(seq_len(nrow(d)), function(i)
      connector_path(c(bracket_arm, bracket_x, bracket_x, bracket_arm),
        c(d$bracket_top[i], d$bracket_top[i], d$bracket_bottom[i], d$bracket_bottom[i]))),
    lapply(seq_len(nrow(d)), function(i)
      connector_path(c(bracket_x, bus_x, bus_x, frame_left),
        c(d$row[i], d$row[i], d$entry[i], d$entry[i]))),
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
FIG2_TRUNK <- "Ste"          # the sci-RNA-seq pictogram of 2A stands at the height of this row

connectors_2 <- function() {
  stopifnot("Figure 2B does not draw the five cell types in the order its arrows expect" =
    identical(unname(msp_cell_types), names(FIG2_ROWS)),
    # These five are built from a line and a polygon rather than from msp_page_arrow(), so
    # tests/test_panel_arrow_weight.R, which reads the arrow helpers' arguments, cannot see them.
    # They are held to the same rule here: one 0.4 pt shaft and that helper's head.
    "The arrows of Figure 2 are no longer the paper's one connector arrow" =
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

## ---- Figures 4 and 5 ---------------------------------------------------------

connectors_3 <- function() {
  # Its last stretch, with the arrowhead, is drawn inside Figure 4B.
  line <- data.frame(x = c(266.27, 288.776, 288.776, 329.18), y = c(187.092, 187.092, 50.95, 50.95))
  msp_artboard_panel(list(connector_path(line$x, line$y, .4)), list(line = line), CONNECTOR_PAGE, bg = "transparent")
}

# FIGURE 5'S TWO BOXES, 28 December 2026. James: "put a box (theme-wise the same as the ones around I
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
#   inner, round the merged Xenium panel D     x 213.579 (letter D) to 590.572 (the Cyp2c38 images)
#                                              y 256.110 (the cap of letter D) to 443.738 (the scatter)
#   outer, round E to I                        x  12.157 (letter E) to 590.572
#                                              y 256.110 to 738.662 (the two MALDI image panels)
#
# THE OUTER BOX IS AN L SINCE 28 DECEMBER 2026. James: "fig5: i dont want a rectangle around the entire
# E-I... i want one around D (leave as is) and a second, L-shaped one curving around the left side of D".
# So the outer ring is the same rectangle with its top-right corner cut away where D sits: it runs down the
# left column, turns under D and carries on along the foot of the figure, and D is outside it. The Xenium
# pair is no longer boxed twice; it stands in the notch, with the two rules 5 pt apart on both of the
# notch's edges, which is the clearance they already keep elsewhere on this page.
#
# The notch is DERIVED from the Xenium box rather than written down, so that moving Figure 5D moves the
# notch with it and the 5 pt clearance cannot go stale: FIG5_NOTCH_CLEARANCE_PT out from the padded Xenium
# box on its left and its underside. The Xenium box itself moved on the same day - James, answer 17: "move
# Figure 5D right into the white space ... and loosen the Xenium box, which is too tight around its content
# today" - so its left edge follows 5D's letter from 213.579 to 233.579 and its pad goes from 2 pt to 6 pt.
# Its right edge and top are now the only places where it comes near the outer rule, and the notch keeps
# them apart: the L has no ink at all out there, because its top arm stops at the notch.
#
# The padding is 6 pt on the inner box and 7 pt on the outer. The outer box reaches 597.57 pt, past the
# 590.64 pt that Figure 5's panel ink shares with the other main figures; Figure 1's frames already run to
# 601.35 pt, so a frame is allowed out there where a panel is not, and the artboard's art span ends at
# 598.92 pt.
FIG5_BOXES <- data.frame(
  box = c("xenium", "outer"),
  left = c(233.579, 12.157), top = c(256.110, 256.110),
  right = c(590.572, 590.572), bottom = c(443.738, 738.662),
  pad = c(6, 7), stringsAsFactors = FALSE)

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
  # 12 pt bold, as the headings SCI-RNA-SEQ and XENIUM that Figures 5A and 5D carry in their own pages. Drawn
  # as a grob, as those are, because the 7 to 9 pt rule for panel text applies to every text layer.
  # LEVELLED WITH XENIUM on 28 December 2026, at James's request: it was at baseline 273.3502, which kept the
  # 8.6484 pt drop below the panel letter beside it that it had in the artwork. That relationship is
  # superseded. The two assay headings of Figure 5 are now set on one baseline, 267.61 pt, which is XENIUM's:
  # that heading is drawn at page y 10.51 inside Figure 5D's own page, and 5D goes on at top_pt 257.1.
  # Both are Arial Bold 12 pt, so one baseline is one cap line; gs puts XENIUM's cap top at 259.00 pt and
  # 267.61 - 0.716 x 12 = 259.02.
  # RENAMED on 28 December 2026, when the Figure 5E cartoon absorbed the sorting cartoon that was 6I and so
  # came to cover both assays. James: "perhaps you can write SPATIAL LIPIDOMICS above it to cover both".
  # MALDI-MS IMAGING measured 114.34 pt; SPATIAL LIPIDOMICS measures 124.67 pt, so the heading grew by
  # 10.33 pt and the assertion that it stays inside the L's top arm is re-run below rather than assumed.
  heading <- data.frame(x = 49.679, baseline = 267.61, label = "SPATIAL LIPIDOMICS")
  text <- msp_page_text(heading$label, heading$x, heading$baseline, 12, face = "bold")
  heading_width <- msp_width_pt(heading$label, 12, face = "bold")
  # SCI-RNA-SEQ CAME HERE ON 28 DECEMBER 2026. James: "5C: drop the SCI-RNA-SEQ heading". It was
  # drawn inside Figure 5C's own page, at that page's y 10.49, which put it over the THIRD panel of
  # the sci-RNA-seq row. Dropping it outright would leave Figures 5A to 5C as the only row of this
  # figure with no assay name, while 5D keeps XENIUM and 5E keeps SPATIAL LIPIDOMICS, both 12 pt
  # (James, 28 December 2026: Figure 5's assay headings stay at 12 pt). So it is off 5C and is set
  # here instead, at the START of its row, which is where the other two stand relative to theirs:
  # SPATIAL LIPIDOMICS is 37.522 pt right of the panel letter E (49.679 against 12.157) and 2.908 pt
  # below its baseline (267.61 against 264.702), and this heading takes the same two offsets from
  # the panel letter A (14.6309, 19.9814) of results/figure_panels/main_figure_layout.csv. The row's
  # three panel pages all start at y 11.28 or lower and 5A's at 34.19, so the heading stands in the
  # white above 5A and clear of every page but 5B's, which it is asserted below to miss. It is far
  # outside the L, whose top arm is at 249.11 pt, so the clipping tests below do not touch it.
  row_heading <- data.frame(x = 14.6309 + 37.522, baseline = 19.9814 + 2.908, label = "SCI-RNA-SEQ")
  row_text <- msp_page_text(row_heading$label, row_heading$x, row_heading$baseline, 12, face = "bold")
  row_heading_width <- msp_width_pt(row_heading$label, 12, face = "bold")
  letters <- utils::read.csv(layout)
  letters <- letters[letters$figure == "5" & nzchar(trimws(letters$letter)), ]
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
  ring_x <- c(boxes$left[outer], notch_x, notch_x, boxes$right[outer], boxes$right[outer], boxes$left[outer])
  ring_y <- c(boxes$top[outer], boxes$top[outer], notch_y, notch_y, boxes$bottom[outer], boxes$bottom[outer])

  # A letter counts as held by the L when both the foot and the cap top of its first glyph are inside the
  # ring; the letters are set in their own sizes, so the cap line is taken from the layout.
  cap <- .716 * letters$letter_size_pt
  held <- fig5_point_in_ring(letters$letter_x_pt, letters$letter_baseline_pt, ring_x, ring_y) &
    fig5_point_in_ring(letters$letter_x_pt, letters$letter_baseline_pt - cap, ring_x, ring_y)
  pages <- utils::read.csv(layout)
  images <- pages[pages$reference == "Fig5D_images", ]
  stopifnot(
    "A box of Figure 5 is wider than the artboard's art span" = all(boxes$right < 598.92),
    "A box of Figure 5 runs off the page" = all(boxes$left > 0 & boxes$top > 0 & boxes$bottom < 792),
    # The notch is cut out of the ring, so the Xenium box now stands OUTSIDE the L, in the cut-out, and the
    # two rules run alongside each other only on the notch's two edges. 5 pt there, as everywhere else on
    # this page, and the Xenium box must not reach past the cut-out into the L's own ground.
    "The Figure 5 notch does not clear the Xenium box by 5 pt on both edges" =
      isTRUE(all.equal(boxes$left[xenium] - notch_x, FIG5_NOTCH_CLEARANCE_PT, tolerance = .2)) &&
      isTRUE(all.equal(notch_y - boxes$bottom[xenium], FIG5_NOTCH_CLEARANCE_PT, tolerance = .2)),
    "The Xenium box of Figure 5 leaves the notch the L cuts for it" =
      boxes$top[xenium] > boxes$top[outer] & boxes$right[xenium] < boxes$right[outer],
    "A box of Figure 5 clips the SPATIAL LIPIDOMICS heading" =
      all(fig5_point_in_ring(heading$x + c(0, heading_width), rep(heading$baseline, 2L), ring_x, ring_y)) &&
      all(fig5_point_in_ring(heading$x + c(0, heading_width), rep(heading$baseline - .716 * 12, 2L),
        ring_x, ring_y)),
    # The boxes are drawn from measurements, so the thing that moves them is a panel moving in the layout.
    # E to I must all be inside the L and D must be outside it: that is what "L-shaped, curving around the
    # left side of D" means, and it fails here if a letter is added, moved or relettered without the boxes
    # being measured again. It is a point-in-polygon test now, because the old rectangle test is exactly the
    # thing James rejected - a rectangle round E to I necessarily holds D as well.
    # E to K since 28 December 2026, when the two sorted-hepatocyte abundance plots stopped being
    # continuations of 5H and 5I and took letters of their own (James: "5H-I: make the two plots J
    # (top) and K (bottom)"). They are inside the L exactly as the image pages beside them are; the
    # L itself has not moved, and what this tests is still that D is outside and the rest inside.
    "The L of Figure 5 does not hold exactly E to K" =
      identical(sort(letters$letter[held]), c("E", "F", "G", "H", "I", "J", "K")),
    "The L of Figure 5 still holds D" = !any(letters$letter[held] == "D"),
    # Figure 5D's images have no letter of their own, so they are checked as a page: they must sit in the
    # notch with D, above the L's underside, or the rule would cross them.
    "Figure 5D's images hang below the L's underside" =
      nrow(images) == 1L && images$top_pt + images$height_pt < notch_y,
    # The SCI-RNA-SEQ heading stands in the white above Figure 5A and left of Figure 5B's letter,
    # and it is the row's only assay name, so a panel that moves under it fails here. The 12 pt cap
    # is 8.592 pt, which puts its top at 14.30 pt of the artboard.
    "The SCI-RNA-SEQ heading of Figure 5 runs into the panel letter beside it" =
      row_heading$x > 14.6309 + msp_width_pt("A", 12, face = "bold") + 2 &&
      row_heading$x + row_heading_width < 211.2173 - 2,
    # It stands over Figure 5A's column only - 5B's page begins at x 219.97 and 5C's at 372.44, both
    # far right of the heading - so 5A's page top is what it has to clear.
    "The SCI-RNA-SEQ heading of Figure 5 is not clear of the row it names" =
      row_heading$x + row_heading_width < min(pages$left_pt[pages$reference %in% c("Fig5B", "Fig5C")]) &&
      row_heading$baseline + .212 * 12 < pages$top_pt[pages$reference == "Fig5A"],
    "The SCI-RNA-SEQ heading of Figure 5 runs off the top of the artboard" =
      row_heading$baseline - .716 * 12 > 0,
    "Figure 5 no longer names the assay of every row it draws" =
      setequal(c(heading$label, row_heading$label), c("SPATIAL LIPIDOMICS", "SCI-RNA-SEQ")))
  # THE SAME CHECK FIGURE 1 HAS, extended to Figure 5 on 28 December 2026, because Figure 5 had the
  # same fault and nobody was looking: the L's bottom rule at 745.66 pt sits inside Figure 5G's page
  # (571.024 to 746.02) and 5G's opaque white page painted it out, which is exactly what James saw
  # ("5G: the box is cropped below the plot"). 5G's page is transparent now (24_maldi_msi.R), so it
  # is exempt by name as Figure 1D is; every other panel of the figure must keep clear of the rules.
  # The ring and the Xenium box are sampled on a fine grid, as Figure 1's brackets are.
  edge <- function(x0, y0, x1, y1) {
    n <- max(2L, ceiling(max(abs(x1 - x0), abs(y1 - y0))))
    data.frame(x = seq(x0, x1, length.out = n), y = seq(y0, y1, length.out = n))
  }
  closed_x <- c(ring_x, ring_x[1L]); closed_y <- c(ring_y, ring_y[1L])
  box_x <- boxes[xenium, c("left", "right", "right", "left", "left")]
  box_y <- boxes[xenium, c("top", "top", "bottom", "bottom", "top")]
  ink <- do.call(rbind, c(
    lapply(seq_len(length(closed_x) - 1L), function(i)
      edge(closed_x[i], closed_y[i], closed_x[i + 1L], closed_y[i + 1L])),
    lapply(1:4, function(i)
      edge(box_x[[i]], box_y[[i]], box_x[[i + 1L]], box_y[[i + 1L]]))))
  connector_assert_not_painted_over(ink, figure = 5L, exempt = c("5D", "5D_images", "5G"))
  rect <- ggplot2::annotate("rect", xmin = boxes$left[xenium], xmax = boxes$right[xenium],
    ymin = boxes$top[xenium], ymax = boxes$bottom[xenium], fill = NA, colour = "black",
    linewidth = msp_linewidth(.2), linejoin = "mitre")
  msp_artboard_panel(list(ggplot2::annotation_custom(text), ggplot2::annotation_custom(row_text), rect,
      connector_path(c(ring_x, ring_x[1L]), c(ring_y, ring_y[1L]), .2)),
    list(heading = rbind(heading, row_heading), boxes = boxes,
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
  # The figure each page belongs to. The connector pages were written for Figures 1 to 4 and
  # kept their function names when a new Figure 3 was inserted on 26 December 2026, so the
  # third and fourth pages now serve Figures 4 and 5. The new Figure 3 has no connector page.
  belongs_to <- c(1L, 2L, 4L, 5L)
  stopifnot(length(belongs_to) == length(pages))
  for (i in seq_along(pages)) {
    folder <- if (length(args)) output else file.path(output, paste0("Figure", belongs_to[i]))
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    manuscript_panel_graphics(pages[[i]]$plot, file.path(folder, sprintf("Figure%d_connectors", belongs_to[i])),
      pages[[i]]$width, pages[[i]]$height, pages[[i]]$bg)
  }
  if (!length(args)) {
    files <- sprintf("Figure%d/Figure%d_connectors.pdf", belongs_to, belongs_to)
    utils::write.csv(data.frame(file = files, sha256 = vapply(file.path(output, files),
      function(file) digest::digest(file = file, algo = "sha256"), character(1L))),
      file.path(output, "connector_manifest.csv"), row.names = FALSE, quote = FALSE)
  }
  print(pages[[1L]]$data$brackets)
  message("Four connector pages for Figures 1, 2, 4 and 5, 612 x 792 pt, top left 0, 0 on each artboard")
  invisible(pages)
}

if (sys.nframe() == 0L) connectors_run()
