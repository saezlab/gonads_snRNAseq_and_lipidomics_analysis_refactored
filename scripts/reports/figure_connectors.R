# The lines and frames that lie between the panels of Figures 1 and 3, and of the old Figure 2. The page of Figure 4 is
# drawn by figure_4_page.py.
#
#   Rscript scripts/reports/figure_connectors.R                 # to Figure1/, Figure3/ and orphaned_panels/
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
#   Figure3_connectors.pdf   3A to the network of 3B, 3B to 3C, the frame of 3C and its two side lines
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

## ---- Figure 3 ---------------------------------------------------------

# Every connector of Figure 3 in final page coordinates: the line from 3A to 3B with its arrowhead, the line from 3B to
# the frame of 3C, that frame, and the two side lines of 3C ("Genes", "Lipids"). Connectors and side lines 0.4 pt, frame
# 0.2 pt. Every horizontal y and vertical x is a multiple of 0.72 pt plus 0.24 pt, where a 0.4 pt line covers 1 px at 200 dpi
# and 2 px at 300 dpi (tests/test_figure_3_page.py). 3B and 3C have transparent pages above it.
connectors_3 <- function(pt = .4, frame_pt = .2, head = 3.98) {
  g <- function(v) round((v - .24) / .72) * .72 + .24
  line <- function(x, y) ggplot2::annotate("path", x = x, y = y, linewidth = msp_linewidth(pt), linejoin = "mitre", lineend = "butt")
  y_in <- g(50.879)
  x_c <- g(527.739)
  top <- g(72.705)
  step <- g(85.435)
  tip <- 357.079
  depth <- head * sqrt(3) / 2
  left <- g(302.355)
  notch <- g(443.525)
  right <- g(590.585)
  bottom <- g(219.6)
  side <- g(575.28)
  msp_artboard_panel(list(
    line(c(266.27, g(288.961), g(288.961), tip - depth * 5 / 6), c(g(186.961), g(186.961), y_in, y_in)),
    ggplot2::annotate("polygon", x = c(tip, tip - depth, tip - depth), y = y_in + c(0, -head / 2, head / 2), fill = "black"),
    line(c(421.769, x_c, x_c), c(y_in, y_in, top)),
    ggplot2::annotate("polygon", x = c(left, left, notch, notch, right, right), y = c(bottom, step, step, top, top, bottom), fill = NA,
      colour = "black", linewidth = msp_linewidth(frame_pt), linejoin = "mitre", lineend = "butt"),
    line(c(side, side), c(103.975, 132.155)), line(c(side, side), c(144.385, 213.295))),
    list(), CONNECTOR_PAGE, bg = "transparent")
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
    connectors_2(), connectors_3())
  # The figure each page belongs to. The second page left the figures with the panels it linked; the
  # merged Figure 2 has no connector page.
  belongs_to <- c("Figure1", "orphaned_panels", "Figure3")
  stems <- c("Figure1_connectors", "old_Figure2_connectors", "Figure3_connectors")
  stopifnot(length(belongs_to) == length(pages), length(stems) == length(pages))
  for (i in seq_along(pages)) {
    folder <- if (length(args)) output else file.path(output, belongs_to[i])
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    manuscript_panel_graphics(pages[[i]]$plot, file.path(folder, stems[i]),
      pages[[i]]$width, pages[[i]]$height, pages[[i]]$bg)
  }
  if (!length(args)) {
    # The ledger also lists the page of Figure 4, which figure_4_page.py draws.
    files <- c(file.path(belongs_to, paste0(stems, ".pdf"))[belongs_to != "orphaned_panels"], "Figure4/Figure4_connectors.pdf")
    utils::write.csv(data.frame(file = files, sha256 = vapply(file.path(output, files),
      function(file) digest::digest(file = file, algo = "sha256"), character(1L))),
      file.path(output, "connector_manifest.csv"), row.names = FALSE, quote = FALSE)
  }
  print(pages[[1L]]$data$brackets)
  message("Three connector pages, for Figures 1 and 3 and the old Figure 2, 612 x 792 pt, top left 0, 0 on each artboard")
  invisible(pages)
}

if (sys.nframe() == 0L) connectors_run()
