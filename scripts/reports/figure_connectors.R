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
#   Figure5_connectors.pdf   the heading "MALDI-MS IMAGING" over 5G to 5J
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

## ---- Figure 1 ----------------------------------------------------------------

FIG1D_AT <- c(left = 225.40, top = 19.69)              # the link of Figure 1D on the artboard
FIG1_BRACKET <- c(x = 407.58, depth = 1.5, height = 12.54)
FIG1_BUS_X <- 442.21                                   # the vertical run between brackets and frames
FIG1_FRAMES <- data.frame(class = c("SM", "BMP", "PG", "TG"), panel = c("1E", "1F", "1G", "1H"),
  top = c(21.264, 155.460, 289.656, 423.852), entry = c(70.45, 208.40, 346.35, 484.30), stringsAsFactors = FALSE)
FIG1_FRAME <- c(left = 456.623, width = 144.729, height = 125)
# From the columns "ovaries" and "testes" of 1A down to "Gonadal female" and "Gonadal male" in 1B.
FIG1_COLUMNS <- data.frame(x = c(68.079, 114.401), y = 144.704, xend = c(78.852, 149.587), yend = 181.137)

# The artboard height of each class row of Figure 1D, from the layout ggplot2 gives the rebuilt panel.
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
  stats::setNames(at[["top"]] + above + row * (page[2L] - above - below), classes)
}

connectors_1 <- function(io, paths) {
  rows <- connector_class_rows(msp_lipids("1D", io, paths))
  d <- FIG1_FRAMES
  stopifnot("A class with its own panel is not a row of Figure 1D" = all(d$class %in% names(rows)))
  d$row <- unname(rows[d$class])
  half <- FIG1_BRACKET[["height"]] / 2
  stopifnot(
    "Figures 1E to 1H are not in the order of their rows in Figure 1D, so their lines would cross" =
      !is.unsorted(d$row, strictly = TRUE),
    "The line of one class runs into the next in Figure 1" =
      all(utils::head(pmax(d$row, d$entry), -1L) + 1 < utils::tail(pmin(d$row, d$entry), -1L)),
    "A line of Figure 1 misses its frame" = all(d$entry > d$top & d$entry < d$top + FIG1_FRAME[["height"]]))
  layers <- c(
    list(msp_line_pt(FIG1_COLUMNS$x, FIG1_COLUMNS$y, FIG1_COLUMNS$xend, FIG1_COLUMNS$yend, .5)),
    lapply(seq_len(nrow(d)), function(i) {
      x <- FIG1_BRACKET[["x"]]
      connector_path(c(x - FIG1_BRACKET[["depth"]], x, x, x - FIG1_BRACKET[["depth"]]),
        d$row[i] + c(-half, -half, half, half))
    }),
    lapply(seq_len(nrow(d)), function(i)
      connector_path(c(FIG1_BRACKET[["x"]], FIG1_BUS_X, FIG1_BUS_X, FIG1_FRAME[["left"]]),
        c(d$row[i], d$row[i], d$entry[i], d$entry[i]))),
    list(ggplot2::annotate("rect", xmin = FIG1_FRAME[["left"]], xmax = FIG1_FRAME[["left"]] + FIG1_FRAME[["width"]],
      ymin = d$top, ymax = d$top + FIG1_FRAME[["height"]], fill = NA, colour = "black",
      linewidth = msp_linewidth(.2), linejoin = "mitre")))
  msp_artboard_panel(layers, list(brackets = d), CONNECTOR_PAGE, bg = "transparent")
}

## ---- Figure 2 ----------------------------------------------------------------

FIG2_TREE <- c(start = 212.756, bus = 244.348, tip = 279.700)
FIG2_HEAD <- c(width = 3.989, depth = 3.454)
FIG2_ROWS <- c(Hep = 32.610, End = 59.823, Imm = 87.037, Ste = 114.250, Cho = 141.464)
FIG2_TRUNK <- "Ste"          # the sci-RNA-seq pictogram of 2A stands at the height of this row

connectors_2 <- function() {
  stopifnot("Figure 2B does not draw the five cell types in the order its arrows expect" =
    identical(unname(msp_cell_types), names(FIG2_ROWS)))
  y <- unname(FIG2_ROWS)
  tip <- FIG2_TREE[["tip"]]
  base <- tip - FIG2_HEAD[["depth"]]
  heads <- data.frame(arrow = rep(seq_along(y), each = 3L), x = rep(c(base, tip, base), length(y)),
    y = rep(y, each = 3L) + rep(c(-.5, 0, .5) * FIG2_HEAD[["width"]], length(y)))
  layers <- c(
    list(msp_line_pt(FIG2_TREE[["start"]], FIG2_ROWS[[FIG2_TRUNK]], FIG2_TREE[["bus"]], FIG2_ROWS[[FIG2_TRUNK]], .5),
      connector_path(c(base + .5, FIG2_TREE[["bus"]], FIG2_TREE[["bus"]], base + .5), rep(range(y), each = 2L)),
      msp_line_pt(FIG2_TREE[["bus"]], y[2:4], base + .5, y[2:4], .5),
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

connectors_4 <- function() {
  # 12 pt bold, as the headings SCI-RNA-SEQ and XENIUM that Figures 5C and 5D carry in their own pages. Drawn
  # as a grob, as those are, because the 7 to 9 pt rule for panel text applies to every text layer.
  heading <- data.frame(x = 49.679, baseline = 475.21, label = "MALDI-MS IMAGING")
  text <- msp_page_text(heading$label, heading$x, heading$baseline, 12, face = "bold")
  msp_artboard_panel(list(ggplot2::annotation_custom(text)), list(heading = heading), CONNECTOR_PAGE, bg = "transparent")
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
