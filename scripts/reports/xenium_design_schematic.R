# Figure 2C: the tissue microarray and Xenium design, drawn from the repository.
#
#   Rscript scripts/reports/xenium_design_schematic.R                 # to results/figure_panels/Figure2/
#   Rscript scripts/reports/xenium_design_schematic.R --output=DIR    # to a scratch directory
#
# 2C is three labels, two arrows and three icons: the wild-type livers, the microarray they were cored
# into, and the instrument that read it. It was a hand-made panel with every icon placed as a bitmap
# until 24 December 2026, so the paper's hard rule applies to it like any other panel: derived from
# scripts and data here, written to results/figure_panels/, linked into Illustrator and never embedded
# Nothing below is traced or copied from the artwork except geometry.
#
# WHAT IS RECOMPUTED. The panel prints no counts, so what the data settle is what is drawn:
#   the livers       one per core of the microarray, coloured by the core's sex, from the Workflow 10
#                    Xist check table - five female and five male, which is what the artwork drew
#   the cores        the ten dots on the slide are the ten cores at their real positions on the
#                    microarray grid, read from the X_LINES, Y_LINES and SEX_OF_COLUMN of
#                    scripts/workflows/10_xenium_analysis.py rather than typed here. The grid is two
#                    columns of five, the first male; the slide is drawn landscape, so the five rows
#                    run across it and the two columns become its two dot rows, female above male.
#                    Their spacing down the array is uneven (3,500, 3,000, 4,500, 5,000 and 5,000 um
#                    between the cutting lines) and the drawing keeps it; the artwork spaced them
#                    evenly.
#   the sexes        each core's sex is the one Workflow 10 settled by Xist, not the collaborator's
#                    label, which had the two columns swapped; the script re-checks the separation.
#
# WHAT IS A DRAWING AND NOTHING ELSE. The liver outline (shared with Figures 1A, old 2A and 5A), the glass
# slide and the Xenium analyser are cartoons: no file in this repository says what any of them looks
# like. They are written out as corner lists in scripts/reports/study_design_icons.R so that a script
# can draw them and the panel can be a link rather than embedded artwork, which is what the paper's
# rule asks for; but their shapes carry no information and nothing asserts them. The analyser is the
# one icon of the three design schematics with no counterpart anywhere else in the repository.
#
# GEOMETRY, measured from FCGL_Fig2.ai (24 December 2026). Vector positions are read from the file
# itself; the bitmap icons were measured as ink boxes at 600 dpi, because a placed bitmap carries
# transparent padding and its frame is not where its drawing is. Everything is placed in absolute
# points from the top left of the artboard. Hard-coded coordinates are correct here, not a smell.
#
# TYPE SIZE. Every label is 8 pt, measured against the Arial metrics, which is inside MSP_TEXT_PT, so
# unlike Figures 1I and old 2H this panel is drawn at the artwork's own size and the link goes back at
# 100% where the drawing is now. The panel letter E stays in Illustrator.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
source("scripts/reports/study_design_icons.R")        # sdi_liver, sdi_icon, sdi_xenium

XEN_TEXT_PT <- 7
XEN_SHAFT_PT <- .4              # arrow shaft, measured in FCGL_Fig2.ai
XEN_HEAD_PT <- 3.99             # arrowhead side; the head is equilateral
XEN_MARGIN_PT <- 2

# Where the drawing sits on the FCGL_Fig2.ai artboard: left, top, width and height in points, width
# and height whole because cairo cuts a page down to whole points.
XEN_PAGE <- c(34.60, 392.71, 48, 153)

XEN_CENTRE <- 58.461            # the column the whole panel is centred on
XEN_LABELS <- data.frame(
  stage = c("livers", "livers", "array", "array", "assay"),
  label = c("wild-type", "livers", "tissue", "microarray", "10x Xenium"),
  baseline = c(402.758, 412.358, 456.918, 466.518, 515.174), stringsAsFactors = FALSE)
XEN_ARROWS <- data.frame(from = c(432.164, 489.945), to = c(446.887, 504.664))

# The liver row: ink 7.93 pt across on an 8.847 pt pitch, the female row 5.64 pt above the male one,
# the whole row 43.32 pt wide and centred on XEN_CENTRE.
XEN_LIVER <- c(width = 7.93, pitch = 8.847, row_gap = 5.64, top_row_centre = 419.34)

# The slide: ink box, the frosted label band on its left, and the field the cores are drawn in.
XEN_SLIDE <- c(left = 38.40, top = 470.64, width = 39.84, height = 13.56, band = 11.40)
XEN_SLIDE_BODY <- "#d9dee6"
XEN_SLIDE_BAND <- "#b1bbc9"
XEN_SLIDE_EDGE <- "#8e98a8"
# first and last are the centres of the end cores, measured in the artwork; max_diameter is the dot
# size it drew. The cores of the real array are not evenly spaced, and its two closest rows are 3,000
# um apart against 5,000 for its widest, so a 2.88 pt dot on the artwork's 12.84 pt field would have
# them touching. xen_core_diameter() therefore takes the artwork's size or the largest that leaves a
# clear gap, whichever is smaller; today that is 2.29 pt.
XEN_CORES <- c(first = 55.92, last = 68.76, max_diameter = 2.88,
  female_row = 475.52, male_row = 478.92)
XEN_CORE_CLEARANCE <- .92        # of the closest gap between two cores

xen_core_diameter <- function(design) {
  field <- XEN_CORES[["last"]] - XEN_CORES[["first"]]
  closest <- min(diff(sort(unique(design$y_um)))) / diff(range(design$y_um)) * field
  min(XEN_CORES[["max_diameter"]], XEN_CORE_CLEARANCE * closest)
}

XEN_INSTRUMENT <- c(centre_x = 58.08, centre_y = 531.26, width = 39.12)

SHRINK <- .88
down <- function(y) 392.71 + SHRINK * (y - 392.71); across <- function(x) 58.461 + SHRINK * (x - 58.461)
XEN_PAGE <- c(58.461 - 22, 392.71, 44, 135)
XEN_LABELS$baseline <- down(XEN_LABELS$baseline)
XEN_ARROWS[] <- lapply(XEN_ARROWS, down)
XEN_LIVER <- c(XEN_LIVER[1:3] * SHRINK, down(XEN_LIVER[4L]))
XEN_SLIDE <- c(across(XEN_SLIDE[1L]), down(XEN_SLIDE[2L]), XEN_SLIDE[3:5] * SHRINK)
XEN_CORES <- c(across(XEN_CORES[1:2]), XEN_CORES[3L] * SHRINK, down(XEN_CORES[4:5]))
XEN_INSTRUMENT <- c(across(XEN_INSTRUMENT[1L]), down(XEN_INSTRUMENT[2L]), XEN_INSTRUMENT[3L] * SHRINK)

## ---- the cohort and the microarray, and what must still be true of them -----

# The ten cores, as Workflow 10 settled them. The sex of each core is the one Xist supports, and the
# check the workflow makes - every female core detects Xist in more hepatocytes than every male one -
# is made again here, because it is the only thing that says which colour each liver and each dot of
# this panel should be.
xen_cores <- function(path = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                        "xenium/checks/sex_by_core_xist.csv"))) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(d, c("core", "sex", "hepatocytes", "xist_mean_log_norm", "xist_detected"), "core")
  d <- d[order(d$core), ]
  rownames(d) <- NULL
  female <- d$sex == "female"
  stopifnot(
    "Figure 2C is drawn for the ten cores of one tissue microarray" = nrow(d) == 10L,
    "The microarray holds five female and five male cores" = sum(female) == 5L && sum(!female) == 5L,
    "Every core carries hepatocytes" = all(d$hepatocytes > 0L),
    "Xist separates the female cores from the male cores" =
      min(d$xist_detected[female]) > max(d$xist_detected[!female]))
  d
}

# The microarray grid, read from Workflow 10 rather than typed here, so a re-cut array cannot be drawn
# with the old one's geometry. The workflow numbers the cores down each column in turn, which is what
# turns a core number into a row and a column.
xen_grid <- function(path = "scripts/workflows/10_xenium_analysis.py") {
  source_text <- readLines(path, warn = FALSE)
  numbers <- function(name) {
    line <- grep(paste0("^", name, " = \\["), source_text, value = TRUE)
    stopifnot("Workflow 10 still defines the microarray grid on one line" = length(line) == 1L)
    as.numeric(strsplit(sub("^.*\\[", "", sub("\\].*$", "", line)), ",")[[1L]])
  }
  x <- numbers("X_LINES")
  y <- numbers("Y_LINES")
  sex_line <- grep("^SEX_OF_COLUMN = \\{", source_text, value = TRUE)
  stopifnot("Workflow 10 still names the sex of each microarray column" = length(sex_line) == 1L)
  pairs <- strsplit(trimws(strsplit(gsub("[{}\"']", "", sub("^.*\\{", "", sex_line)), ",")[[1L]]), ":")
  sex <- stats::setNames(trimws(vapply(pairs, `[`, "", 2L)), trimws(vapply(pairs, `[`, "", 1L)))
  stopifnot(
    "The microarray is two columns of five cores" = length(x) == 3L && length(y) == 6L,
    "The microarray grid is given in increasing micrometres" = !is.unsorted(x) && !is.unsorted(y),
    "Each column of the microarray is one sex" = setequal(sex, c("female", "male")) && length(sex) == 2L)
  columns <- seq_len(length(x) - 1L)
  rows <- seq_len(length(y) - 1L)
  grid <- expand.grid(row = rows, column = columns)       # the workflow's own order: column by column
  grid$core <- seq_len(nrow(grid))
  grid$sex <- unname(sex[as.character(grid$column)])
  grid$x_um <- (x[grid$column] + x[grid$column + 1L]) / 2
  grid$y_um <- (y[grid$row] + y[grid$row + 1L]) / 2
  grid$span_x <- diff(range(x))
  grid$span_y <- diff(range(y))
  grid
}

xen_design <- function() {
  cores <- xen_cores()
  grid <- xen_grid()
  stopifnot(
    "The cores of the Xist check are the cores of the microarray grid" =
      setequal(cores$core, grid$core),
    "Each core's sex agrees between the Xist check and the microarray grid" =
      identical(cores$sex[match(grid$core, cores$core)], grid$sex))
  merge(grid, cores[c("core", "hepatocytes", "xist_detected")], by = "core")
}

## ---- the drawing ------------------------------------------------------------

xen_rect <- function(left, top, width, height) data.frame(
  x = left + c(0, width, width, 0), y = top + c(0, 0, height, height))

# The glass slide, with the ten cores on it. The array is portrait - two columns of five - and the
# slide is landscape, so it is laid down on its side: the array's rows run across the slide and its
# two columns become the slide's two rows of dots, the female column above the male one.
xen_slide <- function(design) {
  ring <- seq(0, 2 * pi, length.out = 49L)
  radius <- xen_core_diameter(design) / 2
  across <- XEN_CORES[["first"]] + (XEN_CORES[["last"]] - XEN_CORES[["first"]]) *
    (design$y_um - min(design$y_um)) / diff(range(design$y_um))
  down <- ifelse(design$sex == "female", XEN_CORES[["female_row"]], XEN_CORES[["male_row"]])
  dots <- lapply(seq_len(nrow(design)), function(i)
    ggplot2::geom_polygon(data = data.frame(x = across[i] + radius * cos(ring),
      y = down[i] + radius * sin(ring)), ggplot2::aes(x, y),
      fill = GONADAL_COLORS[[if (design$sex[i] == "female") "Ovaries" else "Testes"]]))
  c(list(
    ggplot2::geom_polygon(data = xen_rect(XEN_SLIDE[["left"]], XEN_SLIDE[["top"]], XEN_SLIDE[["width"]],
      XEN_SLIDE[["height"]]), ggplot2::aes(x, y), fill = XEN_SLIDE_BODY, colour = XEN_SLIDE_EDGE,
      linewidth = msp_pt_to_linewidth(.3)),
    ggplot2::geom_polygon(data = xen_rect(XEN_SLIDE[["left"]], XEN_SLIDE[["top"]], XEN_SLIDE[["band"]],
      XEN_SLIDE[["height"]]), ggplot2::aes(x, y), fill = XEN_SLIDE_BAND, colour = XEN_SLIDE_EDGE,
      linewidth = msp_pt_to_linewidth(.3))), dots)
}

xen_livers <- function(design) {
  rows <- list(female = "Ovaries", male = "Testes")
  unlist(lapply(names(rows), function(sex) {
    n <- sum(design$sex == sex)
    span <- (n - 1L) * XEN_LIVER[["pitch"]]
    at <- XEN_CENTRE - span / 2 + XEN_LIVER[["pitch"]] * (seq_len(n) - 1L)
    y <- XEN_LIVER[["top_row_centre"]] + (sex == "male") * XEN_LIVER[["row_gap"]]
    unlist(lapply(at, function(x)
      sdi_liver(x, y, XEN_LIVER[["width"]], GONADAL_COLORS[[rows[[sex]]]])), recursive = FALSE)
  }), recursive = FALSE)
}

xen_panel <- function(design) {
  labels <- lapply(seq_len(nrow(XEN_LABELS)), function(i)
    msp_text_pt(XEN_CENTRE, XEN_LABELS$baseline[i], XEN_LABELS$label[i], XEN_TEXT_PT,
      fontface = if (XEN_LABELS$stage[i] == "assay") "bold" else "plain"))
  arrows <- unlist(lapply(seq_len(nrow(XEN_ARROWS)), function(i)
    msp_arrow_pt(XEN_CENTRE, XEN_ARROWS$from[i], XEN_CENTRE, XEN_ARROWS$to[i], XEN_SHAFT_PT,
      XEN_HEAD_PT)), recursive = FALSE)
  instrument <- sdi_icon(sdi_xenium(), XEN_INSTRUMENT[["centre_x"]], XEN_INSTRUMENT[["centre_y"]],
    XEN_INSTRUMENT[["width"]])

  # The drawing has to hold the microarray it is given, not the one it was measured with: a longer
  # label, another core or a re-cut array fails here instead of running over the artwork.
  widths <- vapply(XEN_LABELS$label, msp_width_pt, numeric(1L), size = XEN_TEXT_PT)
  dot <- xen_core_diameter(design)
  per_row <- table(design$sex)
  row_span <- (max(per_row) - 1L) * XEN_LIVER[["pitch"]] + XEN_LIVER[["width"]]
  stopifnot(
    "Every label of Figure 2C fits its page" =
      XEN_CENTRE + max(widths) / 2 + XEN_MARGIN_PT <= XEN_PAGE[1L] + XEN_PAGE[3L] &&
      XEN_CENTRE - max(widths) / 2 - XEN_MARGIN_PT >= XEN_PAGE[1L],
    "The liver row fits its page" =
      XEN_CENTRE + row_span / 2 + XEN_MARGIN_PT <= XEN_PAGE[1L] + XEN_PAGE[3L],
    "The liver row clears the label above it and the arrow below it" =
      XEN_LIVER[["top_row_centre"]] - XEN_LIVER[["width"]] / SDI_LIVER_ASPECT / 2 >
        max(XEN_LABELS$baseline[XEN_LABELS$stage == "livers"]) &&
      XEN_LIVER[["top_row_centre"]] + XEN_LIVER[["row_gap"]] +
        XEN_LIVER[["width"]] / SDI_LIVER_ASPECT / 2 < XEN_ARROWS$from[1L],
    "Every core is drawn inside the slide" =
      XEN_CORES[["first"]] - dot / 2 > XEN_SLIDE[["left"]] + XEN_SLIDE[["band"]] &&
      XEN_CORES[["last"]] + dot / 2 < XEN_SLIDE[["left"]] + XEN_SLIDE[["width"]] &&
      min(XEN_CORES[c("female_row", "male_row")]) - dot / 2 > XEN_SLIDE[["top"]] &&
      max(XEN_CORES[c("female_row", "male_row")]) + dot / 2 < XEN_SLIDE[["top"]] + XEN_SLIDE[["height"]],
    "The two rows of cores do not touch each other" =
      diff(sort(XEN_CORES[c("female_row", "male_row")])) > dot,
    "The analyser fits below its label and inside the page" =
      XEN_INSTRUMENT[["centre_y"]] - sdi_icon_height(sdi_xenium(), XEN_INSTRUMENT[["width"]]) / 2 >
        XEN_LABELS$baseline[XEN_LABELS$stage == "assay"] &&
      XEN_INSTRUMENT[["centre_y"]] + sdi_icon_height(sdi_xenium(), XEN_INSTRUMENT[["width"]]) / 2 +
        XEN_MARGIN_PT <= XEN_PAGE[2L] + XEN_PAGE[4L])

  layers <- c(xen_livers(design), arrows, xen_slide(design), instrument, labels)
  msp_artboard_panel(layers, list(cores = design), XEN_PAGE)
}

## ---- run --------------------------------------------------------------------

xen_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: xenium_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure2"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  design <- xen_design()
  panel <- xen_panel(design)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure2C"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure2C  %.2f x %.2f mm (%g x %g pt) at (%.3f, %.3f) on the artboard",
    panel$width, panel$height, XEN_PAGE[3L], XEN_PAGE[4L], XEN_PAGE[1L], XEN_PAGE[2L]))
  print(design[c("core", "column", "row", "sex", "x_um", "y_um", "hepatocytes")])
  invisible(panel)
}

if (sys.nframe() == 0L) xen_run()
