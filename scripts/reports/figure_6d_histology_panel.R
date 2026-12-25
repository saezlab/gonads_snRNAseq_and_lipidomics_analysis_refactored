# Figure 6D: representative livers, H&E and Sirius Red per sex and diet, laid out from the tracked tiles.
#
#   Rscript scripts/reports/figure_6d_histology_panel.R                 # to results/figure_panels/Figure6/
#   Rscript scripts/reports/figure_6d_histology_panel.R --output=DIR    # to a scratch directory
#
# The images are photographs and stained sections, so nothing here redraws them: the script places the
# twelve tiles that scripts/reports/cf453_histology_tiles.py cuts unchanged from the tracked histology
# panel (data/cohorts/cf453/histology/cf453_histology_panel.png), each checked against its SHA-256 in
# crops.csv before it is drawn. The 100 um scale bars are the ones burned into those tiles. Until 25
# December 2026 the same twelve fields were placed by hand in FCGL_Fig6.ai, with the bars redrawn on top.
#
# GEOMETRY, measured from FCGL_Fig6.ai (saved 25 December 2026, 01:43), in artboard points. The artwork's
# tiles were up to 0.2 pt off a common grid; they sit on one here. The whole-liver photographs are turned by
# 180 degrees, as James placed them.
#
# RESOLUTION. The tiles are 621-625 pixels wide, about 770 per inch at the printed 58 pt. The artwork holds
# the whole-liver photographs and two of the H&E fields at a higher resolution than the tracked panel does.
# The panel letter stays in Illustrator.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt

# The link's rectangle on the FCGL_Fig6.ai artboard: left, top, width and height in points.
FIG6D_PAGE <- c(259, 10, 201, 254)
FIG6D_TEXT_PT <- 7.75
FIG6D_COLUMNS <- data.frame(row = c("live", "he", "sirius_red"), title = c(NA, "H&E", "Sirius Red"),
  left = c(275.60, 339.40, 399.97), size = c(57.74, 57.98, 57.98), stringsAsFactors = FALSE)
FIG6D_GROUPS <- c("F-SD", "F-WD", "M-SD", "M-WD")
FIG6D_TOP <- 22.07              # top of the first row
FIG6D_PITCH <- 60.54            # from one row to the next
FIG6D_TITLE_BASELINE <- 17.5
FIG6D_LABEL_X <- 268.14         # baseline of the rotated group labels

fig6d_tiles <- function() {
  folder <- file.path(analysis_current(), "06_western_diet_and_gene_lipid_circuitry/cf453_phenotype/histology")
  tiles <- utils::read.csv(file.path(folder, "crops.csv"), stringsAsFactors = FALSE)
  msp_require(tiles, c("file", "row", "group", "width_mm", "sha256"), "file")
  tiles$path <- file.path(folder, tiles$file)
  stopifnot("A Figure 6D tile is missing" = all(file.exists(tiles$path)))
  hashes <- vapply(tiles$path, function(file) digest::digest(file = file, algo = "sha256"), character(1L))
  stopifnot("A Figure 6D tile differs from its record in crops.csv" = all(hashes == tiles$sha256),
    "Figure 6D is one tile for each image type and group" =
      nrow(tiles) == 12L && setequal(tiles$row, FIG6D_COLUMNS$row) && setequal(tiles$group, FIG6D_GROUPS) &&
        all(table(tiles$row, tiles$group) == 1L),
    # One printed size for tiles cut at one size, so a scale bar means the same in all of them.
    "The Figure 6D tiles are not cut at one size" = diff(range(tiles$width_mm)) < .25)
  tiles
}

fig6d_panel <- function(tiles) {
  column <- FIG6D_COLUMNS[match(tiles$row, FIG6D_COLUMNS$row), ]
  tiles$left <- column$left
  tiles$size <- column$size
  tiles$top <- FIG6D_TOP + FIG6D_PITCH * (match(tiles$group, FIG6D_GROUPS) - 1) + (max(FIG6D_COLUMNS$size) - tiles$size) / 2
  titles <- FIG6D_COLUMNS[!is.na(FIG6D_COLUMNS$title), ]
  stopifnot("Figure 6D's drawing runs past its page" =
    FIG6D_LABEL_X - .73 * FIG6D_TEXT_PT >= FIG6D_PAGE[1L] &&
    max(tiles$left + tiles$size) <= FIG6D_PAGE[1L] + FIG6D_PAGE[3L] &&
    max(tiles$top + tiles$size) <= FIG6D_PAGE[2L] + FIG6D_PAGE[4L] &&
    FIG6D_TITLE_BASELINE - .73 * FIG6D_TEXT_PT >= FIG6D_PAGE[2L],
    "The Figure 6D rows overlap" = FIG6D_PITCH > max(tiles$size))
  image <- function(i) {
    pixels <- png::readPNG(tiles$path[i])
    if (tiles$row[i] == "live") pixels <- pixels[rev(seq_len(dim(pixels)[1L])), rev(seq_len(dim(pixels)[2L])), ]
    ggplot2::annotation_raster(grDevices::as.raster(pixels), xmin = tiles$left[i], xmax = tiles$left[i] + tiles$size[i],
      ymin = tiles$top[i], ymax = tiles$top[i] + tiles$size[i], interpolate = TRUE)
  }
  layers <- c(lapply(seq_len(nrow(tiles)), image),
    list(msp_text_pt(titles$left + titles$size / 2, FIG6D_TITLE_BASELINE, titles$title, FIG6D_TEXT_PT),
      msp_text_pt(FIG6D_LABEL_X, FIG6D_TOP + FIG6D_PITCH * (seq_along(FIG6D_GROUPS) - 1) + max(FIG6D_COLUMNS$size) / 2,
        FIG6D_GROUPS, FIG6D_TEXT_PT, angle = 90)))
  msp_artboard_panel(layers, list(tiles = tiles[c("file", "row", "group", "left", "top", "size")]), FIG6D_PAGE,
    bg = "transparent")
}

fig6d_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_6d_histology_panel.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure6"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- fig6d_panel(fig6d_tiles())
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure6D"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure6D  %.2f x %.2f mm (%g x %g pt), top left %g, %g on the artboard",
    panel$width, panel$height, FIG6D_PAGE[3L], FIG6D_PAGE[4L], FIG6D_PAGE[1L], FIG6D_PAGE[2L]))
  invisible(panel)
}

if (sys.nframe() == 0L) fig6d_run()
