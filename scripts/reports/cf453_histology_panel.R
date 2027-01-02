# Figures 6C and S18C: representative livers per sex and diet, laid out from the tracked tiles.
#
#   Rscript scripts/reports/cf453_histology_panel.R --output=DIR
#
# 6C: H&E, females over males, standard beside Western diet, each tile cropped to the right-hand 60% of its width. S18C: the whole-liver photographs over the Sirius Red
# fields of the same four groups.
#
# The images are photographs and stained sections, so nothing here redraws them: the script places the twelve tiles
# that scripts/reports/cf453_histology_tiles.py cuts unchanged from the tracked histology panel
# (data/cohorts/cf453/histology/cf453_histology_panel.png), each checked against its SHA-256 in crops.csv before it is
# drawn. The crop of 6C keeps the full height and the same window of every tile, the one with the scale bar; nothing is
# stretched. The 100 um scale bars are the ones burned into the H&E and Sirius Red tiles; the livers lie on paper ruled in
# 5 mm squares, which is their scale. The photographs are turned by 180 degrees. The tiles are 621-625 pixels wide,
# about 670 per inch in 6C and 580 in S18C.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt

# Pages, in points from their top left corner. left and top place the first tile; the first 14 x 14 pt of S18C stay
# clear for the panel letter.
HISTOLOGY_6C <- list(page = c(95, 146), size = c(40, 66.5), pitch = c(42.5, 69), left = 10.5, top = 10)   # width, height
HISTOLOGY_S18C <- list(page = c(338, 180), size = 77, pitch = 79.5, left = 18, top = 22)
HISTOLOGY_GROUPS <- c("F-SD", "F-WD", "M-SD", "M-WD")

histology_tiles <- function() {
  folder <- file.path(analysis_current(), "06_western_diet_and_gene_lipid_circuitry/cf453_phenotype/histology")
  tiles <- utils::read.csv(file.path(folder, "crops.csv"), stringsAsFactors = FALSE)
  msp_require(tiles, c("file", "row", "group", "width_mm", "sha256"), "file")
  tiles$path <- file.path(folder, tiles$file)
  stopifnot("A histology tile is missing" = all(file.exists(tiles$path)))
  hashes <- vapply(tiles$path, function(file) digest::digest(file = file, algo = "sha256"), character(1L))
  stopifnot("A histology tile differs from its record in crops.csv" = all(hashes == tiles$sha256),
    "The histology is one tile for each image type and group" =
      nrow(tiles) == 12L && setequal(tiles$row, c("live", "he", "sirius_red")) && setequal(tiles$group, HISTOLOGY_GROUPS) &&
        all(table(tiles$row, tiles$group) == 1L),
    # One printed size for tiles cut at one size, so a scale bar means the same in all of them.
    "The histology tiles are not cut at one size" = diff(range(tiles$width_mm)) < .25)
  tiles$sex <- c(F = "Female", M = "Male")[substr(tiles$group, 1L, 1L)]
  tiles$diet <- sub("^..", "", tiles$group)
  tiles
}

histology_place <- function(tiles, column, row, at) {
  size <- rep_len(at$size, 2L); pitch <- rep_len(at$pitch, 2L)
  tiles$left <- at$left + pitch[1L] * (column - 1L)
  tiles$top <- at$top + pitch[2L] * (row - 1L)
  stopifnot("Histology tiles overlap or run past their page" = all(pitch > size) &&
    max(tiles$left) + size[1L] <= at$page[1L] && max(tiles$top) + size[2L] <= at$page[2L] && !anyDuplicated(tiles[c("left", "top")]))
  tiles
}

histology_images <- function(tiles, size) lapply(seq_len(nrow(tiles)), function(i) {
  pixels <- png::readPNG(tiles$path[i])
  if (tiles$row[i] == "live") pixels <- pixels[rev(seq_len(dim(pixels)[1L])), rev(seq_len(dim(pixels)[2L])), ]
  size <- rep_len(size, 2L)
  if (size[1L] < size[2L]) {   # a portrait tile is the right-hand part of the image at full height
    high <- dim(pixels)[1L]; wide <- dim(pixels)[2L]
    pixels <- pixels[, (wide - round(high * size[1L] / size[2L]) + 1L):wide, ]
    stopifnot("A tile is stretched" = abs(dim(pixels)[2L] / high - size[1L] / size[2L]) < .002)
  }
  ggplot2::annotation_raster(grDevices::as.raster(pixels), xmin = tiles$left[i], xmax = tiles$left[i] + size[1L],
    ymin = tiles$top[i], ymax = tiles$top[i] + size[2L], interpolate = TRUE)
})

histology_sexes <- function() stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("Female", "Male"))

histology_6c <- function(tiles) {
  at <- HISTOLOGY_6C; sexes <- histology_sexes()
  tiles <- tiles[tiles$row == "he", ]
  tiles <- histology_place(tiles, match(tiles$diet, c("SD", "WD")), match(tiles$sex, names(sexes)), at)
  middle <- at$size[1L] / 2 + at$pitch[1L] * 0:1; across <- at$size[2L] / 2 + at$pitch[2L] * 0:1
  # The sex of each row, as the drawn symbol, 5.7 pt left of the tiles to its middle.
  symbols <- lapply(1:2, function(i) ggplot2::annotation_custom(msp_sex_text(c("\u2640", "\u2642")[i],
    grid::unit((at$left - 5.7) / at$page[1L], "npc"),
    grid::unit(1 - (at$top + across[i]) / at$page[2L], "npc") - grid::unit(.358 * 7, "bigpts"),
    symbols = c(female = sexes[["Female"]], male = sexes[["Male"]]))))
  msp_artboard_panel(c(histology_images(tiles, at$size), list(msp_text_pt(at$left + middle, at$top - 3, c("SD", "WD"), 7)), symbols),
    list(tiles = tiles[c("file", "row", "group", "left", "top")]), c(0, 0, at$page))
}

histology_s18c <- function(tiles) {
  at <- HISTOLOGY_S18C; sexes <- histology_sexes()
  tiles <- tiles[tiles$row != "he", ]
  tiles <- histology_place(tiles, match(tiles$group, HISTOLOGY_GROUPS), match(tiles$row, c("live", "sirius_red")), at)
  middle <- at$size / 2 + at$pitch * 0:3
  msp_artboard_panel(c(histology_images(tiles, at$size),
    list(msp_text_pt(at$left + c(mean(middle[1:2]), mean(middle[3:4])), 8.5, names(sexes), 8, colour = unname(sexes), fontface = "bold"),
      msp_text_pt(at$left + middle, at$top - 3, rep(c("SD", "WD"), 2L), 7),
      msp_text_pt(at$left - 4, at$top + middle[1:2], c("Whole liver", "Sirius Red"), 7, angle = 90))),
    list(tiles = tiles[c("file", "row", "group", "left", "top")]), c(0, 0, at$page))
}

histology_run <- function(args = commandArgs(TRUE)) {
  if (length(args) != 1L || !startsWith(args, "--output=")) stop("Usage: cf453_histology_panel.R --output=DIRECTORY", call. = FALSE)
  output <- sub("^--output=", "", args)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  tiles <- histology_tiles()
  panels <- list(Figure6C = histology_6c(tiles), FigureS18C = histology_s18c(tiles))
  for (name in names(panels)) manuscript_panel_graphics(panels[[name]]$plot, file.path(output, name),
    panels[[name]]$width, panels[[name]]$height, panels[[name]]$bg)
  message("Wrote Figure 6C and Figure S18C to ", output)
  invisible(panels)
}

if (sys.nframe() == 0L) histology_run()
