# Figure 3H: the lipid-treatment design, from hepatocyte isolation to its two read-outs, on one vertical axis (James,
# 1 January 2027: "align different elements of cartoon vertically"). It uses the pictures, the applied-lipid icon and the
# well counts of hepatocyte_perturbation_design_schematic.R, and the forked arrow of Figure 3D.
#
# It was drawn by fig3d_flow_panel() until then. That function places its words by their width at 6 pt and prints them
# larger, so they stood right of the axis; the siRNA design (old Figure 3D) still uses it.
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/saved_panels_networks.R")
source("scripts/reports/hepatocyte_perturbation_design_schematic.R")

FIG3H_PAGE <- c(80, 150)
FIG3H_X <- 40                   # the axis
FIG3H_HALF <- 17.28             # from the axis to each read-out, 24 x 0.72 pt
FIG3H_BAR <- 110
FIG3H_TIP <- 119
FIG3H_HEADING <- c("IN VITRO LIPID", "LOADING")
FIG3H_PICTURES <- data.frame(file = c("perfusion.png", "plate.png", "hepatocyte.png", "lipidomics.png", "sequencer.png"),
  width = c(15.7, 12.9, 11.4, 14.8, 11.6), height = c(12.07, 10.26, 11.17, 10.92, 11.89), stringsAsFactors = FALSE)

fig3h_lipid_panel <- function(numbers) {
  at <- match(FIG3H_PICTURES$file, FIG3D_PICTURES$file)
  stopifnot("A picture of Figure 3H is missing or stretched" = !anyNA(at) &&
    all(abs(FIG3H_PICTURES$width / FIG3H_PICTURES$height / (FIG3D_PICTURES$width[at] / FIG3D_PICTURES$height[at]) - 1) < .005))
  put <- function(file, x, y) {   # centred on x, y
    size <- unlist(FIG3H_PICTURES[FIG3H_PICTURES$file == file, c("width", "height")])
    msp_picture_pt(file.path("support/artwork/instruments", file), x - size[[1L]] / 2, y - size[[2L]] / 2, size[[1L]], size[[2L]])
  }
  words <- vapply(c("lipidomics", "RNA-seq"), msp_width_pt, numeric(1L), 7)
  stopifnot("The read-out words of Figure 3H touch" = 2 * FIG3H_HALF - sum(words) / 2 > 3)
  # The applied lipid: the icon's own drawn extent is centred `side` points from the axis, at the height of the cells.
  lipid <- function(side) {
    icon <- data.frame(x = 0, y = 0, turn = sign(side))
    tails <- fig3d_turned(icon, FIG3D_LIPID_TAILS$x, FIG3D_LIPID_TAILS$y)
    head <- fig3d_turned(icon, FIG3D_LIPID_HEAD[["x"]], FIG3D_LIPID_HEAD[["y"]])
    radius <- FIG3D_LIPID_HEAD[["radius"]] * FIG3D_LIPID_UNIT * sqrt(2)
    fig3d_lipid_layers(data.frame(x = FIG3H_X + side - mean(range(tails$x, head$x - radius, head$x + radius)),
      y = 89 - mean(range(tails$y, head$y - radius, head$y + radius)), turn = sign(side)))
  }
  text <- function(x, y, label, hjust = .5) msp_text_pt(x, y, label, 7, hjust = hjust)
  x <- FIG3H_X
  ends <- x + c(-FIG3H_HALF, FIG3H_HALF)
  pair <- 15.7 + 4 + 12.9       # the perfusion picture, a gap of 4 pt and the plate
  layers <- c(
    list(msp_text_pt(rep(x, 2L), c(8.5, 19.5), FIG3H_HEADING, 9, fontface = "bold"),
      text(c(x, x), c(33, 40.5), c("1\u02da hepatocyte", "isolation")),
      put("perfusion.png", x - pair / 2 + 7.85, 50.5), put("plate.png", x + pair / 2 - 6.45, 50.5),
      msp_arrow_pt(x, 60, x, 69, FIG3D_ARROW_PT, FIG3D_HEAD_PT), text(x, 78, "lipid treatment"),
      put("hepatocyte.png", x - 6.4, 86.6), put("hepatocyte.png", x + 6.4, 86.6), put("hepatocyte.png", x, 92)),
    lipid(-21), lipid(21),
    list(msp_line_pt(x, 100.5, x, FIG3H_BAR, FIG3D_ARROW_PT),
      msp_line_pt(ends[1L] - .2, FIG3H_BAR, ends[2L] + .2, FIG3H_BAR, FIG3D_ARROW_PT),
      msp_arrow_pt(ends, rep(FIG3H_BAR, 2L), ends, rep(FIG3H_TIP, 2L), FIG3D_ARROW_PT, FIG3D_HEAD_PT),
      text(x + 3, 107.5, "48 h", 0), text(ends, c(128, 128), c("lipidomics", "RNA-seq")),
      put("lipidomics.png", ends[1L], 138.2), put("sequencer.png", ends[2L], 138.2)))
  msp_artboard_panel(layers, list(numbers = as.data.frame(numbers)), c(0, 0, FIG3H_PAGE), bg = "transparent")
}

fig3h_lipid_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: lipid_treatment_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- fig3h_lipid_panel(fig3d_numbers())
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3H"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure3H  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height, FIG3H_PAGE[1L], FIG3H_PAGE[2L]))
  invisible(panel)
}

if (sys.nframe() == 0L) fig3h_lipid_run()
