# The primary-hepatocyte perturbation design, drawn from the repository. It is in no figure since
# 30 December 2026: it was Figure 3D, whose siRNA arm old Figure 3D already shows and whose lipid arm became
# Figure 3H (figure_4h_lipid_treatment_schematic.R). That script, old Figure 3D and the spatial sorting
# schematic read their pictograms, icons and well counts from this file.
#
#   Rscript scripts/reports/hepatocyte_perturbation_design_schematic.R                 # to results/figure_panels/_candidates/
#   Rscript scripts/reports/hepatocyte_perturbation_design_schematic.R --output=DIR    # to a scratch directory
#
# HISTORY. The panel was first scripted on 24 December 2026 as boxes of text, and withdrawn the same
# day in favour of the pictograms, which were drawn by hand instead.
# That version has been in FCGL_Fig3.ai since the evening of that day. This script draws it
# (25 December 2026), so the panel can be a link like the rest of Figure 3.
#
# WHAT IT SAYS. One preparation of primary hepatocytes, two perturbations of it, two read-outs: siRNA
# transfection (the April round behind Figures 3D and 3F) and lipid treatment (the CSB335 round behind
# Figures 3I to 3K), each read out by lipidomics and by RNA-seq.
#
# THE NUMBERS. None is printed, as in the artwork; the Figure 3 legend and the Methods carry them. They
# are still recomputed and asserted on every run, and kept with the plotted data:
#   5 siRNA against a negative control   the contrasts of Table S20c
#   6 applied lipids against vehicle     the treatments of data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv
#   4 wells per arm                      Table S19 for the siRNA round and the sample sheet for the lipid
#                                        round, which have to agree or this script stops
#
# GEOMETRY, measured from FCGL_Fig3.ai (saved 25 December 2026, 10:49). The artwork is a PDF whose page
# is the artboard, so every coordinate below is an artboard point and can be compared with the .ai.
#
# DRAWN AND PLACED. Text, arrows, the two siRNA duplexes and the two applied lipids are vector shapes
# drawn here. The perfusion unit, the six-well plate, the hepatocyte and the sequencer are illustrations
# that no script or data here can produce; they are the artwork's own images, lifted out of the .ai with
# their soft masks at native resolution, and tracked in support/artwork/instruments/. The mass spectrometer
# is the drawing the Cyp2c38 hetKO design uses, and is read from the same file. The panel letter stays in
# Illustrator.

## The repository root, from this script's own path when it is run as a script. When it is SOURCED -
## figure_4h_lipid_treatment_schematic.R reads its lipid icon and its well counts from here - the
## --file argument belongs to the caller, so the directory is only changed when it resolves to the
## repository and the caller's directory is kept otherwise.
local({
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  here <- if (length(arg)) dirname(dirname(dirname(normalizePath(sub("^--file=", "", arg[1L]))))) else ""
  if (nzchar(here) && file.exists(file.path(here, "scripts/config/plotting_themes.R"))) setwd(here)
  stopifnot("Run this from the repository root" = file.exists("scripts/config/plotting_themes.R"))
})
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt

FIG3D_TEXT_PT <- 8               # measured in FCGL_Fig3.ai
# The paper's one connector-arrow weight since 27 December 2026, when James asked that arrows of this
# kind be the same thickness across every figure. It was 0.3 pt with a 2.99 pt arrowhead side, measured
# in FCGL_Fig3.ai; it is now msp_page_arrow()'s own 0.4 pt shaft and its head, whose depth is 2.76 pt
# and whose half-width is 1.6 pt - an equilateral side of 3.2 pt reproduces that head to within 0.01 pt.
# old Figure 3D reads both constants out of this file at load time, so the two schematics move together.
# tests/test_panel_arrow_weight.R holds every arrow-helper call site in the repository to the shaft.
FIG3D_ARROW_PT <- .4             # arrow shaft
FIG3D_HEAD_PT <- 3.2             # arrowhead side; depth 2.771 pt, half-width 1.6 pt

# The link's rectangle on the FCGL_Fig3.ai artboard: left, top, width and height in points. Width and
# height are whole because cairo cuts a page down to whole points.
FIG3D_PAGE <- c(34, 232, 157, 92)

# Text runs by left edge and baseline.
FIG3D_TEXT <- data.frame(
  label = c("1\u02da hepatocyte", "isolation", "siRNA", "transfection", "lipid", "treatment",
    "lipidomics", "RNA-seq"),
  x = c(35.906, 45.466, 114.130, 104.786, 84.546, 74.762, 154.045, 146.070),
  baseline = c(250.632, 260.232, 240.720, 250.320, 300.172, 309.772, 279.989, 320.687),
  stringsAsFactors = FALSE)

# The two read-out arrows leave the hepatocyte cluster itself: the lipidomics arrow from the right of the
# cells, the RNA-seq arrow from their lower right corner, each starting FIG3D_CELL_GAP points clear of the
# nearest drawn pixel of the three hepatocyte images and well clear of the lipid-treatment icons. The
# RNA-seq arrow used to start at 126.57, 290.42, eleven points out in the empty space below and to the
# right of the cells, so that it did not read as coming from them (James, 27 December 2026).
FIG3D_ARROWS <- data.frame(readout = c(NA, "lipidomics", "RNA-seq"),
  x = c(75.79, 129.32, 125.23), y = c(274.35, 274.44, 281.29),
  xend = c(98.38, 151.19, 148.81), yend = c(274.35, 268.82, 297.80), stringsAsFactors = FALSE)

FIG3D_CELL_GAP <- 4.12           # points between a read-out arrow's tail and the hepatocyte ink
FIG3D_CELL_GAP_TOL <- .35        # how far the two arrows may differ from it
FIG3D_LIPID_GAP <- 6             # the least a read-out arrow may pass from a lipid-treatment icon

# Pictures by the top left corner and size of the whole image, transparent border included.
FIG3D_PICTURES <- data.frame(
  file = c("fig3d_perfusion.png", "fig3d_plate.png", rep("fig3d_hepatocyte.png", 3L),
    "fig3h_lipidomics.png", "fig3d_sequencer.png"),
  x = c(34.911, 53.939, 101.709, 109.185, 114.905, 157.702, 154.170),
  y = c(269.813, 265.180, 269.159, 274.728, 268.833, 252.624, 291.834),
  width = c(23.034, 18.982, 12.035, 12.035, 12.035, 21.807, 17.024),
  height = c(17.707, 15.094, 11.796, 11.796, 11.796, 16.087, 17.450), stringsAsFactors = FALSE)

# The siRNA duplex: two strands offset by one overhang and eight base pairs, in the artwork's own icon
# units, 1/43.2 pt each, y downwards.
FIG3D_SIRNA_AT <- data.frame(x = c(98.617, 120.075), y = c(256.249, 260.484))
FIG3D_SIRNA_UNIT <- 20 / 864
FIG3D_SIRNA_SHAPE <- data.frame(
  x = c(111, 36, seq(148, 678, length.out = 8L)), y = c(42.5, 155.5, rep(42.5, 8L)),
  xend = c(829, 754, seq(148, 678, length.out = 8L)), yend = c(42.5, 155.5, rep(155.5, 8L)),
  weight = c(24, 24, rep(12, 8L)))

# An applied lipid: a head and two tails, one of them kinked, in icon units turned by 45 degrees to the
# left and to the right.
FIG3D_LIPID_AT <- data.frame(x = c(95.023, 116.070), y = c(286.715, 288.554), turn = c(-1, 1))
FIG3D_LIPID_UNIT <- .0135821     # one icon unit along x and along y of the page, that is cos(45) of it
FIG3D_LIPID_HEAD <- c(x = 144, y = 144, radius = 95)
FIG3D_LIPID_TAILS <- data.frame(tail = c(1, 1, 2, 2, 2, 2), x = c(103.5, 103.5, 185.5, 185.5, 230.5, 230.5),
  y = c(215, 522, 215, 350, 397, 522))
FIG3D_LIPID_WEIGHT <- 23

## ---- the numbers, and what must still be true of them -----------------------

# The siRNA arm: the April 2025 primary-hepatocyte round, which is the round behind Figures 3D and
# 3F. Its arms are the contrasts of Table S20c, each fitted against the negative-control siRNA, and
# its well count is Table S19's for the same round. Both are tracked outputs, so this schematic does
# not need the external count matrix that Workflow 19 reads.
fig3d_sirna <- function(
    effects = "results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20c_april_round_knockdowns_limma_vs_Neg2.csv",
    efficiency = "results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv") {
  fits <- utils::read.csv(effects, stringsAsFactors = FALSE)
  msp_require(fits, c("contrast", "control"))
  arms <- sort(unique(fits$contrast))
  control <- unique(fits$control)
  stopifnot("The April siRNA round is fitted against one control" = length(control) == 1L,
    "The April siRNA round has lost or gained an arm" = length(arms) >= 2L,
    "An April siRNA arm is its own control" = !any(tolower(arms) == tolower(control)))

  rounds <- utils::read.csv(efficiency, stringsAsFactors = FALSE)
  msp_require(rounds, c("round", "n_control", "n_sirna"))
  april <- rounds[rounds$round == "2025-04-23", ]
  wells <- unique(c(april$n_control, april$n_sirna))
  stopifnot("The April round is not in the knockdown-efficiency table" = nrow(april) > 0L,
    "The April round does not have one well count per arm" = length(wells) == 1L)
  list(arms = length(arms), control = control, wells = as.integer(wells))
}

# The lipid arm: the CSB335 treatment round behind Figures 3I, 3J, 3K and S11D, counted from its
# own sample sheet rather than from a result table, so a well that was never analysed still counts
# as a well that was treated.
fig3d_lipids <- function(path = "data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv") {
  samples <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(samples, c("sample_id", "treatment"))
  counts <- table(samples$treatment)
  stopifnot("The lipid-treatment vehicle arm is not called VO" = "VO" %in% names(counts),
    "The lipid-treatment arms do not have one well count" = length(unique(counts)) == 1L,
    "The lipid treatment has lost or gained an arm" = length(counts) >= 2L)
  list(arms = length(counts) - 1L, wells = as.integer(counts[["VO"]]))
}

fig3d_numbers <- function() {
  sirna <- fig3d_sirna()
  lipids <- fig3d_lipids()
  # The panel draws the two arms alike and the legend gives one well count for both, so the two rounds
  # have to agree about it. They do, at four wells each.
  stopifnot("The two arms of the perturbation design no longer share a well count" = sirna$wells == lipids$wells)
  list(sirna_arms = sirna$arms, sirna_control = sirna$control, lipid_arms = lipids$arms,
    wells = sirna$wells)
}

## ---- the drawing ------------------------------------------------------------

fig3d_sirna_layers <- function(at, unit = FIG3D_SIRNA_UNIT) {
  shape <- FIG3D_SIRNA_SHAPE
  lapply(split(shape, shape$weight), function(d)
    msp_line_pt(at$x + d$x * unit, at$y + d$y * unit, at$x + d$xend * unit, at$y + d$yend * unit,
      d$weight[1L] * unit, lineend = if (d$weight[1L] > 12) "round" else "butt"))
}

fig3d_turned <- function(at, x, y) data.frame(x = at$x + FIG3D_LIPID_UNIT * (x - at$turn * y),
  y = at$y + FIG3D_LIPID_UNIT * (at$turn * x + y))

fig3d_lipid_layers <- function(at) {
  turned <- function(x, y) fig3d_turned(at, x, y)
  tails <- cbind(turned(FIG3D_LIPID_TAILS$x, FIG3D_LIPID_TAILS$y), tail = FIG3D_LIPID_TAILS$tail)
  theta <- seq(0, 2 * pi, length.out = 73L)[-73L]
  head <- turned(FIG3D_LIPID_HEAD[["x"]] + FIG3D_LIPID_HEAD[["radius"]] * cos(theta),
    FIG3D_LIPID_HEAD[["y"]] + FIG3D_LIPID_HEAD[["radius"]] * sin(theta))
  list(ggplot2::geom_path(data = tails, ggplot2::aes(x, y, group = tail), lineend = "round",
      linejoin = "round", linewidth = msp_linewidth(FIG3D_LIPID_WEIGHT * FIG3D_LIPID_UNIT * sqrt(2))),
    ggplot2::geom_polygon(data = head, ggplot2::aes(x, y), fill = "black"))
}

# Where the cells and the applied lipids actually are on the page, so that the arrows can be asserted
# against the drawing rather than against the images' transparent frames. Each hepatocyte picture is
# mostly empty border: its ink stops well inside the rectangle it is placed in.
fig3d_cell_ink <- function(picture, threshold = .1) {
  cells <- picture[picture$file == "fig3d_hepatocyte.png", ]
  stopifnot("The perturbation design no longer draws three hepatocytes" = nrow(cells) == 3L)
  do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    image <- png::readPNG(cells$path[i])
    alpha <- if (length(dim(image)) == 3L && dim(image)[3L] %in% c(2L, 4L))
      image[, , dim(image)[3L]] else array(1, dim(image)[1:2])
    ink <- which(alpha > threshold, arr.ind = TRUE)
    data.frame(x = cells$x[i] + (ink[, "col"] - .5) * cells$width[i] / ncol(alpha),
      y = cells$y[i] + (ink[, "row"] - .5) * cells$height[i] / nrow(alpha))
  }))
}

fig3d_lipid_ink <- function(n = 120L) {
  theta <- seq(0, 2 * pi, length.out = 73L)[-73L]
  do.call(rbind, lapply(seq_len(nrow(FIG3D_LIPID_AT)), function(i) {
    at <- FIG3D_LIPID_AT[i, ]
    tails <- do.call(rbind, lapply(split(FIG3D_LIPID_TAILS, FIG3D_LIPID_TAILS$tail), function(d)
      do.call(rbind, lapply(seq_len(nrow(d) - 1L), function(k) {
        s <- seq(0, 1, length.out = n)
        fig3d_turned(at, d$x[k] + s * (d$x[k + 1L] - d$x[k]), d$y[k] + s * (d$y[k + 1L] - d$y[k]))
      }))))
    rbind(tails, fig3d_turned(at, FIG3D_LIPID_HEAD[["x"]] + FIG3D_LIPID_HEAD[["radius"]] * cos(theta),
      FIG3D_LIPID_HEAD[["y"]] + FIG3D_LIPID_HEAD[["radius"]] * sin(theta)))
  }))
}

# The shortest distance from a drawn thing to an arrow's tail, and to the whole shaft.
fig3d_gap_to_tail <- function(ink, x, y) min(sqrt((ink$x - x)^2 + (ink$y - y)^2))
fig3d_gap_to_arrow <- function(ink, x, y, xend, yend) {
  dx <- xend - x
  dy <- yend - y
  t <- pmin(1, pmax(0, ((ink$x - x) * dx + (ink$y - y) * dy) / (dx^2 + dy^2)))
  min(sqrt((ink$x - x - t * dx)^2 + (ink$y - y - t * dy)^2))
}

fig3d_panel <- function(numbers) {
  text <- FIG3D_TEXT
  text$right <- text$x + vapply(text$label, msp_width_pt, numeric(1L), size = FIG3D_TEXT_PT)
  picture <- FIG3D_PICTURES
  picture$path <- file.path("support/artwork/instruments", picture$file)
  right <- FIG3D_PAGE[1L] + FIG3D_PAGE[3L]
  bottom <- FIG3D_PAGE[2L] + FIG3D_PAGE[4L]
  readouts <- FIG3D_ARROWS[!is.na(FIG3D_ARROWS$readout), ]
  cells <- fig3d_cell_ink(picture)
  lipids <- fig3d_lipid_ink()
  cell_gap <- vapply(seq_len(nrow(readouts)), function(i)
    fig3d_gap_to_tail(cells, readouts$x[i], readouts$y[i]), numeric(1L))
  lipid_gap <- vapply(seq_len(nrow(readouts)), function(i)
    fig3d_gap_to_arrow(lipids, readouts$x[i], readouts$y[i], readouts$xend[i], readouts$yend[i]),
    numeric(1L))
  stopifnot(
    "A perturbation design picture is missing from support/artwork/instruments" = all(file.exists(picture$path)),
    "The perturbation design's text runs past its page" = all(text$x >= FIG3D_PAGE[1L] & text$right <= right) &&
      all(text$baseline - .716 * FIG3D_TEXT_PT >= FIG3D_PAGE[2L] &
        text$baseline + .212 * FIG3D_TEXT_PT <= bottom),
    "A perturbation design picture runs past its page" = all(picture$x >= FIG3D_PAGE[1L] &
      picture$y >= FIG3D_PAGE[2L] & picture$x + picture$width <= right & picture$y + picture$height <= bottom),
    "The perturbation design draws one arrow into the hepatocytes and one to each read-out" =
      setequal(stats::na.omit(FIG3D_ARROWS$readout), c("lipidomics", "RNA-seq")) && sum(is.na(FIG3D_ARROWS$readout)) == 1L,
    "A perturbation design read-out arrow no longer leaves the hepatocytes themselves" =
      all(abs(cell_gap - FIG3D_CELL_GAP) <= FIG3D_CELL_GAP_TOL),
    "A perturbation design read-out arrow passes too close to the lipid-treatment icons" =
      all(lipid_gap >= FIG3D_LIPID_GAP))
  layers <- c(
    lapply(seq_len(nrow(picture)), function(i)
      msp_picture_pt(picture$path[i], picture$x[i], picture$y[i], picture$width[i], picture$height[i])),
    unlist(lapply(seq_len(nrow(FIG3D_SIRNA_AT)), function(i) fig3d_sirna_layers(FIG3D_SIRNA_AT[i, ])),
      recursive = FALSE),
    unlist(lapply(seq_len(nrow(FIG3D_LIPID_AT)), function(i) fig3d_lipid_layers(FIG3D_LIPID_AT[i, ])),
      recursive = FALSE),
    msp_arrow_pt(FIG3D_ARROWS$x, FIG3D_ARROWS$y, FIG3D_ARROWS$xend, FIG3D_ARROWS$yend,
      FIG3D_ARROW_PT, FIG3D_HEAD_PT),
    list(msp_text_pt(text$x, text$baseline, text$label, FIG3D_TEXT_PT, hjust = 0)))
  # Transparent, so that nothing beside the panel is covered by its page.
  msp_artboard_panel(unname(layers), list(numbers = as.data.frame(numbers)), FIG3D_PAGE, bg = "transparent")
}

## ---- the compact column that Figures old 3D and 3H share --------------------------

# One treatment of the hepatocytes as a short column: isolation, one arrow, the treatment line over the
# cells with its icons on either side of them, and one arrow that branches to the two instruments, with
# the length of the treatment beside its stem. James set it for the lipid treatment (3H) on 30 December
# 2026 and asked for the siRNA design (old 3D) in the same format the same day. The page is 4 pt wider than
# the drawing to the left of x = 0 so that "lipidomics" is not cut off at the page edge. `icons` are the
# layers drawn beside the cells.
FIG3D_FLOW_PAGE <- c(-4, 0, 68, 110)
FIG3D_FLOW_TEXT_PT <- 6
FIG3D_FLOW_X <- 30
fig3d_flow_panel <- function(treatment, hours, icons, numbers) {
  picture <- FIG3D_PICTURES
  picture$x <- c(12.4, 31.2, 17.9, 25.0, 30.4, 8.0, 40.4)
  picture$y <- c(16.5, 18.0, 50.6, 55.8, 50.2, 95.5, 95.0)
  picture$width <- c(15.7, 12.9, 11.4, 11.4, 11.4, 14.8, 11.6)
  picture$height <- c(12.07, 10.26, 11.17, 11.17, 11.17, 10.92, 11.89)
  text <- data.frame(label = c("1\u02da hepatocyte", "isolation", treatment, "lipidomics", "RNA-seq"),
    centre = c(rep(FIG3D_FLOW_X, 3L), 13.5, 48), baseline = c(6, 13.3, 46.5, 92.5, 92.5))
  width <- vapply(text$label, msp_width_pt, numeric(1L), size = FIG3D_FLOW_TEXT_PT)
  stopifnot("The text of the design of Figures old 3D and 3H runs past its page" =
    all(text$centre - width / 2 >= 0 & text$centre + width / 2 <= FIG3D_FLOW_PAGE[3L] + FIG3D_FLOW_PAGE[1L]))
  stopifnot("A pictogram of the design of Figures old 3D and 3H is stretched" =
    max(abs(picture$width / picture$height / (FIG3D_PICTURES$width / FIG3D_PICTURES$height) - 1)) < .005)
  x <- FIG3D_FLOW_X
  layers <- c(lapply(seq_len(nrow(picture)), function(i) msp_picture_pt(file.path("support/artwork/instruments",
      picture$file[i]), picture$x[i], picture$y[i], picture$width[i], picture$height[i])),
    icons,
    msp_arrow_pt(c(x, x, x), c(31.5, 77, 77), c(x, 17, 44), c(39, 85, 85), FIG3D_ARROW_PT, FIG3D_HEAD_PT),
    list(msp_line_pt(x, 69, x, 77, FIG3D_ARROW_PT),
      msp_text_pt(x + 3, 75.3, hours, FIG3D_FLOW_TEXT_PT, hjust = 0),
      msp_text_pt(text$centre - width / 2, text$baseline, text$label, FIG3D_FLOW_TEXT_PT, hjust = 0)))
  msp_artboard_panel(unname(layers), list(numbers = as.data.frame(numbers)), FIG3D_FLOW_PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fig3d_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: hepatocyte_perturbation_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/_candidates"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  numbers <- fig3d_numbers()
  panel <- fig3d_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "hepatocyte_perturbation_design"), panel$width, panel$height, panel$bg)
  message(sprintf("hepatocyte_perturbation_design  %.2f x %.2f mm (%g x %g pt), top left %g, %g on the artboard",
    panel$width, panel$height, FIG3D_PAGE[3L], FIG3D_PAGE[4L], FIG3D_PAGE[1L], FIG3D_PAGE[2L]))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) fig3d_run()
