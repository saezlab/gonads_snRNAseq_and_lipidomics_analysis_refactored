# Figure 3D: the primary-hepatocyte perturbation design, drawn from the repository.
#
#   Rscript scripts/reports/figure_3d_design_schematic.R --output=DIR    # to a scratch directory
#
# PARKED, 24 December 2026, pending James's hand-drawn version. He took 3D back: "i will make 3D
# manually for now so you can see what i want". So this script no longer produces a canonical
# panel: results/figure_panels/Figure3/Figure3D.pdf is withdrawn, 3D is a hand-made panel in the
# index again, and --output is required so a run cannot drop an uncatalogued file into the
# canonical folder. The script is kept, and kept working, because this is a step towards scripting
# 3D and not a retreat from the linked-panel rule: the reason it was withdrawn is that the
# artwork's five pictograms -- perfusion unit, six-well plate, hepatocytes with siRNA duplexes,
# mass spectrometer, sequencer -- are drawn illustrations that no script or data here can make, so
# the scripted panel could only be a text-and-arrow schematic. When James's version shows what the
# panel should look like, the geometry below is what it will be rebuilt on, and everything in
# fig3d_numbers() is still recomputed and asserted from tracked files on every run.
#
# James, 24 December 2026, on Figure 3: "we can add lipid treatment as an arm to D alongside siRNA
# transfection", and on the schematics generally: "please try to make 3D and all other handmade
# cartoon figures". So 3D stops being an Illustrator cartoon and becomes a panel like any other:
# derived from scripts and data here, written to results/figure_panels/, linked and never embedded
# (the hard rule of 23 December 2026). It is drawn in the idiom of Figures 1I and 2H, which went the
# same way earlier today: boxes of text joined by arrows, every length in absolute page points, every
# number recomputed and asserted before it is drawn.
#
# WHAT IS LOST, AND IT IS NOT NOTHING. The artwork's 3D is a pictorial cartoon: a perfusion unit and
# a six-well plate for the isolation, hepatocytes with siRNA duplexes for the transfection, a mass
# spectrometer for the lipidomics and a sequencer for the RNA-seq. Those five pictograms are drawn
# illustrations. No script and no data in this repository can produce them, and tracing them here
# would be copying the artwork rather than deriving the panel, which is the one thing the hard rule
# forbids. They are therefore dropped, not approximated, and 3D is rebuilt as a text-and-arrow
# schematic on the Figure 1I grid. That is a real change to how the panel looks, and it is James's
# call to take or leave: if he wants the pictograms, 3D stays a hand-made panel and the lipid arm is
# an Illustrator edit. Everything else in Figure 3 is scripted either way.
#
# WHAT THE PANEL NOW SAYS, and why the branch is the honest shape. Figure 3's in vitro work is two
# perturbations of one preparation, not one: primary hepatocytes are isolated, then either
# transfected with siRNA (the April round behind Figures 3E and 3F) or treated with an applied lipid
# (the CSB335 round behind Figures 3E and 3G), and both arms are read out by RNA-seq and by
# lipidomics. The old 3D showed only the siRNA arm, which is why the lipid treatment had to be
# explained twice in the text. The branch puts both arms under one isolation step and one readout.
#
# THE NUMBERS, all recomputed from tracked files on every run:
#   5 siRNA against a negative control   the contrasts of TableS20c, the April round
#   6 applied lipids against vehicle     the treatments of data/metabolomics/lipid_treatment/samples.csv
#   4 wells per arm                      TableS19 for the April siRNA round and the sample sheet for
#                                        the lipid round, which have to agree or this script stops
#
# GEOMETRY. The artwork's 3D occupies x 30-185 pt and y 234-315 pt on the FCGL_Fig3.ai artboard
# (measured 24 December 2026 from the text bounding boxes of the PDF-compatible stream). The branch
# needs more height than the single row of pictograms did, and the schematic is set on the Figure 1I
# box grid rather than on the cartoon's, so this is not a redraw in the artwork's own coordinates:
# there are no coordinates to recover for a layout the artwork never had. What is kept is the region.
# The page is 170 x 110 pt and goes at artboard x 20, y 214, which left-aligns it with the new
# Figure 3E below it and keeps its right edge at 190 pt, clear of the scatter at 200.5 pt
# (Figure 3F when this was written, Figure 3G after the split of 24 December 2026).
#
# TYPE SIZE. Measurements below are in the artwork's 6 pt units, as Figures 1I and 2H keep theirs, so
# that they can be compared with the .ai; FIG3D_SCALE lifts the whole drawing to the paper's 7 pt
# floor (MSP_TEXT_PT is c(7, 9) and msp_type_rules() clamps into it, so a 6 pt layer would reach the
# page at 7 pt and overrun boxes drawn for 6 pt text). The panel letter D stays in Illustrator.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt

FIG3D_SCALE <- 7 / 6
FIG3D_TEXT_PT <- 7
FIG3D_RULE_PT <- .2              # box rule, the paper's line weight and Figure 1I's
FIG3D_ARROW_PT <- .8             # arrow shaft, as Figures 1I and 2H draw it
FIG3D_HEAD_PT <- 2.8             # arrowhead side, likewise
FIG3D_ARROW_GREY <- "#555555"    # the 33% grey of the other two schematics
FIG3D_MARGIN_PT <- 2
FIG3D_ARROW_GAP <- 1.2           # the head stops short of the rule instead of crossing it

# Left, top, width and height of the drawing on the FCGL_Fig3.ai artboard, in points. Width and
# height are whole because cairo cuts a page down to whole points.
FIG3D_PAGE <- c(20, 214, 170, 110)

# The box grid, in the artwork's 6 pt units, from the left edge of the boxes and the top of box 1.
FIG3D_BOX_WIDTH <- 142                                 # full width; the two arms split it
FIG3D_GUTTER <- 9
FIG3D_ARM_WIDTH <- (FIG3D_BOX_WIDTH - FIG3D_GUTTER) / 2
FIG3D_BOXES <- data.frame(
  top    = c(0,   32,  32,  76),
  height = c(14.2, 24,  24, 14.2),
  left   = c(0,    0, FIG3D_ARM_WIDTH + FIG3D_GUTTER, 0),
  width  = c(FIG3D_BOX_WIDTH, FIG3D_ARM_WIDTH, FIG3D_ARM_WIDTH, FIG3D_BOX_WIDTH),
  ry = 1.574, rx = 2.836)
FIG3D_BOXES$centre <- FIG3D_BOXES$top + FIG3D_BOXES$height / 2 + 1.3   # baseline-block midpoint

# The two spacing values of Figure 1I, which James set as the one rule for every schematic box
# (24 December 2026): 5.892 pt below a bold heading, 5.202 pt between any other two lines.
FIG3D_GAP_HEAD <- 5.892
FIG3D_GAP_LINE <- 5.202

FIG3D_LINES <- data.frame(
  box  = c(1L, 2L, 2L, 2L, 3L, 3L, 3L, 4L),
  face = c("bold", "bold", "plain", "plain", "bold", "plain", "plain", "bold"),
  slot = c("isolation", "sirna_head", "sirna_arms", "sirna_wells",
           "lipid_head", "lipid_arms", "lipid_wells", "readout"),
  stringsAsFactors = FALSE)

## ---- the numbers, and what must still be true of them -----------------------

# The siRNA arm: the April 2025 primary-hepatocyte round, which is the round behind Figures 3E and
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

# The lipid arm: the CSB335 treatment round behind Figures 3E, 3G and S10G-S10J, counted from its
# own sample sheet rather than from a result table, so a well that was never analysed still counts
# as a well that was treated.
fig3d_lipids <- function(path = "data/metabolomics/lipid_treatment/samples.csv") {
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
  # One number is printed for both arms, so the two rounds have to agree about it. They do, at four
  # wells each; if either round is ever re-run at a different depth, this stops rather than printing
  # a well count that is true of only one half of the panel.
  stopifnot("The two arms of Figure 3D no longer share a well count" = sirna$wells == lipids$wells)
  list(sirna_arms = sirna$arms, sirna_control = sirna$control, lipid_arms = lipids$arms,
    wells = sirna$wells)
}

fig3d_labels <- function(numbers) {
  c(isolation = "1\u00b0 hepatocyte isolation",
    sirna_head = "siRNA transfection",
    sirna_arms = sprintf("%d siRNA vs control", numbers$sirna_arms),
    sirna_wells = sprintf("%d wells per arm", numbers$wells),
    lipid_head = "Lipid treatment",
    lipid_arms = sprintf("%d lipids vs vehicle", numbers$lipid_arms),
    lipid_wells = sprintf("%d wells per arm", numbers$wells),
    readout = "RNA-seq and lipidomics")
}

## ---- the drawing ------------------------------------------------------------

# A rounded rectangle as Illustrator draws one: straight sides and quarter-ellipse corners. The same
# function as Figures 1I and 2H use, with their corner radii, so the three schematics draw one box.
fig3d_round_rect <- function(left, top, width, height, rx, ry) {
  quarter <- seq(0, pi / 2, length.out = 16L)
  corner <- function(cx, cy, sx, sy, reverse = FALSE) {
    arc <- data.frame(x = cx + sx * rx * cos(quarter), y = cy + sy * ry * sin(quarter))
    if (reverse) arc[rev(seq_len(nrow(arc))), ] else arc
  }
  right <- left + width
  bottom <- top + height
  rbind(corner(left + rx, top + ry, -1, -1),
    corner(right - rx, top + ry, 1, -1, reverse = TRUE),
    corner(right - rx, bottom - ry, 1, 1),
    corner(left + rx, bottom - ry, -1, 1, reverse = TRUE))
}

fig3d_baselines <- function(lines = FIG3D_LINES, boxes = FIG3D_BOXES) {
  gap <- ifelse(lines$face == "bold", FIG3D_GAP_HEAD, FIG3D_GAP_LINE)
  unlist(lapply(split(seq_len(nrow(lines)), lines$box), function(i) {
    offset <- cumsum(c(0, gap[i][-length(i)]))
    boxes$centre[lines$box[i[1L]]] - max(offset) / 2 + offset
  }), use.names = FALSE)
}

fig3d_panel <- function(numbers) {
  k <- FIG3D_SCALE
  left <- FIG3D_PAGE[1L] + FIG3D_MARGIN_PT
  top <- FIG3D_PAGE[2L] + FIG3D_MARGIN_PT
  boxes <- FIG3D_BOXES
  centre_x <- boxes$left + boxes$width / 2

  lines <- FIG3D_LINES
  lines$baseline <- fig3d_baselines(lines)
  lines$label <- unname(fig3d_labels(numbers)[lines$slot])
  lines$width <- vapply(seq_len(nrow(lines)), function(i)
    msp_width_pt(lines$label[i], FIG3D_TEXT_PT, lines$face[i]), numeric(1L))

  # The drawing has to hold the numbers it is given. A longer arm count or a renamed round fails here
  # instead of running over a box rule, as it does in Figures 1I and 2H.
  stopifnot(
    "Every line of Figure 3D fits its box with a point and a half of clearance on each side" =
      all(lines$width + 3 <= boxes$width[lines$box] * k),
    "Figure 3D's drawing fits its page" =
      max(boxes$top + boxes$height) * k + 2 * FIG3D_MARGIN_PT <= FIG3D_PAGE[4L] &&
      FIG3D_BOX_WIDTH * k + 2 * FIG3D_MARGIN_PT <= FIG3D_PAGE[3L],
    "Figure 3D's text stays inside its own box" =
      all(lines$baseline - 4.3 > boxes$top[lines$box] &
        lines$baseline < (boxes$top + boxes$height)[lines$box]),
    "Figure 3D's lines are spaced by the panel's two gaps and nothing else" =
      all(round(diff(lines$baseline)[diff(lines$box) == 0L], 4L) %in%
        round(c(FIG3D_GAP_HEAD, FIG3D_GAP_LINE), 4L)),
    "The two arms of Figure 3D are the same width" = boxes$width[2L] == boxes$width[3L])

  rects <- do.call(rbind, lapply(seq_len(nrow(boxes)), function(i) {
    box <- boxes[i, ]
    cbind(fig3d_round_rect(left + box$left * k, top + box$top * k, box$width * k, box$height * k,
      box$rx * k, box$ry * k), box = i)
  }))

  # The branch, drawn with straight lines only: a stem down from the isolation box to a horizontal
  # bus, two arrows down from the bus into the arms, two stems down from the arms to a second bus,
  # and one arrow down into the readout box. Orthogonal rather than diagonal, because at this size a
  # diagonal arrow between two 78 pt boxes reads as a crossing rather than a branch.
  bus_top <- 23
  bus_bottom <- 66
  stem <- function(x, y, yend) msp_line_pt(left + x * k, top + y * k, left + x * k, top + yend * k,
    FIG3D_ARROW_PT, colour = FIG3D_ARROW_GREY)
  arrow <- function(x, y, yend) msp_arrow_pt(left + x * k, top + y * k, left + x * k, top + yend * k,
    FIG3D_ARROW_PT, FIG3D_HEAD_PT, colour = FIG3D_ARROW_GREY)
  bus <- function(y) msp_line_pt(left + centre_x[2L] * k, top + y * k, left + centre_x[3L] * k,
    top + y * k, FIG3D_ARROW_PT, colour = FIG3D_ARROW_GREY)

  layers <- list(
    ggplot2::geom_polygon(data = rects, ggplot2::aes(x, y, group = box), fill = "white",
      colour = "black", linewidth = msp_pt_to_linewidth(FIG3D_RULE_PT)),
    stem(centre_x[1L], boxes$top[1L] + boxes$height[1L], bus_top), bus(bus_top),
    arrow(centre_x[2L], bus_top, boxes$top[2L] - FIG3D_ARROW_GAP),
    arrow(centre_x[3L], bus_top, boxes$top[3L] - FIG3D_ARROW_GAP),
    stem(centre_x[2L], boxes$top[2L] + boxes$height[2L], bus_bottom),
    stem(centre_x[3L], boxes$top[3L] + boxes$height[3L], bus_bottom), bus(bus_bottom),
    arrow(centre_x[4L], bus_bottom, boxes$top[4L] - FIG3D_ARROW_GAP),
    msp_text_pt(left + centre_x[lines$box] * k, top + lines$baseline * k, lines$label,
      FIG3D_TEXT_PT, fontface = lines$face))
  msp_artboard_panel(layers, list(numbers = as.data.frame(numbers),
    lines = lines[c("slot", "label", "width")]), FIG3D_PAGE)
}

## ---- run --------------------------------------------------------------------

fig3d_run <- function(args = commandArgs(TRUE)) {
  # --output is required while the panel is parked: 3D is hand-made again, so nothing here may be
  # written into results/figure_panels/, where every file has to be a catalogued canonical panel.
  if (length(args) != 1L || !startsWith(args, "--output="))
    stop("Usage: figure_3d_design_schematic.R --output=DIRECTORY (the panel is parked: see the ",
      "note at the top of this script)", call. = FALSE)
  output <- sub("^--output=", "", args)
  if (startsWith(normalizePath(output, mustWork = FALSE), normalizePath("results/figure_panels", mustWork = FALSE)))
    stop("Figure 3D is hand-made again; do not write it into results/figure_panels/.", call. = FALSE)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  numbers <- fig3d_numbers()
  panel <- fig3d_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3D"), panel$width, panel$height,
    panel$bg)
  message(sprintf("Figure3D  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height,
    FIG3D_PAGE[3L], FIG3D_PAGE[4L]))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) fig3d_run()
