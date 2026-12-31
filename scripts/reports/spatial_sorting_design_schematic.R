# The spatial sorting approach behind the sorted-hepatocyte fractions, drawn top to bottom.
#
#   Rscript scripts/reports/spatial_sorting_design_schematic.R --output=DIR
#
# THIS WAS FIGURE 5I UNTIL 28 DECEMBER 2026, when James asked for its key elements to be folded into
# Figure 4F - which becomes one cartoon covering MALDI-MS imaging and spatial sorting together - and
# for the panel to be dropped from Figure 5. Figure 5's bottom row is G, H and I, and Figure 5I is now
# the N-acyl chain panel that was 6J. The name Figure 5I in the comments and assertions below is
# therefore historical; the artwork's new home is Figure 4's business, which is why this script no
# longer has a default output directory and refuses to write into Figure 5 at all.
#
# The three plots of Figure 5's bottom row are read against one experiment that the figure never showed:
# hepatocytes of a wild-type liver separated by zone and measured as two fractions of each mouse. This
# panel is that experiment, as a cartoon, in the column form the design schematics of this paper use.
#
# WHAT IT DRAWS, AND WHY IT IS THE PROTOCOL AND NOT A SPLIT. Until 27 December 2026 this panel was text
# and flat shapes - a heading, a wedge, two arrows, two grey discs - which is why it did not read like
# Figures old 3D and 6A. It follows those cartoons now, reusing the hepatocyte cells and adding a magnetic
# bead. It is now drawn as the Methods
# describe the sort, in the pictorial register of Oskar's thesis Figure 4a, which draws the same
# experiment left to right: liver -> semi-automated perfusion -> a periportal hepatocyte carrying the
# biotinylated anti-E-cadherin antibody and a streptavidin Dynabead -> a tube on a magnet, the
# bead-bound cells held against the wall while the free cells stay in suspension. The column runs
# downwards here, because Figures old 3D and 6A do.
#
# FEWER WORDS, AND THE READOUT REACHED FROM BOTH FRACTIONS. The 27 December redraw described above
# left seven strings on the page. James asked the same day for less text and for the single short
# arrow into the readout to become two bigger ones leaving the two fractions, so four of those
# strings went - "Magnetic sorting", "magnetic bead" and the "1<degree>" of "1<degree> hepatocyte",
# each of them something the drawing already says - and the 4.5 pt arrow on the axis became a pair
# of 21.8 pt arrows, one from under each disc, converging on "Lipidomics". The room came out of the
# stages above: everything from the perfusion unit down moved up by between 1 and 8.5 pt. The drawn
# ink still runs from y 5.47 to 169.70, so the figure row is as level as it was.
#
# THE LABEL DROPPED AND THE THREE SHORT ARROWS LENGTHENED, 27 DECEMBER 2026 (second pass). James:
# "move the anti-E-Cadherin text down, leave the little cartoon to the left of it where it is, and
# make the three tiny arrows a bit longer". The cell, the antibody and the bead are untouched; only
# the words moved, from baseline 75 - level with the cell's centre - to baseline 81, which puts them
# below it. The words no longer stand beside the antibody, so they no longer have to start clear of
# it: text_x came in from 37 to 31, which is what let the page narrow (below). The three arrows on
# the column's axis were 4.5, 4.8 and 5.5 pt and are now 7.3, 7.3 and 7.1 pt. Almost all of that
# came from the `from` end, as asked, but the first arrow could not reach 7 pt that way alone - the
# lobule slice ends at y 33.5 and the isolation stage opens at 42.5, so 9 pt of white have to carry
# it - and it took 0.7 pt from its `to` end as well. No stage was shrunk and the page did not grow.
# The shaft went 0.3 -> 0.4 pt with the arrow rule of 27 December 2026 (see SSD_ARROW_PT).
#
# A LITTLE SMALLER, 27 DECEMBER 2026. James asked for 5I to be a bit smaller and the bottom row to be
# distributed evenly. Height is fixed by the row, so the page narrowed, 96 -> 91 pt, by redrawing at
# the new size: nothing is scaled, and no coordinate but the label's text_x moved.
#
# CARTOON HEPATOCYTES THROUGHOUT, AND NO PERFUSION UNIT, 28 DECEMBER 2026. James: "figure 6i: replace
# grey circles with little cartoon hepatocytes (get from cartoons throughout figures); also replace the
# perfusion device and the text next to it with the same 3 cartoon hepatocytes as in 4D". Two changes:
#
#   EVERY CELL IS NOW A HEPATOCYTE, NOT A DISC. The cells were plain filled circles. They are now the
#   six-sided cell the paper's hepatocyte cartoon draws (support/artwork/instruments/fig3d_hepatocyte.png),
#   as a VECTOR in the zone's own grey rather than as the artwork's red raster - see THE COLOURS SAY THE
#   ZONE below, which this does not get to break. The shape is measured off that file: its ink is 66 x 59
#   px, which is a hexagon of circumradius r with vertices at 0, 60 ... 300 degrees (width 2r, height
#   1.732r), and its nucleus is a disc of 0.32 r at 0.72 of the cell's luminance. Both are reproduced
#   here, the nucleus by darkening the zone grey by that same 0.72 so the contrast is the artwork's and
#   not an invention. A cell smaller than 4 pt, or one that carries its zone's name in the middle, is
#   drawn without the nucleus: at 2.6 pt it prints as a smudge, and under "PC" or "PP" it is not seen.
#
#   THE ISOLATION STAGE IS THREE HEPATOCYTES AND NO WORDS. The perfusion unit and the two lines
#   "Hepatocyte / isolation" beside it are gone, replaced by the cluster of three cartoon hepatocytes
#   the hepatocyte perturbation design draws, at that design's own sizes and relative offsets (FIG3D_PICTURES: 12.035 x 11.796 pt each,
#   offset 0 / 7.476 / 13.196 pt across and 0.326 / 5.895 / 0 pt down). The cluster is the artwork's
#   red raster, as that design places it, because at this stage nothing has been sorted and no zone is being
#   claimed. It is centred on the column's axis now that no text stands beside it, and it occupies
#   almost exactly the band the perfusion unit did (25.23 x 17.69 pt against 23.03 x 17.71), so the
#   arrows above and below it did not have to move again.
#   THE PANEL NO LONGER SAYS "Hepatocyte isolation" ANYWHERE. Two of the five strings went with this
#   change and three are left. **Figure 6's legend has to name the isolation step instead.**
#   fig3d_perfusion.png is NOT orphaned and is not removed: The hepatocyte perturbation design still places it.
#
# The sort is NOT symmetric, and the drawing must not suggest that it is. E-cadherin is a periportal
# surface marker, so the beads are on the PERIPORTAL cells only: the bead-bound cells held on the
# magnet are the periportal fraction and the cells left in suspension are the pericentral-enriched
# fraction. Beads on both sides, or two beads leaving one splitter, would be wrong, and the assertions
# below refuse to draw either.
#
# THE COLOURS SAY THE ZONE. Pericentral is grey25 and periportal grey62 throughout - the wedge, the
# cells inside the tube and the two fractions - so a reader can follow one zone down the column. Text
# written on a filled shape follows the fill: white on the dark pericentral grey, BLACK on the light
# periportal grey, because white on grey62 is about 1.9:1 and unreadable at print size. The greys
# themselves are settled and are not to change. THIS IS WHY THE CELLS TAKE THE CARTOON'S SHAPE AND NOT
# ITS COLOUR: fig3d_hepatocyte.png is red, red means ovaries everywhere else in the paper, and two
# identical red cells at the foot of the column would end the zone thread that the whole drawing is.
# The three cells of the isolation stage ARE the red artwork, because that stage claims no zone.
#
# IT IS A SCHEMATIC, so it is drawn rather than fitted, but the cohort it depicts is counted from the
# repository on every run, not written here: the lipidomics sample sheet of the sorted-hepatocyte
# experiment supplies the mice, their gonadal sexes and the two fractions of each. NO NUMBER IS PRINTED
# on the page - no bead count, no cell count, no n; the n belongs in the legend, as it does in Figures
# old 3C and 4F - but a delivery that is no longer ten mice in two fractions, balanced between the sexes,
# fails in sorting_design_cohort() below.
#
# DRAWN AND PLACED. The lobule slice is msp_lobule_wedge(), the cartoon Figures 4A, 5A, 5D and 6F
# all carry, laid on its side with the central vein at the left. The isolation stage is three copies of
# the tracked illustration support/artwork/instruments/fig3d_hepatocyte.png, at the size and in the cluster
# the hepatocyte perturbation design places them, so the two schematics draw the same isolation step. Everything else - cells,
# antibody, bead, tube, magnet, fractions - is a vector shape drawn here.
#
# Everything is placed in absolute page points from the top left corner, x right and y down, as
# Illustrator shows them. Hard-coded coordinates are correct here, not a smell.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")   # msp_page, msp_page_text, msp_page_arrow, msp_lobule_wedge
source("scripts/reports/saved_panels_networks.R") # msp_picture_pt

# The sorted-hepatocyte lipidomics delivery: one pericentral-enriched and one periportal-enriched
# fraction of each mouse. Read for its roster alone; the measurements are Figure 6J's business.
SSD_SAMPLES <- paste0("data/metabolomics/sorted_hepatocytes_exp1_20261106/",
  "sorted_hepatocytes_exp1_20261106_samples.csv")

# The page. Widened from 78 to 96 pt on 27 December 2026: a tube, a magnet and a labelled cell do not
# fit in 78 pt, and the 18 pt came out of the bottom row's three gutters (13.7556 -> 7.7556 pt), so no
# data panel of the row was narrowed or rescaled to make room for it. Narrowed again to 91 pt later
# the same day, when James asked for 5I to be a bit smaller: dropping the anti-E-cadherin label below
# the cell freed its text_x, so the drawing's right-hand ink came in from 91.25 to 85.60 pt and the
# page could follow it. The page hugs the drawing throughout.
SSD_PAGE_PT <- c(width = 91, height = 175)   # the Fig5I row of results/figure_panels/main_figure_layout.csv
SSD_ZONE_GREYS <- c(PC = "grey25", PP = "grey62")
SSD_TEXT_PT <- 8          # old Figure 3D's type, read from FIG3D_TEXT_PT in the artwork
SSD_ZONE_LABEL_PT <- 7    # the zone names, as every other lobule slice in the paper sets them
# 0.4 pt since 27 December 2026, when James asked that connector arrows be one thickness across every
# figure ("make this a rule across the figures that such arrows should always have the same
# thickness"). It was 0.3 pt, old Figure 3D's shaft; 0.4 pt is msp_page_arrow()'s own default and the
# weight the majority of the paper's flow arrows already carried. tests/test_panel_arrow_weight.R
# holds every arrow-helper call site in the repository to it. The head is unchanged.
SSD_ARROW_PT <- .4        # the paper's one connector-arrow shaft
SSD_HEAD_SIDE_PT <- 2.99  # old Figure 3D's arrowhead, as the side of an equilateral triangle
SSD_CAP <- .716           # Arial capital height, as a share of the type size
SSD_DESCENDER <- .212
SSD_AXIS_PT <- 52         # the column's axis, a little right of centre: the magnet stands at the
                          # tube's right-hand wall and the labelled cell at the far left
# FLUORO GREEN SINCE 28 DECEMBER 2026, when this cartoon became the bottom row of Figure 4F. James,
# answer 21: "a fluoro green for the E-cadherin beads, chosen to read clearly on the zone greys". The
# bead colour and the magnet's body were ONE constant until then, which is why the magnet now has its
# own: a magnet is not a bead and must not turn green with them. figure_5f_design_schematic.R asserts
# that this green stands clear of the cartoon cell it is drawn on, which is what "reads on it" has to
# mean at print size; it was asserted against the two zone greys until that panel stopped using them.
# #39FF14 until the evening of 28 December 2026, when James named the green he wanted: "5E: change
# green to #37e616". It is a little deeper and reads the same way on the cartoon cell.
SSD_BEAD_COLOUR <- "#37e616"
SSD_MAGNET_COLOUR <- "grey15"
# THE CARTOON HEPATOCYTE'S OWN TWO COLOURS, measured from support/artwork/instruments/fig3d_hepatocyte.png
# as the modal opaque pixel of its body and of its nucleus. They exist because James asked on
# 28 December 2026 that Figure 4F "use the same hepatocyte cartoon throughout the bottom row instead
# of the grey and black hexagons... the green dots are the distinguishing feature between PC and PP".
# A cell drawn in these colours is the cartoon that the isolation stage places as a picture, drawn as
# a vector at whatever size the stage needs; figure_5f_design_schematic.R asserts that the two
# numbers below are still the PNG's own, so the vector and the picture cannot drift apart.
SSD_CELL_FILL <- "#B04545"
SSD_CELL_NUCLEUS <- "#942C2C"
SSD_BEAD_PT <- .9         # a bead on a cell in the tube
SSD_FRACTION_BEAD_PT <- 1.6
SSD_CELL_PT <- 2.6        # a cell in the tube
# The hepatocyte cartoon, measured off support/artwork/instruments/fig3d_hepatocyte.png: its ink is a
# hexagon 66 px wide and 59 px tall, which is circumradius r with vertices at 0, 60 ... 300 degrees
# (2r by 1.732r), and its nucleus is a disc of 0.32 r drawn at 0.72 of the cell's own luminance.
SSD_NUCLEUS_SHARE <- .32
SSD_NUCLEUS_KEEP <- .72
SSD_NUCLEUS_MIN_PT <- 4   # below this a nucleus prints as a smudge, so the cell is drawn without one
# The isolation stage: the three cartoon hepatocytes the hepatocyte perturbation design draws, at that design's own size and in that design's own
# cluster. Taken from FIG3D_PICTURES in scripts/reports/hepatocyte_perturbation_design_schematic.R, as offsets from
# the cluster's top left corner - that file cannot be sourced here, because it setwd()s at load - and
# asserted against those numbers below so the two schematics cannot drift apart.
SSD_ISOLATION <- list(file = "fig3d_hepatocyte.png", width = 12.035, height = 11.796,
  dx = c(0, 7.476, 13.196), dy = c(.326, 5.895, 0))

# The head msp_page_arrow() takes, from the equilateral side old Figure 3D draws.
SSD_HEAD_PT <- SSD_HEAD_SIDE_PT * sqrt(3) / 2
SSD_HALF_PT <- SSD_HEAD_SIDE_PT / 2

sorting_design_cohort <- function(path = SSD_SAMPLES) {
  samples <- utils::read.csv(path, stringsAsFactors = FALSE)
  stopifnot("The sorted-hepatocyte sample sheet no longer names a class for every sample" =
    all(c("sample_id", "class") %in% names(samples)) && !anyNA(samples$class))
  # sample_id is <injection>_<mouse>_<zone> and class is <sex>_<zone>; both are read, and the zone
  # each gives is required to agree, so a mislabelled fraction stops the panel.
  parts <- strsplit(samples$sample_id, "_", fixed = TRUE)
  stopifnot("A sorted-hepatocyte sample is not named <injection>_<mouse>_<zone>" = all(lengths(parts) == 3L))
  samples$mouse <- vapply(parts, `[[`, character(1L), 2L)
  samples$zone <- vapply(parts, `[[`, character(1L), 3L)
  samples$sex <- sub("_.*$", "", samples$class)
  stopifnot("The zone of a sorted-hepatocyte sample disagrees with its class" =
    identical(samples$zone, unname(c(pericentral = "PC", periportal = "PP")[sub("^.*_", "", samples$class)])))
  roster <- unique(samples[c("mouse", "sex")])
  fractions <- table(samples$zone)
  stopifnot("The sorted-hepatocyte delivery is no longer two fractions of each mouse" =
      setequal(names(fractions), c("PC", "PP")) && all(fractions == nrow(roster)) &&
      nrow(samples) == 2L * nrow(roster),
    "The sorted-hepatocyte delivery is no longer balanced between the gonadal sexes" =
      setequal(roster$sex, c("female", "male")) && length(unique(table(roster$sex))) == 1L)
  data.frame(mice = nrow(roster), per_sex = unname(table(roster$sex)[["female"]]),
    fractions_per_mouse = 2L, zones = paste(sort(names(fractions)), collapse = " and "))
}

## ---- the column, in page points ---------------------------------------------

# Each stage is given its own band so that a change to one does not push another off the page; the
# bands are checked against the page, and against each other, in sorting_design_panel() below.
#
# TIGHTENED ON 27 DECEMBER 2026 so that the readout could be reached by two long arrows instead of
# one short one, WITHOUT the page growing: every stage from the perfusion unit down moved up, by
# between 1 and 8.5 pt, and the twelve points that freed were spent on the arrows into the readout.
# The page did not grow to pay for it, and the top of the column - the heading and the lobule slice -
# has not moved, so the figure row stays level. The three short arrows of the axis were lengthened
# again later the same day (see the head of this file); every y below is otherwise as it was.
SSD_LAYOUT <- list(
  heading = c(x = SSD_AXIS_PT, baseline = 11.2),
  wedge = c(left = 19, top = 14.5, length = 66, width = 19),
  arrow1 = c(x = SSD_AXIS_PT, from = 34.5, to = 41.8),
  # The isolation: the hepatocyte perturbation design's cluster of three hepatocytes, centred on the column's axis because no
  # words stand beside it any more. x, y is the cluster's top left corner. It sits in the band the
  # perfusion unit held (42.5 to 60.19, against 42.5 to 60.21), so the arrows around it did not move.
  isolation = c(x = SSD_AXIS_PT - (max(SSD_ISOLATION$dx) + SSD_ISOLATION$width) / 2, y = 42.5),
  arrow2 = c(x = SSD_AXIS_PT, from = 60.9, to = 68.2),
  # The labelling step: one hepatocyte, the antibody on its surface and the bead the antibody holds.
  label_step = c(cell_x = 15, cell_y = 77, cell_r = 5.5, stem = 5, arm = 3.6, spread = 40,
    bead_at = 8.95, bead_r = 2.6, text_x = 31, baseline1 = 81),
  arrow3 = c(x = SSD_AXIS_PT, from = 83.4, to = 90.5),
  # The magnet step: the tube, the cells in it, and the magnet at its right-hand wall. It writes no
  # words: a horseshoe magnet holding bead-bound cells against the tube wall is magnetic sorting.
  sorting = c(tube_left = 41, tube_right = 63, tube_top = 92.8, tube_shoulder = 107.3,
    magnet_x = 69.5, magnet_y = 105.5, magnet_outer = 8, magnet_inner = 4.5, magnet_arm = 3),
  # The magnet step gives both fractions at once, so the flow forks here, from one tube and one
  # magnet to the two fractions. It is a fork in the drawing, never a splitter.
  arrow4 = c(x = SSD_AXIS_PT, from = 120.8, left_x = 33, right_x = 71, to = 125.5),
  fractions = c(left = 28, right = 76, centre_y = 136.5, radius = 8),
  # Both fractions are measured, so two arrows leave the step and converge on the readout, one from
  # under each disc and clear of its beads. Until 27 December 2026 this was a single 4.5 pt arrow on
  # the column's axis, which said the readout followed the pair rather than each of them; James asked
  # for the pair. Each is longer than an arm of the fork above, which is asserted below.
  arrow5 = c(from_x = 28, from = 148.5, to_x = 46, to = 160.8),
  arrow6 = c(from_x = 76, from = 148.5, to_x = 58, to = 160.8),
  readout = c(x = SSD_AXIS_PT, baseline = 168))

# Where the cells stand inside the tube. The bead-bound ones are held against the wall the magnet is
# at, which is the right-hand one; the unbound ones stay in suspension away from it. Every y moved up
# by 7.7 pt with the tube on 27 December 2026, so each cell keeps the place in the tube it had.
SSD_BOUND_CELLS <- data.frame(x = c(58.6, 58.6, 57.6, 54.5), y = c(97.3, 103.8, 109.8, 114.3), beads = 3L)
SSD_FREE_CELLS <- data.frame(x = c(46.5, 44.5, 46.5, 49), y = c(96.8, 103.3, 109.8, 114.8))

# A filled disc, in page points.
ssd_disc <- function(x, y, r, fill) grid::circleGrob(msp_x(x), msp_y(y), grid::unit(r, "bigpts"),
  gp = grid::gpar(fill = fill, col = NA))

# Text centred on a filled shape: Arial capitals are .716 of the type size tall, so a baseline .358 of
# it below the centre puts them on the middle of the shape.
ssd_centred_text <- function(label, x, y, size, colour)
  msp_page_text(label, x, y + .358 * size, size = size, colour = colour, hjust = .5)

# How far the hepatocyte's rim is from its centre in a given direction. The cartoon is a hexagon with
# vertices at 0, 60 ... 300 degrees, so the rim is at the circumradius along those six directions and
# at r cos(30) at the middle of each edge. Used so that a bead or an antibody meets the cell's own
# outline rather than the circle the outline is inscribed in.
ssd_hex_radius <- function(r, theta) {
  r * cos(pi / 6) / cos((theta %% (pi / 3)) - pi / 6)
}

# The nucleus's grey: the cell's own, darkened in the ratio the artwork darkens its nucleus. The one
# exception is the cartoon cell itself, whose nucleus is not derived but measured: the PNG darkens it
# to 0.84 of the body rather than to the 0.72 the grey cells use, and a vector copy of that cartoon
# has to be the cartoon.
ssd_nucleus_colour <- function(fill) {
  if (identical(fill, SSD_CELL_FILL)) return(SSD_CELL_NUCLEUS)
  grDevices::rgb(t(SSD_NUCLEUS_KEEP * grDevices::col2rgb(fill)), maxColorValue = 255)
}

# A hepatocyte: the paper's cartoon cell, drawn as a vector in its zone's grey - a six-sided cell with
# a nucleus. The nucleus is dropped when the cell is too small to show one, or when it carries its
# zone's name in the middle, where a nucleus would print under the word.
# fill overrides the zone's grey, for a caller that draws every cell as one cartoon and tells the
# zones apart by their beads instead of by their shade. Figure 4F does; this schematic does not.
ssd_hepatocyte <- function(x, y, r, zone, nucleus = TRUE, fill = SSD_ZONE_GREYS[[zone]]) {
  angle <- seq(0, 2 * pi, length.out = 7L)[-7L]
  cell <- grid::polygonGrob(msp_x(x + r * cos(angle)), msp_y(y - r * sin(angle)),
    gp = grid::gpar(fill = fill, col = NA))
  if (!nucleus || r < SSD_NUCLEUS_MIN_PT) return(list(cell))
  list(cell, ssd_disc(x, y, SSD_NUCLEUS_SHARE * r, ssd_nucleus_colour(fill)))
}

# A cell in the tube: a hepatocyte of its zone's grey, with beads on its rim where it carries them.
# The beads face the magnet, so they sit on the arc that looks towards it.
ssd_cell <- function(x, y, r, zone, beads = 0L, nucleus = TRUE, fill = SSD_ZONE_GREYS[[zone]]) {
  parts <- ssd_hepatocyte(x, y, r, zone, nucleus, fill)
  if (beads > 0L) {
    angle <- seq(-45, 45, length.out = beads) * pi / 180
    parts <- c(parts, lapply(angle, function(a) ssd_disc(x + ssd_hex_radius(r, a) * cos(a),
      y - ssd_hex_radius(r, a) * sin(a), SSD_BEAD_PT, SSD_BEAD_COLOUR)))
  }
  parts
}

# The antibody and the bead it holds: a Y whose stem leaves the cell at its rim and whose two arms
# close on a bead. The bead is drawn first, so the arm tips lie over it and touch it.
ssd_antibody <- function(at) {
  theta <- -20 * pi / 180                       # the stem leaves the cell up and to the right
  along <- c(cos(theta), sin(theta))            # y runs down the page
  # The stem starts on the hepatocyte's own six-sided rim, not on the circle around it, so that it
  # touches the cell rather than floating half a point off its edge.
  base <- c(at[["cell_x"]], at[["cell_y"]]) + ssd_hex_radius(at[["cell_r"]], -theta) * along
  fork <- base + at[["stem"]] * along
  spread <- at[["spread"]] * pi / 180
  arm <- lapply(c(-spread, spread), function(turn)
    fork + at[["arm"]] * c(cos(theta + turn), sin(theta + turn)))
  bead <- base + at[["bead_at"]] * along
  list(grobs = list(ssd_disc(bead[1L], bead[2L], at[["bead_r"]], SSD_BEAD_COLOUR),
      msp_page_line(c(base[1L], fork[1L]), c(base[2L], fork[2L]), line = .5),
      msp_page_line(c(arm[[1L]][1L], fork[1L], arm[[2L]][1L]),
        c(arm[[1L]][2L], fork[2L], arm[[2L]][2L]), line = .5)),
    right = max(bead[1L] + at[["bead_r"]], arm[[1L]][1L], arm[[2L]][1L]),
    top = min(bead[2L] - at[["bead_r"]], arm[[1L]][2L], arm[[2L]][2L]),
    bottom = max(bead[2L] + at[["bead_r"]], arm[[1L]][2L], arm[[2L]][2L]))
}

# The tube: straight walls down to the shoulder, then a half-round bottom. Open at the top, as a tube is.
ssd_tube <- function(at) {
  radius <- (at[["tube_right"]] - at[["tube_left"]]) / 2
  centre <- at[["tube_left"]] + radius
  angle <- seq(pi, 0, length.out = 49L)
  msp_page_line(
    c(at[["tube_left"]], at[["tube_left"]], centre + radius * cos(angle), at[["tube_right"]],
      at[["tube_right"]]),
    c(at[["tube_top"]], at[["tube_shoulder"]], at[["tube_shoulder"]] + radius * sin(angle),
      at[["tube_shoulder"]], at[["tube_top"]]),
    line = .5)
}

# The magnet: a horseshoe whose opening faces the tube, with the two pole faces in the lighter grey.
# Drawn as one polygon, the outer arc out and the inner arc back, with a straight arm at each end.
ssd_magnet <- function(at) {
  cx <- at[["magnet_x"]]; cy <- at[["magnet_y"]]
  outer <- at[["magnet_outer"]]; inner <- at[["magnet_inner"]]; arm <- at[["magnet_arm"]]
  angle <- seq(pi / 2, -pi / 2, length.out = 49L)
  x <- c(cx - arm, cx + outer * cos(angle), cx - arm, cx - arm, cx + inner * cos(rev(angle)), cx - arm)
  y <- c(cy - outer, cy - outer * sin(angle), cy + outer, cy + inner, cy - inner * sin(rev(angle)),
    cy - inner)
  pole <- function(top) grid::rectGrob(msp_x(cx - arm), msp_y(top), grid::unit(arm - 1, "bigpts"),
    grid::unit(outer - inner, "bigpts"), just = c("left", "top"),
    gp = grid::gpar(fill = SSD_ZONE_GREYS[["PP"]], col = NA))
  list(grobs = list(grid::polygonGrob(msp_x(x), msp_y(y),
        gp = grid::gpar(fill = SSD_MAGNET_COLOUR, col = NA)),
      pole(cy - outer), pole(cy + inner)),
    left = cx - arm, right = cx + outer, top = cy - outer, bottom = cy + outer)
}

sorting_design_panel <- function(cohort) {
  at <- SSD_LAYOUT
  width <- SSD_PAGE_PT[["width"]]
  height <- SSD_PAGE_PT[["height"]]
  type <- SSD_TEXT_PT
  # Every arrow, as the straight run from the stage it leaves to the stage it enters. Three run down
  # the axis; the fourth and fifth are the fork out of the magnet, one to each fraction; the sixth
  # and seventh bring the two fractions back together on the readout.
  flow <- data.frame(
    from_stage = c(1L, 2L, 3L, 4L, 4L, 5L, 5L), to_stage = c(2L, 3L, 4L, 5L, 5L, 6L, 6L),
    x = unname(c(at$arrow1[["x"]], at$arrow2[["x"]], at$arrow3[["x"]], at$arrow4[["x"]],
      at$arrow4[["x"]], at$arrow5[["from_x"]], at$arrow6[["from_x"]])),
    y = unname(c(at$arrow1[["from"]], at$arrow2[["from"]], at$arrow3[["from"]],
      at$arrow4[["from"]], at$arrow4[["from"]], at$arrow5[["from"]], at$arrow6[["from"]])),
    xend = unname(c(at$arrow1[["x"]], at$arrow2[["x"]], at$arrow3[["x"]], at$arrow4[["left_x"]],
      at$arrow4[["right_x"]], at$arrow5[["to_x"]], at$arrow6[["to_x"]])),
    yend = unname(c(at$arrow1[["to"]], at$arrow2[["to"]], at$arrow3[["to"]], at$arrow4[["to"]],
      at$arrow4[["to"]], at$arrow5[["to"]], at$arrow6[["to"]])))
  flow$length <- sqrt((flow$xend - flow$x)^2 + (flow$yend - flow$y)^2)
  arrow <- function(i) msp_page_arrow(c(flow$x[i], flow$xend[i]), c(flow$y[i], flow$yend[i]),
    line = SSD_ARROW_PT, head = SSD_HEAD_PT, half = SSD_HALF_PT)

  # Stage 1: the liver, as the lobule slice every other figure draws it, with its zones named. The
  # slice writes its own labels in white; here the periportal one has to be black, so both are drawn
  # here instead.
  wedge <- at$wedge
  zone_label <- function(zone, share) ssd_centred_text(zone,
    wedge[["left"]] + share * wedge[["length"]], wedge[["top"]] + .53 * wedge[["width"]],
    SSD_ZONE_LABEL_PT, if (zone == "PC") "white" else "black")
  stage_liver <- list(
    msp_page_text("Wild-type liver", at$heading[["x"]], at$heading[["baseline"]], size = type, hjust = .5),
    msp_lobule_wedge(wedge[["left"]], wedge[["top"]], wedge[["length"]], wedge[["width"]],
      SSD_ZONE_GREYS, towards = "right", long_side = "top", labels = c(NA, NA)),
    zone_label("PC", .27), zone_label("PP", .75))

  # Stage 2: the isolation, three cartoon hepatocytes in the hepatocyte perturbation design's own cluster and at that design's own size.
  # It writes no words: three freshly isolated hepatocytes IS the isolation step, and the two lines
  # that used to stand beside the perfusion unit went with it on 28 December 2026.
  hepatocyte_path <- file.path("support/artwork/instruments", SSD_ISOLATION$file)
  isolation <- data.frame(x = at$isolation[["x"]] + SSD_ISOLATION$dx,
    y = at$isolation[["y"]] + SSD_ISOLATION$dy, width = SSD_ISOLATION$width,
    height = SSD_ISOLATION$height)

  # Stage 3: the labelling. One hepatocyte in the periportal grey, because E-cadherin is the
  # periportal marker, the antibody on its surface, and the magnetic bead the antibody holds.
  ab <- ssd_antibody(at$label_step)
  stage_label <- c(
    ssd_cell(at$label_step[["cell_x"]], at$label_step[["cell_y"]], at$label_step[["cell_r"]], "PP"),
    ab$grobs,
    list(msp_page_text("anti-E-cadherin", at$label_step[["text_x"]], at$label_step[["baseline1"]],
        size = type, hjust = 0)))

  # Stage 4: the magnet. Bead-bound periportal cells are held against the wall the magnet is at;
  # pericentral-enriched cells stay in suspension. One magnet step giving two fractions, not a split.
  sorting <- at$sorting
  magnet <- ssd_magnet(sorting)
  stage_sort <- c(list(ssd_tube(sorting)), magnet$grobs,
    unlist(lapply(seq_len(nrow(SSD_FREE_CELLS)), function(i)
      ssd_cell(SSD_FREE_CELLS$x[i], SSD_FREE_CELLS$y[i], SSD_CELL_PT, "PC")), recursive = FALSE),
    unlist(lapply(seq_len(nrow(SSD_BOUND_CELLS)), function(i)
      ssd_cell(SSD_BOUND_CELLS$x[i], SSD_BOUND_CELLS$y[i], SSD_CELL_PT, "PP",
        beads = SSD_BOUND_CELLS$beads[i])), recursive = FALSE))

  # Stage 5: the two fractions, in the zones' own greys, the periportal one still carrying its beads.
  fr <- at$fractions
  # Each fraction is one hepatocyte of its zone's grey with the zone's name across it, so it is drawn
  # without a nucleus - the name stands where the nucleus would. The periportal one keeps its six
  # beads, one on each vertex of the cell, because the beads are what the sort is: no bead ever goes
  # on the pericentral cell, and the assertions below refuse to draw one that does.
  fraction <- function(x, zone, beads) {
    parts <- c(ssd_hepatocyte(x, fr[["centre_y"]], fr[["radius"]], zone, nucleus = FALSE),
      list(ssd_centred_text(zone, x, fr[["centre_y"]], SSD_ZONE_LABEL_PT,
        if (zone == "PC") "white" else "black")))
    if (beads) {
      angle <- seq(0, 2 * pi, length.out = 7L)[-7L]
      parts <- c(parts, lapply(angle, function(a) ssd_disc(x + fr[["radius"]] * cos(a),
        fr[["centre_y"]] - fr[["radius"]] * sin(a), SSD_FRACTION_BEAD_PT, SSD_BEAD_COLOUR)))
    }
    parts
  }
  stage_fractions <- c(fraction(fr[["left"]], "PC", FALSE), fraction(fr[["right"]], "PP", TRUE))

  furniture <- c(stage_liver, stage_label, stage_sort, stage_fractions,
    lapply(seq_len(nrow(flow)), arrow),
    list(msp_page_text("Lipidomics", at$readout[["x"]], at$readout[["baseline"]], size = type, hjust = .5)))

  ## ---- what must still be true of the drawing --------------------------------

  # Every label, by the box its glyphs cover. One row per label, in the order they are drawn.
  #
  # FOUR OF THE SEVEN STRINGS THIS PANEL CARRIED WERE CUT ON 27 DECEMBER 2026, when James asked for
  # less text, on the rule that a word earns its place only if the drawing cannot say it.
  #   "Magnetic sorting" - a horseshoe magnet holding bead-bound cells against a tube wall IS
  #       magnetic sorting; the step keeps its picture and loses its caption.
  #   "magnetic bead"    - the bead is drawn, black, in the antibody's jaws, and the magnet in the
  #       next step says what it is for.
  #   "1\u02da" of "1\u02da hepatocyte" - primary against immortalised is a Methods distinction, not
  #       something a column of six pictures is making.
  # TWO MORE WENT ON 28 DECEMBER 2026 with the perfusion unit they stood beside: "Hepatocyte" and
  # "isolation". Three freshly isolated cells say the step, as they do in the hepatocyte perturbation design. THIS IS THE ONE
  # CUT THE DRAWING DOES NOT FULLY REPLACE - three cells alone do not say where they came from - so
  # FIGURE 6'S LEGEND HAS TO NAME THE ISOLATION STEP. Three strings are left: the tissue, the antigen
  # the sort is run on, and the readout, plus the two zone names written on the fractions.
  labels <- data.frame(
    label = c("Wild-type liver", "anti-E-cadherin", "Lipidomics"),
    x = c(at$heading[["x"]], at$label_step[["text_x"]], at$readout[["x"]]),
    baseline = unname(c(at$heading[["baseline"]], at$label_step[["baseline1"]],
      at$readout[["baseline"]])),
    hjust = c(.5, 0, .5), stringsAsFactors = FALSE)
  labels$width <- vapply(labels$label, msp_width_pt, numeric(1L), size = type)
  labels$left <- labels$x - labels$hjust * labels$width
  labels$right <- labels$left + labels$width
  labels$top <- labels$baseline - SSD_CAP * type
  labels$bottom <- labels$baseline + SSD_DESCENDER * type

  # Every circle drawn inside the tube - each cell and each bead on it - and the tube's inside, which
  # all of them have to stay within. The beads are placed exactly as ssd_cell() places them, so a
  # change to that function is caught here rather than printed through the wall.
  tube_r <- (sorting[["tube_right"]] - sorting[["tube_left"]]) / 2
  tube_cx <- sorting[["tube_left"]] + tube_r
  bead_angle <- seq(-45, 45, length.out = 3L) * pi / 180
  in_tube <- rbind(
    data.frame(x = SSD_FREE_CELLS$x, y = SSD_FREE_CELLS$y, r = SSD_CELL_PT),
    data.frame(x = SSD_BOUND_CELLS$x, y = SSD_BOUND_CELLS$y, r = SSD_CELL_PT),
    data.frame(x = rep(SSD_BOUND_CELLS$x, each = 3L) + SSD_CELL_PT * cos(bead_angle),
      y = rep(SSD_BOUND_CELLS$y, each = 3L) - SSD_CELL_PT * sin(bead_angle), r = SSD_BEAD_PT))
  below <- in_tube$y > sorting[["tube_shoulder"]]
  reach <- ifelse(below, sqrt((in_tube$x - tube_cx)^2 + (in_tube$y - sorting[["tube_shoulder"]])^2),
    abs(in_tube$x - tube_cx))
  # The cells themselves must also stand clear of each other, so that none reads as a blob.
  cells <- rbind(SSD_FREE_CELLS[c("x", "y")], SSD_BOUND_CELLS[c("x", "y")])
  pairs <- utils::combn(nrow(cells), 2L)
  apart <- sqrt((cells$x[pairs[1L, ]] - cells$x[pairs[2L, ]])^2 +
    (cells$y[pairs[1L, ]] - cells$y[pairs[2L, ]])^2) >= 2 * SSD_CELL_PT

  # The six stages, by the ink each covers, and the seven arrows between them.
  stage_top <- c(labels$top[1L], min(isolation$y),
    min(labels$top[2L], ab$top, at$label_step[["cell_y"]] - at$label_step[["cell_r"]]),
    min(sorting[["tube_top"]], magnet$top),
    fr[["centre_y"]] - fr[["radius"]] - SSD_FRACTION_BEAD_PT, labels$top[3L])
  stage_bottom <- c(wedge[["top"]] + wedge[["width"]],
    max(isolation$y + isolation$height),
    max(labels$bottom[2L], ab$bottom, at$label_step[["cell_y"]] + at$label_step[["cell_r"]]),
    max(sorting[["tube_shoulder"]] + tube_r, magnet$bottom),
    fr[["centre_y"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT, labels$bottom[3L])

  stopifnot(
    "Figure 5I is no longer a column" = height > width,
    "A label of Figure 5I runs past its page" =
      all(labels$left >= 3) && all(labels$right <= width - 3) &&
      all(labels$top >= 0) && all(labels$bottom <= height),
    "The lobule slice of Figure 5I runs off its page" =
      wedge[["left"]] >= 5 && wedge[["left"]] + wedge[["length"]] <= width - 5,
    "The isolation stage of Figure 5I runs past its page" =
      min(isolation$x) >= 3 && max(isolation$x + isolation$width) <= width - 3,
    # The isolation stage IS the hepatocyte perturbation design's cluster, not a cluster of this panel's own: three copies of
    # one tracked illustration, at that design's size and that design's relative offsets, read from FIG3D_PICTURES in
    # scripts/reports/hepatocyte_perturbation_design_schematic.R. Change that design's cluster and this has to be changed
    # with it, which is the point of asserting the numbers rather than trusting the comment.
    "The isolation stage of Figure 5I is not the cluster the hepatocyte perturbation design draws" =
      file.exists(hepatocyte_path) && nrow(isolation) == 3L &&
      identical(SSD_ISOLATION$file, "fig3d_hepatocyte.png") &&
      max(abs(c(SSD_ISOLATION$width, SSD_ISOLATION$height) - c(12.035, 11.796))) < 1e-9 &&
      max(abs(SSD_ISOLATION$dx - (c(101.709, 109.185, 114.905) - 101.709))) < 1e-9 &&
      max(abs(SSD_ISOLATION$dy - (c(269.159, 274.728, 268.833) - 268.833))) < 1e-9,
    # The cluster overlaps, as that design's does - three cells side by side would be a row, not a handful.
    "The three hepatocytes of Figure 5I no longer overlap as the hepatocyte perturbation design's do" =
      all(diff(isolation$x) < SSD_ISOLATION$width),
    # It stands on the column's axis, because no words stand beside it any more.
    "The isolation stage of Figure 5I is no longer centred on the column's axis" =
      abs(mean(range(c(isolation$x, isolation$x + isolation$width))) - SSD_AXIS_PT) < 1e-9,
    "The stages of Figure 5I are no longer in order down the page" =
      all(stage_top < stage_bottom) &&
      all(stage_bottom[-length(stage_bottom)] < stage_top[-1L]),
    "Figure 5I does not join every pair of stages by an arrow" =
      setequal(paste(flow$from_stage, flow$to_stage),
        paste(seq_len(length(stage_top) - 1L), seq_len(length(stage_top) - 1L) + 1L)),
    "An arrow of Figure 5I does not run down the page from one stage into the next" =
      all(flow$yend > flow$y) && all(flow$to_stage == flow$from_stage + 1L) &&
      all(flow$y > stage_bottom[flow$from_stage]) && all(flow$yend < stage_top[flow$to_stage]),
    "Figure 5I no longer draws seven arrows" = nrow(flow) == 7L,
    # James asked on 27 December 2026 for the three arrows on the column's axis to be "a bit longer".
    # They were 4.5, 4.8 and 5.5 pt. Holding them at 7 pt keeps that, and makes a future tightening of
    # a stage fail here instead of quietly eating the arrows again.
    "A short arrow of the spatial sorting schematic has been shortened again" =
      all(flow$length[flow$from_stage %in% 1:3] >= 7),
    # The shaft is the paper's one connector-arrow weight, not a weight of this panel's own.
    "The spatial sorting schematic does not draw its arrows at the paper's one connector thickness" = SSD_ARROW_PT == .4,
    # The anti-E-cadherin words sit BELOW the centre of the cell they name, which is what James asked
    # for, and clear of the arrow that leaves the stage. The cell itself must not have moved with them.
    "The anti-E-cadherin label of the spatial sorting schematic is no longer below the cell it names" =
      at$label_step[["baseline1"]] - .5 * SSD_CAP * type > at$label_step[["cell_y"]] &&
      identical(unname(at$label_step[c("cell_x", "cell_y", "cell_r", "bead_at", "bead_r")]),
        c(15, 77, 5.5, 8.95, 2.6)),
    "The anti-E-cadherin label of Figure 5I runs into the arrow below it" =
      labels$bottom[2L] < at$arrow3[["from"]],
    "The fork out of the magnet does not send one arm to each fraction" = {
      fork <- flow[flow$from_stage == 4L, ]
      nrow(fork) == 2L && min(fork$xend) < fr[["left"]] + fr[["radius"]] &&
        min(fork$xend) > fr[["left"]] - fr[["radius"]] &&
        max(fork$xend) < fr[["right"]] + fr[["radius"]] &&
        max(fork$xend) > fr[["right"]] - fr[["radius"]]
    },
    # The readout is reached by one arrow from under each fraction, not by one from the pair. Each
    # has to leave from under its own disc, clear of the beads on it, converge towards the column's
    # axis without crossing the other, and be no shorter than an arm of the fork above it.
    "The readout of Figure 5I is not reached from under each fraction" = {
      join <- flow[flow$from_stage == 5L, ]
      fork <- flow[flow$from_stage == 4L, ]
      nrow(join) == 2L &&
        setequal(join$x, c(fr[["left"]], fr[["right"]])) &&
        all(join$y >= fr[["centre_y"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT + 2) &&
        min(join$xend) > min(join$x) && max(join$xend) < max(join$x) &&
        min(join$xend) < at$readout[["x"]] && max(join$xend) > at$readout[["x"]] &&
        all(join$length >= max(fork$length))
    },
    "Figure 5I runs off the foot of its page" = stage_bottom[length(stage_bottom)] <= height,
    "The magnet of Figure 5I does not stand clear of the tube, at its wall" =
      magnet$left > sorting[["tube_right"]] && magnet$right <= width - 3 &&
      magnet$left - sorting[["tube_right"]] < 6,
    "A cell or a bead of Figure 5I is not inside its tube" =
      all(reach + in_tube$r <= tube_r + 1e-9) &&
      all(in_tube$y - in_tube$r >= sorting[["tube_top"]]),
    "Two cells of Figure 5I run into each other" = all(apart),
    "The bead-bound cells of Figure 5I are not the ones at the magnet's wall" =
      min(SSD_BOUND_CELLS$x) > max(SSD_FREE_CELLS$x),
    "Figure 5I puts beads on a pericentral cell" = !"beads" %in% names(SSD_FREE_CELLS),
    "Figure 5I no longer holds the periportal fraction on the beads" =
      all(SSD_BOUND_CELLS$beads > 0L),
    "The two fractions of Figure 5I overlap" =
      fr[["right"]] - fr[["left"]] > 2 * (fr[["radius"]] + SSD_FRACTION_BEAD_PT),
    "A fraction of Figure 5I runs off its page" =
      fr[["left"]] - fr[["radius"]] - SSD_FRACTION_BEAD_PT >= 3 &&
      fr[["right"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT <= width - 3,
    # No count reaches the page, and since the "1\u02da" went on 27 December 2026 no digit of any
    # kind does. A bead count, a cell count or an n fails here.
    "Figure 5I prints a number" = !any(grepl("[0-9]", labels$label)),
    # The cuts of 27 and 28 December 2026 are held: three labels, each on one line, and the two zone
    # names written on the fraction cells. A fourth label is a step backwards and fails here.
    "Figure 5I has grown words again" = nrow(labels) == 3L,
    "Figure 5I no longer names E-cadherin as the sort antigen" =
      any(grepl("E-cadherin", labels$label, fixed = TRUE)),
    # EVERY CELL IS THE SAME CARTOON. The two fractions, the labelled cell and the cells in the tube
    # are all drawn by the same hepatocyte, so none of them can quietly go back to being a disc, and
    # the shape stays the one measured off the artwork (2r wide by 1.732r tall).
    "A cell of Figure 5I is no longer drawn as the paper's hepatocyte cartoon" =
      length(ssd_hepatocyte(0, 0, 1, "PP", nucleus = FALSE)[[1L]]$x) == 6L &&
      abs(ssd_hex_radius(1, 0) - 1) < 1e-9 &&
      abs(ssd_hex_radius(1, pi / 6) - cos(pi / 6)) < 1e-9 &&
      abs(ssd_hex_radius(1, -pi / 3) - 1) < 1e-9,
    "The hepatocyte of Figure 5I no longer takes the artwork's nucleus" =
      abs(SSD_NUCLEUS_SHARE - .32) < 1e-9 && abs(SSD_NUCLEUS_KEEP - .72) < 1e-9,
    # The nucleus never prints under a zone name: the fractions are the only labelled cells and they
    # are drawn without one, so a change that starts drawing it there fails here.
    "Figure 5I prints a nucleus under a zone name" =
      length(ssd_hepatocyte(0, 0, fr[["radius"]], "PC", nucleus = FALSE)) == 1L)

  # The three hepatocytes go on last of the pictures, after the vector furniture, as the perfusion
  # unit did: a raster placed over the page rather than inside the grob list.
  page <- Reduce(`+`, lapply(seq_len(nrow(isolation)), function(i)
    msp_picture_pt(hepatocyte_path, isolation$x[i], isolation$y[i], isolation$width[i],
      isolation$height[i])), msp_page(width, height, furniture))
  ink <- c(left = min(labels$left, wedge[["left"]], isolation$x,
      at$label_step[["cell_x"]] - at$label_step[["cell_r"]],
      fr[["left"]] - fr[["radius"]] - SSD_FRACTION_BEAD_PT),
    right = max(labels$right, wedge[["left"]] + wedge[["length"]],
      isolation$x + isolation$width, magnet$right,
      fr[["right"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT),
    top = min(stage_top), bottom = max(stage_bottom))
  c(msp_panel(page, list(cohort = cohort), msp_page_mm(width), msp_page_mm(height),
    bg = "transparent"), list(ink = ink))
}

ssd_run <- function(args = commandArgs(TRUE)) {
  # THIS CARTOON NO LONGER BELONGS TO FIGURE 6. On 28 December 2026 James asked for its key elements to
  # be folded into Figure 4F, which becomes a dual MALDI-MSI and spatial-sorting cartoon, and for the
  # panel to be dropped from Figure 5: "fig 5: can you pls fold key aspects of the fig6I cartoon into
  # 5E ... and then drop 6I, of course". Figure 5's bottom row is now G, H and I, and Figure 5I is the
  # N-acyl chain panel that was 6J.
  # The default output directory is therefore GONE rather than changed. It used to be
  # results/figure_panels/Figure6, where a run of this script would now overwrite the chain panel with
  # a cartoon. Where the merged artwork is published is Figure 4's business and is not decided here, so
  # this asks for the directory instead of guessing one.
  if (!length(args) || length(args) > 1L || !startsWith(args, "--output="))
    stop("Usage: spatial_sorting_design_schematic.R --output=DIRECTORY\n",
      "  This panel left Figure 5 on 28 December 2026 and has no default output; see Figure 4F.",
      call. = FALSE)
  output <- sub("^--output=", "", args)
  stopifnot("This schematic must not be written into Figure 5: 5I is the N-acyl chain panel now" =
    !grepl("figure_panels/Figure5/?$", output))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  cohort <- sorting_design_cohort()
  panel <- sorting_design_panel(cohort)
  manuscript_panel_graphics(panel$plot, file.path(output, "SpatialSortingDesign"), panel$width, panel$height, panel$bg)
  message(sprintf("SpatialSortingDesign  %g x %g pt; %d mice, %d per gonadal sex, %d fractions each (%s)",
    SSD_PAGE_PT[["width"]], SSD_PAGE_PT[["height"]], cohort$mice, cohort$per_sex,
    cohort$fractions_per_mouse, cohort$zones))
  cat(sprintf("SpatialSortingDesign drawn ink: x %.2f to %.2f, y %.2f to %.2f of a %g x %g pt page\n",
    panel$ink[["left"]], panel$ink[["right"]], panel$ink[["top"]], panel$ink[["bottom"]],
    SSD_PAGE_PT[["width"]], SSD_PAGE_PT[["height"]]))
  invisible(panel)
}

if (sys.nframe() == 0L) ssd_run()
