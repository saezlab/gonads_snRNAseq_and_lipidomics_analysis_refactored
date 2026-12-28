# Figure 5E: SPATIAL LIPIDOMICS - one cartoon for both spatial assays, drawn from the repository.
#
#   Rscript scripts/reports/figure_5e_design_schematic.R                 # to results/figure_panels/Figure5/
#   Rscript scripts/reports/figure_5e_design_schematic.R --output=DIR    # to a scratch directory
#
# WHAT THIS PANEL BECAME, 28 DECEMBER 2026. James: "fig 5: can you pls fold key aspects of the fig6I
# cartoon into 5E (which should become a dual maldi-msi + spatial sorting cartoon... perhaps you can
# write SPATIAL LIPIDOMICS above it to capture both methods)", "and then drop 6I, of course". So the
# panel is now TWO chains, one per assay, each read left to right, stacked:
#
#   top row     MALDI-MS imaging: the Experiment 4 slide of six cores -> the MALDI source -> the FISH
#               imager -> the two zone read-outs, PC lipids and PP lipids. This is the whole of what
#               the panel used to be, re-laid landscape at the new page size.
#   bottom row  spatial sorting: primary hepatocytes -> a tube on a magnet, E-cadherin beads holding
#               the periportal cells at its wall -> the two fractions -> Lipidomics and RNA-seq.
#               This is Figure 6I's cartoon, which ceased to exist that day. Its drawing code and its
#               constants are still in scripts/reports/spatial_sorting_design_schematic.R and are
#               sourced here, so the two can never draw different cells, beads, tubes or magnets.
#
# THE TWO ROWS WERE JOINED THE SAME EVENING, and that is what the panel now says. James: "put a
# single arrow going from PC+PP to Lipidomics and RNAseq, then another single arrow going from them
# to PC lipids and PP lipids above... move that top row to the right a little bit so the arrow going
# up is straight vertical". So PC lipids and PP lipids are the read-outs of BOTH assays: the sorting
# chain ends on Lipidomics and RNA-seq, and a riser carries those straight up to the two lipid
# read-outs that the MALDI chain already ends on. The MALDI row moved right by FIG5E_MALDI_DX so
# that the two read-out columns share one x and the riser is vertical.
#
# THE FORK OUT OF THE FRACTIONS IS ONE ARROW NOW, and the note that defended two is withdrawn rather
# than contradicted. It read "that fork is the result of the experiment and one arrow would read as
# a split". It would not: both fractions go to both read-outs, which is what the sorted cohort did,
# and two arrows each ending on one word say the opposite of that.
#
# ONE CARTOON THROUGHOUT THE BOTTOM ROW. James: "use the same hepatocyte cartoon throughout the
# bottom row instead of the grey and black hexagons... the green dots are the distinguishing feature
# between PC and PP". Until then the row said pericentral and periportal by SHADE - grey25 against
# grey62, the paper-wide "pericentral dark, periportal light" convention - and asserted that ordering
# by measured luminance. Every cell of the row is now drawn in the colours of the cartoon the
# isolation stage places (SSD_CELL_FILL and SSD_CELL_NUCLEUS, measured from the PNG), and only the
# beads say which cells the magnet held. That is truer to the experiment, because only the
# periportal cells carry beads. IT ALSO MEANS THE LEGEND MUST SAY SO: every other panel of the paper
# still uses dark against light for the two zones, so a reader who is not told will take the two
# fraction cartoons for the two zones by shade and find them identical. The luminance assertion is
# replaced below by one that the beads read on the cartoon and one that the cartoon is the PNG's.
#
# The heading over the panel is SPATIAL LIPIDOMICS, which replaces MALDI-MS IMAGING on the Figure 5
# connector page: one cartoon covers both assays, so the heading must stop naming only one. It is not
# drawn here - it is a connector, not a panel, and figure_connectors.R sets it with XENIUM.
#
# REDRAWN, NOT RESCALED. The page was 143 x 52 pt, a window on to FCGL_Fig4.ai's own coordinates. It
# is 156 x 74 pt now, and every coordinate below is a fresh page point, x right and y down from the
# top left corner, because a panel that changes shape is redrawn at the new size. The height comes
# from squaring Figure 5F to 175 x 175 (answer 18, +29 pt). The width comes from Figure 5D moving
# 20 pt right and the Xenium box loosening to a 6 pt pad (answer 17), together with this panel taking
# the left column's own left edge, which Figures 5F and 5G already sit on and which it did not.
# Hard-coded coordinates are correct here, not a smell.
#
# WHAT WAS CUT, AND WHY. 74 pt of height for two chains is about 35 pt a chain, so the sorting column
# lost the stages that said something the merged panel says elsewhere or need not say at all:
#   the wild-type liver wedge and the words "Wild-type liver" - James, answer 23: the row is removed,
#       and the chain opens on the hepatocytes, labelled "1<degree> hepatocytes".
#   the separate labelling stage - one cell, an antibody and a bead stood alone before the tube. The
#       antibody and its bead are now ON a cell inside the tube, where the magnet holds it, so the
#       step is still drawn and still says that only the periportal cells carry beads; it is one
#       stage rather than two.
#   the fork out of the fractions - two arrows until the evening of 28 December 2026, one since;
#       see "THE FORK OUT OF THE FRACTIONS IS ONE ARROW NOW" above.
# Four strings are left in the bottom row and four in the top. The isolation step is named in the
# LEGEND, as it had to be when the perfusion unit went: three freshly isolated cells do not say where
# they came from.
#
# THE BEADS ARE FLUORO GREEN (James, answer 21: "a fluoro green for the E-cadherin beads, chosen to
# read clearly on the zone greys"). SSD_BEAD_COLOUR carried the beads AND the magnet's body before;
# they are separate constants now, the magnet keeping the near-black it had. The green is asserted
# below to carry more than twice the relative luminance of either zone grey, which is what "reads on
# them" has to mean in print.
#
# THE READ-OUTS ARE WORDS, NOT INSTRUMENT PICTURES. Answer 22 settles that an instrument picture is a
# vector cartoon in the schematic's own idiom; this page has 35 pt of height a row and no room for
# two more machines beside the two the MALDI chain already needs, so Lipidomics and RNA-seq are set
# as words, exactly as the sorting cartoon set "Lipidomics". The two pictures of the MALDI chain are
# the artwork's own rasters, as they have been since 25 December 2026: they are drawings of
# particular machines that no script or data here can produce, they are tracked, and the panel is
# incomplete without them - Figure 4I lost its spectrometers the night they were left to Illustrator.
#
# WHAT THE DATA DECIDE, on every run:
#   the six cores      Experiment 4 of the MALDI-MSI upload, one tissue-microarray core per mouse,
#                      three mice per sex, read from data/maldi_msi/expt4/samples.csv and coloured by
#                      sex, so the drawing cannot show a section the delivery does not have.
#   PP and PC          the two FISH zones every ion is summarised over, read from that experiment's
#                      core_zone_means.csv rather than typed.
#   the two fractions  the sorted-hepatocyte lipidomics sample sheet: ten mice, balanced between the
#                      gonadal sexes, two fractions each.
# NO NUMBER IS PRINTED on the page - no core count, no bead count, no n; the n of either assay
# belongs in the legend, and a digit in any label fails below. Both rosters are asserted all the same.
#
# TYPE. Every label is 7 pt, the paper's floor (MSP_TEXT_PT is c(7, 9)), so nothing here may shrink.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_page, msp_page_text, msp_page_arrow, msp_width_pt
source("scripts/reports/saved_panels_networks.R")     # msp_picture_pt
# FEMALE and MALE, the paper's two sex colours.
source("scripts/reports/pnpla3_and_lipid_treatment_design_schematics.R")
# The cells, beads, antibody, tube and magnet of the retired Figure 6I, and its cohort check. That
# file guards its run behind sys.nframe() and does not setwd(), so it can be sourced here.
source("scripts/reports/spatial_sorting_design_schematic.R")

# The page hugs the drawing, as every design schematic in this paper does: the ink runs x 1.80 to
# 154.07 and y 3.55 to 72.50, measured with gs -sDEVICE=bbox on the rendered page.
FIG5E_PAGE <- c(width = 156, height = 94)
# How far the sorting row stands below where it stood in the 74 pt page. The height came from Figure
# 5F moving down its share of the F-G gap and from the panel taking the white above it, which James
# asked for on 28 December 2026 ("5f: move the letter F down a bit to give E more space"); the whole
# of it is spent on the gap between the two rows, where the riser arrow now runs. Nothing in either
# row is scaled: the sorting row's own geometry is the geometry it had, moved down as one piece.
FIG5E_SORTING_DY <- 22
# How far the MALDI row stands right of where it stood. James: "move that top row to the right a
# little bit so the arrow going up is straight vertical". The riser leaves the sorting read-outs at
# x 121 and has to end on the lipid read-outs above them, which were set at x 112; 9 pt is the
# difference and the whole row moves by it, so the chain keeps its own spacing.
FIG5E_MALDI_DX <- 9
FIG5E_TEXT_PT <- 7              # every label in the panel; the paper's floor
FIG5E_RULE_PT <- .4             # slide rule and outline, and the MALDI chain's arrows
FIG5E_HEAD_PT <- 3.99           # arrowhead side, from the head corners in FCGL_Fig4.ai
FIG5E_CAP <- .716               # Arial capital height, as a share of the type size
FIG5E_DESCENDER <- .212

# The slide, laid on its side: the frosted label band at the left, the clear body to its right. The
# proportions are the artwork's own - a 12.642 x 34.547 pt slide whose frosted band is 9.646 of the
# 34.547, that is 27.9% of the length - at the length this page gives it.
FIG5E_SLIDE <- c(left = 2 + FIG5E_MALDI_DX, top = 2, length = 42, thickness = 14)
FIG5E_FROST_SHARE <- 9.646 / 34.547
FIG5E_SLIDE_EDGE <- "#808c9b"
FIG5E_SLIDE_FROST <- "#b0bac8"
FIG5E_SLIDE_BODY <- "#d0d6df"
# Three cores across and two down, female above male, which is the order Figure 5H and 5I read in
# since their landscape rebuild. The artwork set them two across and three down with the male column
# on the left; the grid turns with the slide and the order follows the rest of the figure.
FIG5E_CORE_X <- c(21, 29, 37) + FIG5E_MALDI_DX
FIG5E_CORE_Y <- c(female = 6.3, male = 11.7)
FIG5E_CORE_R <- 1.9

# The MALDI chain: three arrows on one baseline, the two machines between them, and the read-outs.
FIG5E_ARROWS <- data.frame(x = c(47, 72, 99.5) + FIG5E_MALDI_DX,
  xend = c(57, 82, 109.5) + FIG5E_MALDI_DX, y = 9, yend = 9)
FIG5E_STEPS <- data.frame(label = c("lipids", "RNA"), x = c(64.37, 90.82) + FIG5E_MALDI_DX,
  baseline = 24, stringsAsFactors = FALSE)
# PC lipids and PP lipids are the read-outs of BOTH chains since 28 December 2026: the sorting row
# below ends on Lipidomics and RNA-seq, and a riser carries those up to these two words, which is
# what makes the panel one experiment in two parts rather than two stacked cartoons. The x is the
# sorting row's own read-out x, so that the riser is vertical.
FIG5E_READOUT_X <- 121
FIG5E_READOUT_Y <- c(7, 15)

# The two machines, each under the word that names it. The aspect ratio of each is the file's own and
# is asserted; only the size on this page is chosen. The MALDI source is tracked for this panel; the
# imager is the slide scanner Figure 5B's heading row already uses, the same drawing to the byte, so
# it is used from there rather than copied into a second place.
FIG5E_PICTURES <- data.frame(
  step = c("lipids", "RNA"),
  file = c("data/artwork/instruments/fig4g_maldi_source.png",
    "data/RNA_FISH/gdx_csb177/artwork/slide_scanner.png"),
  x = c(60, 84.5) + FIG5E_MALDI_DX, y = c(1.5, 2.5), width = c(8.74, 12.64),
  height = c(15.5, 13.5), stringsAsFactors = FALSE)

# The sorting chain. Each stage has its own band so that a change to one does not push another off
# the page, and the bands are checked against the page and against each other below.
FIG5E_SORTING <- list(
  # The isolation: Figure 4D's cluster of three cartoon hepatocytes, at 4D's own size and offsets.
  isolation = c(x = 3, y = 38 + FIG5E_SORTING_DY),
  label_hepatocytes = c(x = 2, baseline = 69 + FIG5E_SORTING_DY),
  arrow1 = c(x = 31, y = 47 + FIG5E_SORTING_DY, xend = 41, yend = 47 + FIG5E_SORTING_DY),
  # The magnet step: the tube, the cells in it, the antibody on one bead-bound cell, and the magnet
  # at the tube's right-hand wall. It writes one word, the antigen the sort is run on.
  tube = c(tube_left = 46, tube_right = 66, tube_top = 37 + FIG5E_SORTING_DY,
    tube_shoulder = 51.5 + FIG5E_SORTING_DY),
  magnet = c(magnet_x = 71.5, magnet_y = 50 + FIG5E_SORTING_DY, magnet_outer = 7,
    magnet_inner = 4, magnet_arm = 2.6),
  label_antigen = c(x = 70, baseline = 69 + FIG5E_SORTING_DY),
  arrow2 = c(x = 81, y = 50 + FIG5E_SORTING_DY, xend = 91, yend = 50 + FIG5E_SORTING_DY),
  # The two fractions, stacked because this page is wide and shallow: pericentral above, periportal
  # below, the periportal one still carrying its beads.
  fractions = c(x = 99.5, pc_y = 43.5 + FIG5E_SORTING_DY, pp_y = 58.5 + FIG5E_SORTING_DY,
    radius = 5.5),
  # ONE ARROW, from the two fractions to the two read-outs (James, 28 December 2026: "put a single
  # arrow going from PC+PP to Lipidomics and RNAseq"). It was two, one leaving each fraction, and
  # the note that defended the fork - "that fork is the result of the experiment and one arrow would
  # read as a split" - is withdrawn with it: BOTH fractions go to BOTH read-outs, which is what the
  # sorted cohort actually did, and two arrows that each end on one word say the opposite. It leaves
  # on the line midway between the fractions and ends midway between the two words.
  arrow3 = c(x = 107, y = 51 + FIG5E_SORTING_DY, xend = 118, yend = 51 + FIG5E_SORTING_DY),
  readout = c(x = 121, baseline1 = 49.5 + FIG5E_SORTING_DY, baseline2 = 58.5 + FIG5E_SORTING_DY))
FIG5E_READOUTS <- c("Lipidomics", "RNA-seq")
# THE RISER, the second of the two single arrows James asked for: "then another single arrow going
# from them to PC lipids and PP lipids above". It runs straight up the page from above Lipidomics to
# below PP lipids, which is why the MALDI row moved right by FIG5E_MALDI_DX. Its x is inside both
# read-out blocks, and the two ends are asserted below to clear the type at either end.
FIG5E_RISER <- c(x = 126.5, y = 49.5 + FIG5E_SORTING_DY - FIG5E_CAP * FIG5E_TEXT_PT - 2.5,
  yend = 15 + FIG5E_DESCENDER * FIG5E_TEXT_PT + 2.5)
FIG5E_TUBE_CELL_R <- 2.3
# Where the cells stand inside the tube. The bead-bound ones are held against the wall the magnet is
# at, which is the right-hand one; the unbound ones stay in suspension away from it.
FIG5E_BOUND_CELLS <- data.frame(x = c(60.6, 60.6, 59.6),
  y = c(41.5, 46.5, 51.5) + FIG5E_SORTING_DY, beads = 3L)
FIG5E_FREE_CELLS <- data.frame(x = c(50.3, 49, 51), y = c(41.2, 46.2, 51.2) + FIG5E_SORTING_DY)
# The antibody that holds a bead, drawn on the uppermost bead-bound cell. Its stem, arms and bead are
# the retired Figure 6I's, at the size this cell takes.
FIG5E_ANTIBODY <- c(cell_x = 60.6, cell_y = 41.5 + FIG5E_SORTING_DY, cell_r = FIG5E_TUBE_CELL_R,
  stem = 2.4, arm = 1.8, spread = 40, bead_at = 4.3, bead_r = 1.3)

## ---- the cohorts, and what must still be true of them -----------------------

# Experiment 4 of the MALDI-MSI upload: one tissue-microarray core per mouse, three mice per sex, all
# on one slide, each core measured for lipids by MALDI and then for Cyp2e1 and Cyp2f2 by RNA FISH on
# the same section. The zone names are taken from the derived means rather than typed, so a renamed
# zone fails here instead of being drawn as the wrong read-out.
fig5e_sections <- function(samples = "data/maldi_msi/expt4/samples.csv",
                           means = "data/maldi_msi/expt4/core_zone_means.csv") {
  d <- utils::read.csv(samples, colClasses = "character")
  msp_require(d, c("core", "sex", "mouse_note"), "core")
  z <- utils::read.csv(means, colClasses = "character")
  sexes <- c(Male = "male", Female = "female")
  stopifnot(
    "The Experiment 4 zone means still carry the columns Figure 5E reads" =
      all(c("zone_method", "core", "zone") %in% names(z)),
    "Figure 5E is drawn for the six Experiment 4 cores" =
      nrow(d) == 6L && !anyDuplicated(d$core),
    "Figure 5E is drawn for three mice of each sex" =
      identical(as.integer(table(factor(d$sex, names(sexes)))), c(3L, 3L)),
    "Figure 5E's cores are one per mouse" =
      all(grepl("one tissue-microarray core per mouse", d$mouse_note, fixed = TRUE)),
    "Figure 5E's cores are the cores the zone means were derived for" =
      setequal(z$core, d$core),
    "Figure 5E's read-outs are the two FISH zones of Experiment 4" =
      setequal(z$zone[z$zone_method == "fish_zone"], c("periportal", "pericentral")))
  sections <- data.frame(core = d$core, sex = unname(sexes[d$sex]), stringsAsFactors = FALSE)
  sections$colour <- c(female = FEMALE, male = MALE)[sections$sex]
  sections
}

## ---- the drawing ------------------------------------------------------------

# Relative luminance as WCAG defines it, so that "reads on the zone greys" is a measurement.
fig5e_luminance <- function(colour) {
  channel <- grDevices::col2rgb(colour)[, 1L] / 255
  linear <- ifelse(channel <= .03928, channel / 12.92, ((channel + .055) / 1.055)^2.4)
  sum(c(.2126, .7152, .0722) * linear)
}

fig5e_panel <- function(sections, cohort) {
  width <- FIG5E_PAGE[["width"]]
  height <- FIG5E_PAGE[["height"]]
  type <- FIG5E_TEXT_PT
  cap <- FIG5E_CAP * type
  at <- FIG5E_SORTING

  ## top row: the MALDI-MS imaging chain ---------------------------------------
  slide <- FIG5E_SLIDE
  slide_right <- slide[["left"]] + slide[["length"]]
  slide_bottom <- slide[["top"]] + slide[["thickness"]]
  frost <- slide[["left"]] + FIG5E_FROST_SHARE * slide[["length"]]
  band <- function(left, right, fill) grid::rectGrob(msp_x(left), msp_y(slide[["top"]]),
    grid::unit(right - left, "bigpts"), grid::unit(slide[["thickness"]], "bigpts"),
    just = c("left", "top"), gp = grid::gpar(fill = fill, col = NA))
  # One dot per core, along each sex's own row in roster order.
  dots <- do.call(rbind, lapply(names(FIG5E_CORE_Y), function(sex) {
    rows <- sections[sections$sex == sex, ]
    stopifnot("A Figure 5E row has more cores than the slide has places" =
      nrow(rows) == length(FIG5E_CORE_X))
    data.frame(core = rows$core, sex = sex, colour = rows$colour,
      x = FIG5E_CORE_X, y = unname(FIG5E_CORE_Y[[sex]]), stringsAsFactors = FALSE)
  }))
  readout <- c("PC lipids", "PP lipids")
  maldi <- c(
    list(band(slide[["left"]], frost, FIG5E_SLIDE_FROST), band(frost, slide_right, FIG5E_SLIDE_BODY),
      msp_page_line(c(frost, frost), c(slide[["top"]], slide_bottom), FIG5E_RULE_PT, FIG5E_SLIDE_EDGE),
      grid::rectGrob(msp_x(slide[["left"]]), msp_y(slide[["top"]]),
        grid::unit(slide[["length"]], "bigpts"), grid::unit(slide[["thickness"]], "bigpts"),
        just = c("left", "top"),
        gp = grid::gpar(fill = NA, col = FIG5E_SLIDE_EDGE, lwd = msp_lwd(FIG5E_RULE_PT)))),
    lapply(seq_len(nrow(dots)), function(i) ssd_disc(dots$x[i], dots$y[i], FIG5E_CORE_R, dots$colour[i])),
    lapply(seq_len(nrow(FIG5E_ARROWS)), function(i) msp_page_arrow(
      c(FIG5E_ARROWS$x[i], FIG5E_ARROWS$xend[i]), c(FIG5E_ARROWS$y[i], FIG5E_ARROWS$yend[i]),
      line = SSD_ARROW_PT, head = FIG5E_HEAD_PT * sqrt(3) / 2, half = FIG5E_HEAD_PT / 2)),
    list(msp_page_text(FIG5E_STEPS$label, FIG5E_STEPS$x, FIG5E_STEPS$baseline, size = type, hjust = .5),
      msp_page_text(readout, FIG5E_READOUT_X, FIG5E_READOUT_Y, size = type, hjust = 0)))

  ## bottom row: the spatial sorting chain --------------------------------------
  isolation <- data.frame(x = at$isolation[["x"]] + SSD_ISOLATION$dx,
    y = at$isolation[["y"]] + SSD_ISOLATION$dy, width = SSD_ISOLATION$width,
    height = SSD_ISOLATION$height)
  hepatocyte_path <- file.path("data/artwork/instruments", SSD_ISOLATION$file)
  tube <- c(at$tube, at$magnet)
  magnet <- ssd_magnet(tube)
  ab <- ssd_antibody(FIG5E_ANTIBODY)
  fr <- at$fractions
  # ONE CARTOON THROUGHOUT THE BOTTOM ROW (James, 28 December 2026: "use the same hepatocyte cartoon
  # throughout the bottom row instead of the grey and black hexagons... the green dots are the
  # distinguishing feature between PC and PP"). Every cell of the sorting chain - the three in the
  # tube at the magnet's wall, the three in suspension, and the two fractions - is drawn in the
  # colours of the cartoon the isolation stage places as a picture, so the row reads as one cell
  # type throughout, and only the beads say which cells the magnet held. The two zone greys are
  # gone from this panel; every OTHER panel of the paper still uses them for pericentral and
  # periportal, which is why the legend has to say so of this one.
  fraction <- function(y, zone, beads) {
    parts <- c(ssd_hepatocyte(fr[["x"]], y, fr[["radius"]], zone, nucleus = FALSE,
        fill = SSD_CELL_FILL),
      list(ssd_centred_text(zone, fr[["x"]], y, SSD_ZONE_LABEL_PT, "white")))
    if (beads) {
      angle <- seq(0, 2 * pi, length.out = 7L)[-7L]
      parts <- c(parts, lapply(angle, function(a) ssd_disc(fr[["x"]] + fr[["radius"]] * cos(a),
        y - fr[["radius"]] * sin(a), SSD_FRACTION_BEAD_PT, SSD_BEAD_COLOUR)))
    }
    parts
  }
  flow <- as.data.frame(do.call(rbind, list(at$arrow1, at$arrow2, at$arrow3)))
  rownames(flow) <- NULL
  flow$length <- sqrt((flow$xend - flow$x)^2 + (flow$yend - flow$y)^2)
  riser <- FIG5E_RISER
  sorting <- c(
    list(ssd_tube(tube)), magnet$grobs,
    unlist(lapply(seq_len(nrow(FIG5E_FREE_CELLS)), function(i)
      ssd_cell(FIG5E_FREE_CELLS$x[i], FIG5E_FREE_CELLS$y[i], FIG5E_TUBE_CELL_R, "PC",
        nucleus = FALSE, fill = SSD_CELL_FILL)), recursive = FALSE),
    unlist(lapply(seq_len(nrow(FIG5E_BOUND_CELLS)), function(i)
      ssd_cell(FIG5E_BOUND_CELLS$x[i], FIG5E_BOUND_CELLS$y[i], FIG5E_TUBE_CELL_R, "PP",
        beads = FIG5E_BOUND_CELLS$beads[i], nucleus = FALSE, fill = SSD_CELL_FILL)),
      recursive = FALSE),
    ab$grobs,
    fraction(fr[["pc_y"]], "PC", FALSE), fraction(fr[["pp_y"]], "PP", TRUE),
    lapply(seq_len(nrow(flow)), function(i) msp_page_arrow(c(flow$x[i], flow$xend[i]),
      c(flow$y[i], flow$yend[i]), line = SSD_ARROW_PT, head = SSD_HEAD_PT, half = SSD_HALF_PT)),
    list(msp_page_arrow(c(riser[["x"]], riser[["x"]]), c(riser[["y"]], riser[["yend"]]),
      line = SSD_ARROW_PT, head = SSD_HEAD_PT, half = SSD_HALF_PT)),
    list(msp_page_text("1\u02da hepatocytes", at$label_hepatocytes[["x"]],
        at$label_hepatocytes[["baseline"]], size = type, hjust = 0),
      msp_page_text("E-cadherin", at$label_antigen[["x"]], at$label_antigen[["baseline"]],
        size = type, hjust = .5),
      msp_page_text(FIG5E_READOUTS, at$readout[["x"]],
        c(at$readout[["baseline1"]], at$readout[["baseline2"]]), size = type, hjust = 0)))

  ## ---- what must still be true of the drawing --------------------------------

  # Every label, by the box its glyphs cover, in the order they are drawn.
  labels <- data.frame(
    label = c(FIG5E_STEPS$label, readout, "1\u02da hepatocytes", "E-cadherin", FIG5E_READOUTS),
    x = c(FIG5E_STEPS$x, rep(FIG5E_READOUT_X, 2L), at$label_hepatocytes[["x"]],
      at$label_antigen[["x"]], rep(at$readout[["x"]], 2L)),
    baseline = c(FIG5E_STEPS$baseline, FIG5E_READOUT_Y, at$label_hepatocytes[["baseline"]],
      at$label_antigen[["baseline"]], at$readout[["baseline1"]], at$readout[["baseline2"]]),
    hjust = c(.5, .5, 0, 0, 0, .5, 0, 0), stringsAsFactors = FALSE)
  labels$width <- vapply(labels$label, msp_width_pt, numeric(1L), size = type)
  labels$left <- labels$x - labels$hjust * labels$width
  labels$right <- labels$left + labels$width
  labels$top <- labels$baseline - cap
  labels$bottom <- labels$baseline + FIG5E_DESCENDER * type
  tube_r <- (tube[["tube_right"]] - tube[["tube_left"]]) / 2
  tube_cx <- tube[["tube_left"]] + tube_r
  bead_angle <- seq(-45, 45, length.out = 3L) * pi / 180
  in_tube <- rbind(
    data.frame(x = FIG5E_FREE_CELLS$x, y = FIG5E_FREE_CELLS$y, r = FIG5E_TUBE_CELL_R),
    data.frame(x = FIG5E_BOUND_CELLS$x, y = FIG5E_BOUND_CELLS$y, r = FIG5E_TUBE_CELL_R),
    data.frame(x = rep(FIG5E_BOUND_CELLS$x, each = 3L) +
        ssd_hex_radius(FIG5E_TUBE_CELL_R, bead_angle) * cos(bead_angle),
      y = rep(FIG5E_BOUND_CELLS$y, each = 3L) -
        ssd_hex_radius(FIG5E_TUBE_CELL_R, bead_angle) * sin(bead_angle),
      r = SSD_BEAD_PT))
  below <- in_tube$y > tube[["tube_shoulder"]]
  reach <- ifelse(below, sqrt((in_tube$x - tube_cx)^2 + (in_tube$y - tube[["tube_shoulder"]])^2),
    abs(in_tube$x - tube_cx))
  cells <- rbind(FIG5E_FREE_CELLS[c("x", "y")], FIG5E_BOUND_CELLS[c("x", "y")])
  pairs <- utils::combn(nrow(cells), 2L)
  apart <- sqrt((cells$x[pairs[1L, ]] - cells$x[pairs[2L, ]])^2 +
    (cells$y[pairs[1L, ]] - cells$y[pairs[2L, ]])^2) >= 2 * FIG5E_TUBE_CELL_R
  # The two rows, by the ink each covers: the MALDI row ends where its words do, the sorting row
  # begins at the highest of its stages, and they must not touch.
  maldi_bottom <- max(labels$bottom[1:4], slide_bottom, FIG5E_PICTURES$y + FIG5E_PICTURES$height)
  sorting_top <- min(isolation$y, tube[["tube_top"]], magnet$top, ab$top,
    fr[["pc_y"]] - fr[["radius"]] - SSD_FRACTION_BEAD_PT)
  stopifnot(
    "Figure 5E is no longer two rows, one per assay" = maldi_bottom < sorting_top,
    "A label of Figure 5E runs past its page" =
      all(labels$left >= 1) && all(labels$right <= width - 1) &&
      all(labels$top >= 0) && all(labels$bottom <= height),
    "Two labels of Figure 5E overlap" = {
      pair <- utils::combn(nrow(labels), 2L)
      all(labels$right[pair[1L, ]] < labels$left[pair[2L, ]] - .5 |
          labels$right[pair[2L, ]] < labels$left[pair[1L, ]] - .5 |
          labels$bottom[pair[1L, ]] < labels$top[pair[2L, ]] |
          labels$bottom[pair[2L, ]] < labels$top[pair[1L, ]])
    },
    # The slide: the cores stay on its body, clear of the frosted band and of its edges.
    "A Figure 5E core runs outside the slide" =
      all(dots$x - FIG5E_CORE_R > frost & dots$x + FIG5E_CORE_R < slide_right) &&
      all(dots$y - FIG5E_CORE_R > slide[["top"]] & dots$y + FIG5E_CORE_R < slide_bottom),
    "Figure 5E no longer sets the female cores above the male ones" =
      FIG5E_CORE_Y[["female"]] < FIG5E_CORE_Y[["male"]],
    "Figure 5E's three cores of a sex are not evenly spaced" =
      length(unique(round(diff(FIG5E_CORE_X), 6L))) == 1L,
    # The machines: each stands between the arrow that ends before it and the arrow that starts after
    # it, hangs above the word that names it, and keeps its own file's shape.
    "A Figure 5E instrument picture is not on the step it belongs to" =
      identical(FIG5E_PICTURES$step, FIG5E_STEPS$label),
    "A Figure 5E instrument picture runs off its page" =
      all(FIG5E_PICTURES$x >= 0 & FIG5E_PICTURES$x + FIG5E_PICTURES$width <= width &
        FIG5E_PICTURES$y >= 0 & FIG5E_PICTURES$y + FIG5E_PICTURES$height <= height),
    "A Figure 5E instrument picture runs into an arrow" =
      all(FIG5E_PICTURES$x > FIG5E_ARROWS$xend[-nrow(FIG5E_ARROWS)] &
        FIG5E_PICTURES$x + FIG5E_PICTURES$width < FIG5E_ARROWS$x[-1L]),
    "A Figure 5E instrument picture runs into the word that names it" =
      all(FIG5E_PICTURES$y + FIG5E_PICTURES$height < FIG5E_STEPS$baseline - cap),
    "A Figure 5E instrument picture is drawn out of its own shape" =
      all(abs(FIG5E_PICTURES$width / FIG5E_PICTURES$height - vapply(FIG5E_PICTURES$file,
        function(f) {px <- dim(png::readPNG(f)); px[2L] / px[1L]}, numeric(1L))) < .005),
    "Figure 5E's read-out lines are not set on one gap" =
      length(unique(round(diff(FIG5E_READOUT_Y), 4L))) == 1L,
    # The isolation stage IS Figure 4D's cluster, not one of this panel's own.
    "The isolation stage of Figure 5E is not the cluster Figure 4D draws" =
      file.exists(hepatocyte_path) && nrow(isolation) == 3L &&
      identical(SSD_ISOLATION$file, "fig3d_hepatocyte.png") &&
      max(abs(c(SSD_ISOLATION$width, SSD_ISOLATION$height) - c(12.035, 11.796))) < 1e-9,
    "The three hepatocytes of Figure 5E no longer overlap as Figure 4D's do" =
      all(diff(isolation$x) < SSD_ISOLATION$width),
    "The isolation stage of Figure 5E runs past its page" =
      min(isolation$x) >= 1 && max(isolation$x + isolation$width) <= width - 1,
    # The sorting chain runs left to right, each arrow leaving one stage and entering the next.
    "An arrow of Figure 5E's sorting chain does not run to the right" = all(flow$xend > flow$x),
    # Three, not four: the fork out of the fractions is one arrow since 28 December 2026.
    "Figure 5E's sorting chain no longer draws three arrows" = nrow(flow) == 3L,
    # The riser: straight up the page, leaving the sorting read-outs and ending under the lipid
    # read-outs, with type clear at both ends. "Straight vertical" is the whole reason the MALDI row
    # moved right, so it is asserted and not eyeballed.
    "Figure 5E's two read-out columns are no longer on one x, so the riser cannot be vertical" =
      FIG5E_READOUT_X == at$readout[["x"]],
    "Figure 5E's riser does not run up the page" = riser[["yend"]] < riser[["y"]],
    "Figure 5E's riser does not stand inside both read-out blocks" =
      riser[["x"]] > max(FIG5E_READOUT_X, at$readout[["x"]]) &&
      riser[["x"]] < min(FIG5E_READOUT_X + min(labels$width[3:4]),
        at$readout[["x"]] + min(labels$width[7:8])),
    "Figure 5E's riser runs into the type at either end" =
      riser[["y"]] < at$readout[["baseline1"]] - cap &&
      riser[["yend"]] > FIG5E_READOUT_Y[2L] + FIG5E_DESCENDER * type,
    # It leaves from inside the sorting row's own band, so what has to be true is that nothing but
    # white stands in the column it rises through: it is right of every drawn stage of either chain
    # and of the arrow that ends on the read-outs.
    "Figure 5E's riser rises through a stage of a chain" =
      riser[["x"]] > max(magnet$right, fr[["x"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT,
        flow$xend, FIG5E_ARROWS$xend, FIG5E_PICTURES$x + FIG5E_PICTURES$width),
    "An arrow of Figure 5E is not drawn at the paper's one connector thickness" = SSD_ARROW_PT == .4,
    "The magnet of Figure 5E does not stand clear of the tube, at its wall" =
      magnet$left > tube[["tube_right"]] && magnet$right <= width - 1 &&
      magnet$left - tube[["tube_right"]] < 6,
    "A cell or a bead of Figure 5E is not inside its tube" =
      all(reach + in_tube$r <= tube_r + 1e-9) &&
      all(in_tube$y - in_tube$r >= tube[["tube_top"]]),
    "Two cells of Figure 5E run into each other" = all(apart),
    "The bead-bound cells of Figure 5E are not the ones at the magnet's wall" =
      min(FIG5E_BOUND_CELLS$x) > max(FIG5E_FREE_CELLS$x),
    "Figure 5E puts beads on a pericentral cell" = !"beads" %in% names(FIG5E_FREE_CELLS),
    "Figure 5E no longer holds the periportal fraction on the beads" =
      all(FIG5E_BOUND_CELLS$beads > 0L),
    "The antibody of Figure 5E is not on a bead-bound periportal cell" =
      any(abs(FIG5E_BOUND_CELLS$x - FIG5E_ANTIBODY[["cell_x"]]) < 1e-9 &
        abs(FIG5E_BOUND_CELLS$y - FIG5E_ANTIBODY[["cell_y"]]) < 1e-9),
    "The antibody of Figure 5E runs off its page" = ab$right <= width - 1 && ab$top >= 0,
    "The two fractions of Figure 5E overlap" =
      fr[["pp_y"]] - fr[["pc_y"]] > 2 * (fr[["radius"]] + SSD_FRACTION_BEAD_PT),
    "A fraction of Figure 5E runs off its page" =
      fr[["pc_y"]] - fr[["radius"]] - SSD_FRACTION_BEAD_PT >= 0 &&
      fr[["pp_y"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT <= height,
    # THE BEADS ARE WHAT TELLS THE TWO FRACTIONS APART, now that both are drawn as one cartoon
    # (James, 28 December 2026: "the green dots are the distinguishing feature between PC and PP").
    # Three things have to hold for that to be true of the drawing and not only of the intention.
    "The Figure 5E beads are no longer the green James named" =
      identical(tolower(SSD_BEAD_COLOUR), "#37e616"),
    "The Figure 5E beads do not read on the cartoon cell they are drawn on" =
      (fig5e_luminance(SSD_BEAD_COLOUR) + .05) / (fig5e_luminance(SSD_CELL_FILL) + .05) > 2.5,
    # One cartoon throughout: the vector cells of this row are the colours of the picture the
    # isolation stage places, measured from the PNG itself, so the two cannot drift apart. The zone
    # greys that used to tell PC from PP are no longer drawn anywhere on this page.
    "Figure 5E's vector cells are not the colours of the cartoon its isolation stage places" = {
      pixels <- png::readPNG(hepatocyte_path)
      opaque <- if (dim(pixels)[3L] == 4L) pixels[, , 4L] > .99 else array(TRUE, dim(pixels)[1:2])
      hex <- grDevices::rgb(pixels[, , 1L][opaque], pixels[, , 2L][opaque], pixels[, , 3L][opaque])
      modal <- names(sort(table(toupper(hex)), decreasing = TRUE))[1:2]
      setequal(modal, toupper(c(SSD_CELL_FILL, SSD_CELL_NUCLEUS)))
    },
    "Figure 5E still tells its two fractions apart by shade rather than by beads" =
      !any(vapply(SSD_ZONE_GREYS, identical, logical(1L), SSD_CELL_FILL)),
    # The magnet keeps its own near-black; it is not a bead.
    "The magnet of Figure 5E has been coloured like a bead" =
      SSD_MAGNET_COLOUR != SSD_BEAD_COLOUR && fig5e_luminance(SSD_MAGNET_COLOUR) < .1,
    # No COUNT reaches the page: the n of either assay belongs in the legend. The one digit allowed
    # is the "1" of "1<degree> hepatocytes", which is a word (primary, against immortalised) and not
    # a number; it came back on 28 December 2026 with the dropped wild-type row.
    "Figure 5E prints a number" =
      !any(grepl("[0-9]", gsub("1\u02da", "", labels$label, fixed = TRUE))),
    # The cuts of 28 December 2026 are held: four words in the MALDI row and four in the sorting row.
    # A ninth is a step backwards and fails here.
    "Figure 5E has grown words again" = nrow(labels) == 8L,
    "Figure 5E no longer names E-cadherin as the sort antigen" =
      any(grepl("E-cadherin", labels$label, fixed = TRUE)),
    "Figure 5E no longer opens the sorting chain on primary hepatocytes" =
      any(grepl("hepatocytes", labels$label, fixed = TRUE)),
    "Figure 5E no longer reads out both lipidomics and RNA-seq" =
      all(FIG5E_READOUTS %in% labels$label),
    "Figure 5E has drawn the wild-type liver row again" =
      !any(grepl("liver", labels$label, ignore.case = TRUE)),
    "Figure 5E draws type below the paper's floor" = type >= MSP_TEXT_PT[1L])

  page <- Reduce(`+`, c(
    lapply(seq_len(nrow(FIG5E_PICTURES)), function(i) msp_picture_pt(FIG5E_PICTURES$file[i],
      FIG5E_PICTURES$x[i], FIG5E_PICTURES$y[i], FIG5E_PICTURES$width[i], FIG5E_PICTURES$height[i])),
    lapply(seq_len(nrow(isolation)), function(i) msp_picture_pt(hepatocyte_path, isolation$x[i],
      isolation$y[i], isolation$width[i], isolation$height[i]))),
    msp_page(width, height, c(maldi, sorting)))
  c(msp_panel(page, list(sections = sections, cores = dots[c("core", "sex", "x", "y")], cohort = cohort),
    msp_page_mm(width), msp_page_mm(height), bg = "transparent"),
    list(ink = c(left = min(labels$left, slide[["left"]], isolation$x),
      right = max(labels$right, slide_right, magnet$right),
      top = min(labels$top, slide[["top"]], FIG5E_PICTURES$y),
      bottom = max(labels$bottom, fr[["pp_y"]] + fr[["radius"]] + SSD_FRACTION_BEAD_PT))))
}

## ---- run --------------------------------------------------------------------

fig5e_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_5e_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure5"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  sections <- fig5e_sections()
  cohort <- sorting_design_cohort()
  panel <- fig5e_panel(sections, cohort)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure5E"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure5E  %g x %g pt; %d MALDI cores, %d mice per sex; %d sorted mice, %d per gonadal sex, %d fractions each (%s)",
    FIG5E_PAGE[["width"]], FIG5E_PAGE[["height"]], nrow(sections), nrow(sections) / 2L,
    cohort$mice, cohort$per_sex, cohort$fractions_per_mouse, cohort$zones))
  cat(sprintf("Figure5E drawn ink: x %.2f to %.2f, y %.2f to %.2f of a %g x %g pt page\n",
    panel$ink[["left"]], panel$ink[["right"]], panel$ink[["top"]], panel$ink[["bottom"]],
    FIG5E_PAGE[["width"]], FIG5E_PAGE[["height"]]))
  print(sections)
  invisible(panel)
}

if (sys.nframe() == 0L) fig5e_run()
