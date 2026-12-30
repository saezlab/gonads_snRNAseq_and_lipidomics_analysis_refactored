# Figure 3D: the CSB334 enzyme-knockdown design, drawn from the repository.
#
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. One preparation of primary hepatocytes, one perturbation, two read-outs: siRNA
# transfection against five lipid enzymes and a negative control, read out by lipidomics and by
# RNA-seq on the same wells. The panel flows top to bottom - isolation, then transfection, then the
# fork into the two read-outs - so that it stands as a column at the right of the top row beside the
# two result panels of that row.
#
# THE NAMES. The arms are not printed; the legend and the panels beside it name the enzymes. That the
# Elovl1 siRNA leaves Elovl1 at a quarter of control is recomputed from elovl_arm_depletion.csv on
# every run.
#
# THE NUMBERS. None is printed. They are recomputed and asserted on every run, and kept with the
# plotted data:
#   6 arms, 5 enzyme siRNA + Neg2   the sirna column of ../misc/data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv
#                                   and the 24 library columns of the CSB334 salmon matrix, which have
#                                   to name the same six arms or this script stops
#   4 wells per arm, 24 in all      the four replicate blocks of that sample sheet
#   758 lipids                      feature_ledger.csv, fate == "kept", which has to equal the number
#                                   of distinct lipids per arm in Table S15
#
# GEOMETRY, AND WHY IT IS THE SIBLING PANEL'S. Every element is placed in absolute page points,
# measured from the panel's own top left corner. The pieces are the hepatocyte perturbation design's - the same pictograms,
# the same siRNA duplex icon, the same 8 pt type, the same arrow shafts and arrowheads - read out of
# scripts/reports/hepatocyte_perturbation_design_schematic.R at load time rather than copied, so the two panels
# cannot drift apart. The shaft and head were 0.3 pt and a 2.99 pt side until 27 December 2026, when
# both panels were swept to the paper's one connector-arrow weight of 0.4 pt (see FIG3D_ARROW_PT).
#
# RE-FLOWED, NEVER SCALED. The hepatocyte perturbation design runs left to right; this panel is a column, and the flow had to
# turn with it. Nothing is scaled to get there. The drawing is cut into four STATIONS - isolation,
# transfection, and one for each read-out - and a station is rigid: every relation inside it, a label
# over its pictogram, a duplex beside its cells, is the hepatocyte perturbation design's own offset, untouched. Only the
# stations themselves are re-placed, down the page instead of across it, and only the space between
# them is computed: the height left over goes into the two flow gaps (EKDS_STATION_SHARE) and the
# width into the fork between the two read-outs (EKDS_READOUT_GAP_PT). The two read-outs are set on
# one baseline, which is what aligning their boxes by the foot does.
#
# THE ARROWS ARE REDRAWN, NOT BORROWED. the hepatocyte perturbation design's three arrows run rightwards and fan up and down;
# in a column they run downwards and fan left and right, so their coordinates cannot be carried over.
# Their weight and head are, and each is drawn from the station it leaves to the station it enters,
# clear of both by EKDS_ARROW_CLEAR_PT. That the flow runs down the page and that the fork sends one
# read-out to each side are asserted below rather than taken on trust.
#
# THE FORK IS FIGURE 1A'S, TURNED DOWN THE PAGE. James, 27 December 2026: "change them to a branching
# two way arrow, as in fig 1a (except all black)". Figure 1A's FCG_ARM is a short stem, a bar across
# it, and one arrowhead off the bar to each assay; this panel draws the same three pieces turned
# through a right angle, so the stem runs down from the cells, the bar runs across, and one arrowhead
# drops to each instrument. EKDS_FORK_SHARE is Figure 1A's own ratio of stem to arrowhead leg,
# measured from that panel's coordinates at load time rather than typed in here. Both arms are black,
# which is what 3D's arrows already were. The shaft weight and head size stay 3D's own.
#
# DRAWN AND PLACED. Text, arrows and the two siRNA duplexes are vector shapes drawn here. The
# perfusion unit, the six-well plate, the hepatocyte, the mass spectrometer and the sequencer are the
# tracked illustrations in support/artwork/instruments/.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
source("scripts/reports/hepatocyte_perturbation_design_schematic.R")  # the pictograms and the siRNA duplex icon
source("scripts/reports/figures_1a_2a_fcg_design_schematic.R")  # FCG_ARM, the branching fork

# Every pictogram and every offset is drawn at seven eighths of the hepatocyte perturbation design's, and the
# type with them at 7 pt, since 30 December 2026 (James: "make D smaller").
EKDS_SIZE <- 7 / 8
EKDS_TEXT_PT <- FIG3D_TEXT_PT * EKDS_SIZE
FIG3D_SIRNA_UNIT <- FIG3D_SIRNA_UNIT * EKDS_SIZE
EKDS_ARROW_PT <- FIG3D_ARROW_PT
EKDS_HEAD_PT <- FIG3D_HEAD_PT

# Figure 1A's fork, as a proportion: the stem before the bar against the stem plus the arrowhead leg
# after it. Read out of that panel's own coordinates so the two forks cannot drift apart.
EKDS_FORK_SHARE <- (FCG_ARM[["stem_right"]] - FCG_ARM[["stem_left"]]) /
  (FCG_ARM[["tip"]] - FCG_ARM[["stem_left"]])

# Arial sets capitals at .716 of the type size and descenders at .212 below the baseline.
EKDS_CAP <- .716
EKDS_DESCENDER <- .212

# The page: left, top, width, height, in its own points. The origin is the panel's top left corner.
# The height is set so that the two flow gaps come out at about the length of the arrows the hepatocyte perturbation design
# draws across its own; the width is what the column needs with the read-outs forked apart, and the
# two result panels of the row are laid out around it.
# 116 -> 96 pt on 28 December 2026 when the fork gap was first halved (40 -> 20), and 96 -> 86 the
# same day when James halved it again (20 -> 10). The page follows the gap so that the drawing keeps
# its 4 pt margins; the row around it is re-spaced to the new ink.
# 190 -> 232 pt tall on 29 December 2026, with the 42 pt the four knockdown rows beside it were opened by.
# 86 x 232 -> 77 x 178 pt on 30 December 2026, when the panel moved to the end of the first row.
EKDS_PAGE <- c(0, 0, 77, 178)

# The hepatocyte perturbation design's own page, which the base geometry below is measured from.
EKDS_BASE_PAGE <- FIG3D_PAGE

# The four stations the flow is cut into. Station 0 is the isolation (the perfusion unit and the
# plate), station 1 the transfection (the duplexes and the hepatocytes), stations 2 and 3 the two
# read-outs, which share the foot of the page. A station moves as one piece, so nothing inside one
# can collide with anything else inside it.
EKDS_ROW_OF_STATION <- c(0, 1, 2, 2)      # stations 2 and 3 stand side by side on one row

# How the height left over after the three rows is shared between the two flow gaps.
EKDS_STATION_SHARE <- c(.48, .52)   # into gap row 0 -> row 1, then into gap row 1 -> row 2

# The clear points between the two read-outs. This is the width the page has over the column the
# rest of the flow needs, and it is what makes the fork a fork rather than a crease.
# Halved on 28 December 2026 (James: "reduce the gap between RNA-seq and lipidomics by 50%"), from
# 20 to 10 pt. The page is narrowed by the same 10 pt below, so the drawing keeps its own margins
# instead of the panel growing a 5 pt band of white down either side.
EKDS_READOUT_GAP_PT <- 10

# The clear points an arrow keeps from the ink of the station it leaves and the station it enters.
# the hepatocyte perturbation design leaves 2.87 pt behind its plate and 3.33 pt in front of its cells.
EKDS_ARROW_CLEAR_PT <- 3

# The drawing's own margin inside the page, in points. The top margin is what puts the first label
# of the column on the ink line of the two plots beside it, clear of the row's panel letters.
EKDS_PAD <- c(x = 4, y = 4)

# The lipid-treatment branch of the hepatocyte perturbation design, which this round did not have.
EKDS_DROPPED_TEXT <- c("lipid", "treatment")

## ---- the base layout, read out of the sibling panel --------------------------

# The hepatocyte perturbation design's elements in that panel's own page coordinates, with the lipid branch dropped and each
# element assigned to a station. The order of FIG3D_PICTURES is fixed by that script's own
# assertions: perfusion, plate, three hepatocytes, mass spectrometer, sequencer.
EKDS_PICTURE_STATION <- c(0, 0, 1, 1, 1, 2, 3)
EKDS_TEXT_STATION <- c("1\u02da hepatocyte" = 0, "isolation" = 0, "siRNA" = 1, "transfection" = 1,
                       "lipidomics" = 2, "RNA-seq" = 3)
EKDS_READOUT_PICTURE <- c(lipidomics = "fig3h_lipidomics.png", "RNA-seq" = "fig3d_sequencer.png")

ekds_base <- function() {
  origin <- c(EKDS_BASE_PAGE[1L], EKDS_BASE_PAGE[2L])
  text <- FIG3D_TEXT[!FIG3D_TEXT$label %in% EKDS_DROPPED_TEXT, ]
  stopifnot("The hepatocyte perturbation design no longer carries the six labels this panel re-flows" =
              setequal(text$label, names(EKDS_TEXT_STATION)))
  text$x <- text$x - origin[1L]
  text$baseline <- text$baseline - origin[2L]
  text$station <- EKDS_TEXT_STATION[text$label]
  text$width <- vapply(text$label, msp_width_pt, numeric(1L), size = EKDS_TEXT_PT)

  picture <- FIG3D_PICTURES
  stopifnot("The hepatocyte perturbation design no longer draws this panel's seven pictograms in the order it did" =
              identical(picture$file, c("fig3d_perfusion.png", "fig3d_plate.png",
                rep("fig3d_hepatocyte.png", 3L), "fig3h_lipidomics.png", "fig3d_sequencer.png")))
  picture$x <- picture$x - origin[1L]
  picture$y <- picture$y - origin[2L]
  picture$station <- EKDS_PICTURE_STATION

  sirna <- FIG3D_SIRNA_AT
  sirna$x <- sirna$x - origin[1L]
  sirna$y <- sirna$y - origin[2L]
  sirna$station <- 1

  text[c("x", "baseline")] <- text[c("x", "baseline")] * EKDS_SIZE
  picture[c("x", "y", "width", "height")] <- picture[c("x", "y", "width", "height")] * EKDS_SIZE
  sirna[c("x", "y")] <- sirna[c("x", "y")] * EKDS_SIZE

  list(text = text, picture = picture, sirna = sirna)
}

# The bounding box of every station in the hepatocyte perturbation design's own coordinates: text by its cap height and
# descender, pictures and duplexes by the shapes they cover.
ekds_boxes <- function(base) {
  unit <- FIG3D_SIRNA_UNIT
  stations <- sort(unique(c(base$text$station, base$picture$station, base$sirna$station)))
  boxes <- do.call(rbind, lapply(stations, function(s) {
    tx <- base$text[base$text$station == s, ]
    pic <- base$picture[base$picture$station == s, ]
    si <- base$sirna[base$sirna$station == s, ]
    data.frame(station = s,
      left = min(tx$x, pic$x, si$x + min(FIG3D_SIRNA_SHAPE$x) * unit),
      right = max(tx$x + tx$width, pic$x + pic$width,
                  si$x + max(FIG3D_SIRNA_SHAPE$xend) * unit),
      top = min(tx$baseline - EKDS_CAP * EKDS_TEXT_PT, pic$y,
                si$y + min(FIG3D_SIRNA_SHAPE$y) * unit),
      bottom = max(tx$baseline + EKDS_DESCENDER * EKDS_TEXT_PT, pic$y + pic$height,
                   si$y + max(FIG3D_SIRNA_SHAPE$yend) * unit))
  }))
  boxes$width <- boxes$right - boxes$left
  boxes$height <- boxes$bottom - boxes$top
  boxes$row <- EKDS_ROW_OF_STATION[boxes$station + 1L]
  boxes
}

# Where each station goes on this page: the shift, in points, that takes its the hepatocyte perturbation design box to the
# place it stands here. The three rows run down the page, the leftover height going into the two
# flow gaps; the first two rows are centred on the page's axis, and the two read-outs of the last
# row stand EKDS_READOUT_GAP_PT apart about it, on one baseline.
ekds_shift <- function(boxes, width_pt, height_pt) {
  row_height <- vapply(split(boxes$height, boxes$row), max, numeric(1L))
  leftover <- height_pt - 2 * EKDS_PAD[["y"]] - sum(row_height)
  stopifnot("the knockdown schematic cannot be drawn shorter than the flow it re-flows" =
              leftover >= 0)
  gaps <- EKDS_STATION_SHARE * leftover
  row_top <- EKDS_PAD[["y"]] + c(0, cumsum(row_height[1:2] + gaps))
  centre <- width_pt / 2

  readouts <- boxes[boxes$row == 2L, ]
  readouts <- readouts[order(readouts$station), ]
  run <- sum(readouts$width) + EKDS_READOUT_GAP_PT * (nrow(readouts) - 1L)
  starts <- c(0, cumsum(readouts$width + EKDS_READOUT_GAP_PT)[-nrow(readouts)]) + centre - run / 2

  dx <- dy <- numeric(nrow(boxes))
  for (i in seq_len(nrow(boxes))) {
    b <- boxes[i, ]
    if (b$row < 2L) {
      dx[i] <- centre - (b$left + b$right) / 2
      dy[i] <- row_top[b$row + 1L] - b$top
    } else {
      j <- match(b$station, readouts$station)
      dx[i] <- starts[j] - b$left
      # The read-outs are set on one baseline, which is what a common foot comes to: both boxes end
      # at the descender of their own label.
      dy[i] <- row_top[3L] + max(readouts$height) - b$bottom
    }
  }
  cbind(boxes, dx = dx, dy = dy, row_top = row_top[boxes$row + 1L],
        gap_above = c(NA, gaps)[boxes$row + 1L])
}

## ---- the numbers, and what must still be true of them -----------------------

# The wells. The CSB334 sample sheet is the register of what was transfected, so it is counted rather
# than a result table: a well that was never analysed still counts as a well that was treated.
ekds_wells <- function(path = "../misc/data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv") {
  samples <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(samples, c("sample_id", "sirna", "replicate_block"), "sample_id")
  arms <- table(samples$sirna)
  blocks <- table(samples$replicate_block)
  stopifnot(
    "The CSB334 negative control is not called Neg2" = "Neg2" %in% names(arms),
    "The CSB334 round has lost or gained an arm" = length(arms) == 6L,
    "The CSB334 arms do not share one well count" = length(unique(arms)) == 1L,
    "The CSB334 round no longer has four replicate sets" = length(blocks) == 4L,
    "A CSB334 replicate set does not hold one well of every arm" = all(blocks == length(arms)))
  list(arms = setdiff(names(arms), "Neg2"), control = "Neg2", wells = as.integer(arms[["Neg2"]]),
    replicates = length(blocks), total_wells = nrow(samples))
}

# The RNA-seq read-out. The library columns of the CSB334 count matrix are named by arm, so they count
# the sequenced wells and name the arms independently of the sample sheet.
ekds_libraries <- function(
    path = "data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv") {
  header <- scan(path, what = "", nlines = 1L, sep = "\t", quiet = TRUE)
  libraries <- header[header != ""]
  arms <- table(libraries)
  stopifnot("The CSB334 count matrix does not name six arms" = length(arms) == 6L,
    "The CSB334 count matrix does not have one library count per arm" = length(unique(arms)) == 1L)
  list(arms = names(arms), per_arm = as.integer(arms[[1L]]), libraries = length(libraries))
}

# The lipidomics read-out. The ledger is the record of the merge rules - one row per detected feature,
# fate "kept" or "excluded_class" - and Table S15 is what was fitted, so the two have to agree on how
# many lipids the arms were tested on.
ekds_lipids <- function(
    ledger = file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
      "in_vitro_validation/enzyme_knockdown/tables/feature_ledger.csv"),
    effects = file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
      "in_vitro_validation/enzyme_knockdown/tables/TableS15_enzyme_knockdown_lipid_effects.csv")) {
  features <- utils::read.csv(ledger, stringsAsFactors = FALSE)
  msp_require(features, c("canonical_lipid", "fate"))
  kept <- unique(features$canonical_lipid[features$fate == "kept"])
  fits <- utils::read.csv(effects, stringsAsFactors = FALSE)
  msp_require(fits, c("lipid", "sirna"))
  per_arm <- tapply(fits$lipid, fits$sirna, function(x) length(unique(x)))
  stopifnot("The CSB334 feature ledger and Table S15 disagree about the kept lipids" =
      all(per_arm == length(kept)),
    "Table S15 does not test every lipid in every arm" = length(unique(per_arm)) == 1L,
    "Table S15 has lost or gained an arm" = length(per_arm) == 5L)
  list(lipids = length(kept), arms_fitted = length(per_arm))
}

# How deeply the Elovl1 arm depletes Elovl1.
ekds_elovl <- function(
    path = file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
      "in_vitro_validation/enzyme_knockdown/elovl_arm/tables/elovl_arm_depletion.csv")) {
  depletion <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(depletion,
    c("sirna", "gene", "fraction_remaining"))
  elovl1 <- depletion[depletion$sirna == "Elovl1" & depletion$gene == "Elovl1", ]
  stopifnot("The Elovl1 arm is missing from the depletion table" = nrow(elovl1) == 1L,
    "The Elovl1 siRNA no longer depletes Elovl1" = elovl1$fraction_remaining < .5)
  list(elovl1_percent_of_control = 100 * elovl1$fraction_remaining)
}

ekds_numbers <- function() {
  wells <- ekds_wells()
  libraries <- ekds_libraries()
  lipids <- ekds_lipids()
  elovl <- ekds_elovl()
  # The panel draws one preparation feeding both read-outs, so the sequenced wells and the extracted
  # wells have to be the same wells: the same six arms, the same four per arm.
  stopifnot(
    "The CSB334 sample sheet and count matrix do not name the same arms" =
      setequal(libraries$arms, c(wells$arms, wells$control)),
    "The CSB334 read-outs do not share a well count" = libraries$per_arm == wells$wells,
    "CSB334 is not six arms of four wells" = libraries$libraries == wells$total_wells,
    "CSB334 does not have an arm fitted for every enzyme siRNA" =
      lipids$arms_fitted == length(wells$arms))
  data.frame(arms = length(wells$arms), control = wells$control, wells_per_arm = wells$wells,
    replicate_sets = wells$replicates, total_wells = wells$total_wells,
    rna_libraries = libraries$libraries, lipids = lipids$lipids,
    elovl1_percent_of_control = elovl$elovl1_percent_of_control, stringsAsFactors = FALSE)
}

## ---- the drawing ------------------------------------------------------------

ekds_panel <- function(numbers, width_pt = EKDS_PAGE[3L], height_pt = EKDS_PAGE[4L]) {
  base <- ekds_base()
  boxes <- ekds_shift(ekds_boxes(base), width_pt, height_pt)
  dx <- stats::setNames(boxes$dx, boxes$station)
  dy <- stats::setNames(boxes$dy, boxes$station)
  shift <- function(d) {
    d$x <- d$x + dx[as.character(d$station)]
    d$y <- d$y + dy[as.character(d$station)]
    d
  }
  page <- c(EKDS_PAGE[1L], EKDS_PAGE[2L], width_pt, height_pt)
  right <- page[1L] + page[3L]
  bottom <- page[2L] + page[4L]

  text <- base$text
  text$x <- text$x + dx[as.character(text$station)]
  text$baseline <- text$baseline + dy[as.character(text$station)]
  text$right <- text$x + text$width
  text$top <- text$baseline - EKDS_CAP * EKDS_TEXT_PT
  text$bottom <- text$baseline + EKDS_DESCENDER * EKDS_TEXT_PT

  picture <- shift(base$picture)
  picture$path <- file.path("support/artwork/instruments", picture$file)
  # Every picture must keep the sibling panel's own aspect ratio: these are photographs.
  native <- FIG3D_PICTURES[match(picture$file, FIG3D_PICTURES$file), ]

  sirna <- shift(base$sirna)

  # The arrows. One down the axis from the isolation into the cells, then the branching fork of
  # Figure 1A turned down the page: a stem from the foot of the transfection station, a bar across it,
  # and one arrowhead from the bar down to the head of each read-out's instrument.
  axis <- width_pt / 2
  flow_top <- boxes$row_top[boxes$row == 1L][1L]
  flow_bottom <- flow_top + boxes$height[boxes$row == 1L][1L]
  instrument <- picture[match(EKDS_READOUT_PICTURE, picture$file), ]
  fork_x <- instrument$x + instrument$width / 2
  names(fork_x) <- names(EKDS_READOUT_PICTURE)
  fork_top <- flow_bottom + EKDS_ARROW_CLEAR_PT
  fork_tip <- instrument$y - EKDS_ARROW_CLEAR_PT
  # The bar stands where Figure 1A's does: that panel's share of the run from the stem's start to the
  # nearest arrowhead's tip, so neither leg of the fork is shorter than that panel allows.
  junction <- fork_top + EKDS_FORK_SHARE * (min(fork_tip) - fork_top)
  arrows <- data.frame(
    readout = c(NA, names(EKDS_READOUT_PICTURE)),
    x = c(axis, fork_x),
    y = c(boxes$row_top[boxes$row == 0L][1L] + boxes$height[boxes$row == 0L][1L] +
            EKDS_ARROW_CLEAR_PT, rep(junction, length(fork_x))),
    xend = c(axis, fork_x),
    yend = c(flow_top - EKDS_ARROW_CLEAR_PT, fork_tip),
    stringsAsFactors = FALSE)
  # The two right-angled pieces the fork adds, which carry no head.
  fork_lines <- data.frame(
    x = c(axis, min(fork_x)), y = c(fork_top, junction),
    xend = c(axis, max(fork_x)), yend = c(junction, junction))

  # Two text boxes may never touch: the stations only move apart, so this can only be broken by a
  # change to the sibling panel's own layout, which is exactly what it is here to catch.
  pairs <- utils::combn(nrow(text), 2L)
  apart <- text$right[pairs[1L, ]] <= text$x[pairs[2L, ]] |
    text$right[pairs[2L, ]] <= text$x[pairs[1L, ]] |
    text$bottom[pairs[1L, ]] <= text$top[pairs[2L, ]] |
    text$bottom[pairs[2L, ]] <= text$top[pairs[1L, ]]

  stopifnot(
    "The knockdown schematic is no longer a column" = height_pt > width_pt,
    "A pictogram of the knockdown schematic is not one of the sibling panel's" = !anyNA(native$file),
    "A pictogram of the knockdown schematic is stretched" =
      max(abs(picture$width / picture$height - native$width / native$height)) < 1e-9,
    "A picture of the knockdown schematic is missing from support/artwork/instruments" =
      all(file.exists(picture$path)),
    "The knockdown schematic prints an arm name" =
      !any(text$label %in% ekds_wells()$arms),
    "Text of the knockdown schematic runs past its page" =
      all(text$x >= page[1L] & text$right <= right) &&
      all(text$top >= page[2L] & text$bottom <= bottom),
    "A picture of the knockdown schematic runs past its page" = all(picture$x >= page[1L] &
      picture$y >= page[2L] & picture$x + picture$width <= right &
      picture$y + picture$height <= bottom),
    "Two labels of the knockdown schematic have run into each other" = all(apart),
    "The three rows of the knockdown schematic are not clear of each other" =
      all(stats::na.omit(boxes$gap_above) > 2 * EKDS_ARROW_CLEAR_PT),
    "The two read-outs of the knockdown schematic are not clear of each other" = {
      side <- boxes[boxes$row == 2L, ]
      side <- side[order(side$left + side$dx), ]
      all(diff(side$left + side$dx) >= side$width[-nrow(side)] + EKDS_READOUT_GAP_PT - 1e-9)
    },
    "The knockdown schematic does not draw one arrow to each read-out" =
      setequal(stats::na.omit(arrows$readout), c("lipidomics", "RNA-seq")),
    "The knockdown schematic does not flow down the page" = all(arrows$yend > arrows$y),
    "The knockdown schematic's fork does not send one read-out to each side" =
      fork_x[["lipidomics"]] < axis && fork_x[["RNA-seq"]] > axis,
    "The knockdown schematic's fork is not a stem, a bar and one arm to each read-out" =
      nrow(fork_lines) == 2L && fork_lines$x[1L] == fork_lines$xend[1L] &&
      fork_lines$y[2L] == fork_lines$yend[2L] &&
      setequal(c(fork_lines$x[2L], fork_lines$xend[2L]), unname(fork_x)) &&
      all(arrows$x[!is.na(arrows$readout)] == arrows$xend[!is.na(arrows$readout)]),
    "The knockdown schematic's fork does not hang from the stem it leaves" =
      fork_lines$yend[1L] == junction && fork_lines$y[2L] == junction &&
      all(arrows$y[!is.na(arrows$readout)] == junction),
    "A leg of the knockdown schematic's fork is shorter than its own arrowhead" =
      junction - fork_top >= EKDS_HEAD_PT && all(fork_tip - junction >= EKDS_HEAD_PT),
    "A read-out of the knockdown schematic is no longer labelled under its own instrument" = {
      ms <- picture[picture$file == "fig3h_lipidomics.png", ]
      sq <- picture[picture$file == "fig3d_sequencer.png", ]
      lip <- text[text$label == "lipidomics", ]
      rna <- text[text$label == "RNA-seq", ]
      lip$top > ms$y + ms$height && rna$top > sq$y + sq$height
    },
    "The two read-outs of the knockdown schematic are not on one baseline" =
      abs(diff(text$baseline[text$label %in% c("lipidomics", "RNA-seq")])) < 1e-9,
    "The knockdown schematic draws a lipid-treatment branch" =
      !any(grepl("lipid", setdiff(text$label, "lipidomics"), ignore.case = TRUE)),
    "A siRNA duplex of the knockdown schematic runs past its page" =
      all(sirna$x + FIG3D_SIRNA_SHAPE$x * FIG3D_SIRNA_UNIT >= page[1L]) &&
      all(sirna$x + FIG3D_SIRNA_SHAPE$xend * FIG3D_SIRNA_UNIT <= right))

  layers <- c(
    lapply(seq_len(nrow(picture)), function(i)
      msp_picture_pt(picture$path[i], picture$x[i], picture$y[i], picture$width[i],
        picture$height[i])),
    unlist(lapply(seq_len(nrow(sirna)), function(i) fig3d_sirna_layers(sirna[i, ])),
      recursive = FALSE),
    list(msp_line_pt(fork_lines$x, fork_lines$y, fork_lines$xend, fork_lines$yend, EKDS_ARROW_PT,
                     lineend = "square")),
    msp_arrow_pt(arrows$x, arrows$y, arrows$xend, arrows$yend, EKDS_ARROW_PT, EKDS_HEAD_PT),
    list(msp_text_pt(text$x, text$baseline, text$label, EKDS_TEXT_PT, hjust = 0)))
  # Transparent, so that nothing beside the panel is covered by its page.
  panel <- msp_artboard_panel(unname(layers), list(numbers = numbers, text = text), page,
    bg = "transparent")
  c(panel, list(boxes = boxes, ink = c(
    left = min(text$x, picture$x, sirna$x + min(FIG3D_SIRNA_SHAPE$x) * FIG3D_SIRNA_UNIT),
    right = max(text$right, picture$x + picture$width,
                sirna$x + max(FIG3D_SIRNA_SHAPE$xend) * FIG3D_SIRNA_UNIT),
    top = min(text$top, picture$y), bottom = max(text$bottom, picture$y + picture$height))))
}

## ---- run --------------------------------------------------------------------

ekds_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: enzyme_knockdown_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  numbers <- ekds_numbers()
  panel <- ekds_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3D"), panel$width, panel$height,
    panel$bg)
  message(sprintf("Figure3D  %.2f x %.2f mm (%g x %g pt); %d arms, %d wells, %d libraries, %d lipids",
    panel$width, panel$height, EKDS_PAGE[3L], EKDS_PAGE[4L], numbers$arms, numbers$total_wells,
    numbers$rna_libraries, numbers$lipids))
  cat(sprintf("Figure3D ink: x %.2f to %.2f, y %.2f to %.2f of a %g x %g pt page\n",
    panel$ink[["left"]], panel$ink[["right"]], panel$ink[["top"]], panel$ink[["bottom"]],
    EKDS_PAGE[3L], EKDS_PAGE[4L]))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) ekds_run()
