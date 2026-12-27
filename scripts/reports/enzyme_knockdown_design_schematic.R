# Figure 3C: the CSB334 enzyme-knockdown design, drawn from the repository.
#
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. One preparation of primary hepatocytes, one perturbation, two read-outs: siRNA
# transfection against five lipid enzymes and a negative control, read out by lipidomics and by
# RNA-seq on the same wells. The panel flows left to right - isolation, transfection, then the split
# into the two read-outs - so that it stands in the top row beside the two result panels of that row.
#
# THE NAMES. The arms are not printed; the legend and the panels beside it name the enzymes. The arm
# ordered against Elovl3 is reported as an Elovl1 knockdown, because Elovl3 is not expressed in these
# hepatocytes while the duplex leaves Elovl1 at a quarter of control. Both facts are recomputed from
# elovl_arm_depletion.csv on every run and the panel refuses to draw the string "Elovl3".
#
# THE NUMBERS. None is printed. They are recomputed and asserted on every run, and kept with the
# plotted data:
#   6 arms, 5 enzyme siRNA + Neg2   the sirna column of data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv
#                                   and the 24 library columns of the CSB334 salmon matrix, which have
#                                   to name the same six arms or this script stops
#   4 wells per arm, 24 in all      the four replicate blocks of that sample sheet
#   758 lipids                      feature_ledger.csv, fate == "kept", which has to equal the number
#                                   of distinct lipids per arm in Table S15
#
# GEOMETRY, AND WHY IT IS THE SIBLING PANEL'S. Every element is placed in absolute page points,
# measured from the panel's own top left corner. The base layout is Figure 4D's - the same
# pictograms, the same siRNA duplex icon, the same 8 pt type, the same 0.3 pt arrow shafts and
# 2.99 pt arrowheads - read out of scripts/reports/figure_4d_design_schematic.R at load time rather
# than copied, so the two panels cannot drift apart. Figure 4D is already a left-to-right flow of
# the same experiment with one extra branch, so this panel is that flow with the lipid-treatment
# branch taken out: isolation, siRNA transfection, and the split into the two read-outs.
#
# RE-FLOWED, NEVER SCALED. The panel was a 94 x 380 pt column while it stood in the second row of
# Figure 3; it now stands in the top row, where the slot is 194 pt wide and about the height of a
# plot panel. Nothing is scaled to get there: the type is still 8 pt, every pictogram keeps its own
# size and its own aspect ratio, and the page is filled by moving the three stations apart along x
# (EKDS_STATION_SHARE) and the two read-outs apart along y (EKDS_SPREAD_PT). Every relation inside
# a station - a label over its pictogram, an arrowhead against the instrument it points at - is
# carried over from Figure 4D untouched, because a station moves as one piece.
#
# DRAWN AND PLACED. Text, arrows and the two siRNA duplexes are vector shapes drawn here. The
# perfusion unit, the six-well plate, the hepatocyte, the mass spectrometer and the sequencer are the
# tracked illustrations in data/artwork/instruments/.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
source("scripts/reports/figure_4d_design_schematic.R")  # the pictograms and the siRNA duplex icon

EKDS_TEXT_PT <- FIG3D_TEXT_PT
EKDS_ARROW_PT <- FIG3D_ARROW_PT
EKDS_HEAD_PT <- FIG3D_HEAD_PT

# The page: left, top, width, height, in its own points. The origin is the panel's top left corner.
# The width is the third column of Figure 3's top row; the height is what the re-flowed drawing
# needs, and is asserted below against the ink it actually carries.
EKDS_PAGE <- c(0, 0, 194, 117)

# Figure 4D's own page, which the base geometry below is measured from.
EKDS_BASE_PAGE <- FIG3D_PAGE

# The three stations the flow is cut into, and how the width this page has over Figure 4D's is
# shared between the two gaps. Station 0 is the isolation (the perfusion unit and the plate),
# station 1 the transfection (the duplexes and the hepatocytes), station 2 the two read-outs.
# A station moves as one piece, so nothing inside one can collide with anything else inside it.
EKDS_STATION_SHARE <- c(.48, .52)   # of the extra width: into gap 0->1, then into gap 1->2

# The two read-outs are pulled apart about the flow axis: lipidomics up, RNA-seq down. Figure 4D
# sets them 1.7 pt either side of a 92 pt page; this page is taller, and the height goes here and
# into nothing else, so the split arrows stay the diagonals they are rather than becoming shallow.
EKDS_SPREAD_PT <- 20

# The drawing's own margin inside the page, in points.
EKDS_PAD <- c(x = 4, y = 3)

# The lipid-treatment branch of Figure 4D, which this round did not have.
EKDS_DROPPED_TEXT <- c("lipid", "treatment")

## ---- the base layout, read out of the sibling panel --------------------------

# Figure 4D's elements in that panel's own page coordinates, with the lipid branch dropped and each
# element assigned to a station. The order of FIG3D_PICTURES is fixed by that script's own
# assertions: perfusion, plate, three hepatocytes, mass spectrometer, sequencer.
EKDS_PICTURE_STATION <- c(0, 0, 1, 1, 1, 2, 2)
EKDS_TEXT_STATION <- c("1\u02da hepatocyte" = 0, "isolation" = 0, "siRNA" = 1, "transfection" = 1,
                       "lipidomics" = 2, "RNA-seq" = 2)
# Up for lipidomics, down for RNA-seq, 0 for everything else.
EKDS_TEXT_SPREAD <- c("1\u02da hepatocyte" = 0, "isolation" = 0, "siRNA" = 0, "transfection" = 0,
                      "lipidomics" = -1, "RNA-seq" = 1)
EKDS_PICTURE_SPREAD <- c(0, 0, 0, 0, 0, -1, 1)
# The arrows, by the station each end belongs to: down the flow into the cells, then the split.
EKDS_ARROW_STATION <- data.frame(start = c(0, 1, 1), end = c(1, 2, 2))
EKDS_ARROW_SPREAD <- data.frame(start = c(0, 0, 0), end = c(0, -1, 1))

ekds_base <- function() {
  origin <- c(EKDS_BASE_PAGE[1L], EKDS_BASE_PAGE[2L])
  text <- FIG3D_TEXT[!FIG3D_TEXT$label %in% EKDS_DROPPED_TEXT, ]
  stopifnot("Figure 4D no longer carries the six labels this panel re-flows" =
              setequal(text$label, names(EKDS_TEXT_STATION)))
  text$x <- text$x - origin[1L]
  text$baseline <- text$baseline - origin[2L]
  text$station <- EKDS_TEXT_STATION[text$label]
  text$spread <- EKDS_TEXT_SPREAD[text$label]

  picture <- FIG3D_PICTURES
  stopifnot("Figure 4D no longer draws this panel's seven pictograms in the order it did" =
              identical(picture$file, c("fig3d_perfusion.png", "fig3d_plate.png",
                rep("fig3d_hepatocyte.png", 3L), "fig3h_lipidomics.png", "fig3d_sequencer.png")))
  picture$x <- picture$x - origin[1L]
  picture$y <- picture$y - origin[2L]
  picture$station <- EKDS_PICTURE_STATION
  picture$spread <- EKDS_PICTURE_SPREAD

  sirna <- FIG3D_SIRNA_AT
  sirna$x <- sirna$x - origin[1L]
  sirna$y <- sirna$y - origin[2L]
  sirna$station <- 1
  sirna$spread <- 0

  arrows <- FIG3D_ARROWS
  stopifnot("Figure 4D no longer draws one arrow into the cells and one to each read-out" =
              nrow(arrows) == 3L && sum(is.na(arrows$readout)) == 1L &&
              setequal(stats::na.omit(arrows$readout), c("lipidomics", "RNA-seq")))
  arrows$x <- arrows$x - origin[1L]
  arrows$xend <- arrows$xend - origin[1L]
  arrows$y <- arrows$y - origin[2L]
  arrows$yend <- arrows$yend - origin[2L]
  arrows <- cbind(arrows, EKDS_ARROW_STATION[c("start", "end")],
                  stats::setNames(EKDS_ARROW_SPREAD, c("spread_start", "spread_end")))
  list(text = text, picture = picture, sirna = sirna, arrows = arrows,
       width = EKDS_BASE_PAGE[3L])
}

# The x a station's content takes on this page: its own x, plus the share of the extra width that
# belongs to every gap to its left, plus the drawing's margin.
ekds_station_x <- function(x, station, extra) {
  stopifnot(extra >= 0, all(station %in% 0:2))
  share <- c(0, cumsum(EKDS_STATION_SHARE * extra))
  x + share[station + 1L] + EKDS_PAD[["x"]]
}

ekds_spread_y <- function(y, spread) y + spread * EKDS_SPREAD_PT + EKDS_PAD[["y"]]

## ---- the numbers, and what must still be true of them -----------------------

# The wells. The CSB334 sample sheet is the register of what was transfected, so it is counted rather
# than a result table: a well that was never analysed still counts as a well that was treated.
ekds_wells <- function(path = "data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv") {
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

# The naming rule. Elovl3 is not expressed in these hepatocytes and the duplex ordered against it
# depletes Elovl1, so the arm is reported as Elovl1 - here, in Table S15 and in Figure S13.
ekds_elovl <- function(
    path = file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
      "in_vitro_validation/enzyme_knockdown/elovl_arm/tables/elovl_arm_depletion.csv")) {
  depletion <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(depletion,
    c("sirna_as_ordered", "reported_as", "gene", "neg2_mean_cpm", "fraction_remaining"))
  arm <- depletion[depletion$sirna_as_ordered == "Elovl3", ]
  elovl1 <- arm[arm$gene == "Elovl1", ]
  elovl3 <- arm[arm$gene == "Elovl3", ]
  stopifnot("The Elovl3-ordered arm is missing from the depletion table" = nrow(elovl1) == 1L,
    "The Elovl3-ordered arm is no longer reported as an Elovl1 knockdown" =
      all(grepl("^Elovl1", arm$reported_as)),
    "Elovl3 is expressed in the CSB334 controls after all" = elovl3$neg2_mean_cpm < .1,
    "The Elovl3 duplex no longer depletes Elovl1" = elovl1$fraction_remaining < .5)
  list(ordered = "Elovl3", reported = "Elovl1",
    elovl1_percent_of_control = 100 * elovl1$fraction_remaining,
    elovl3_control_cpm = elovl3$neg2_mean_cpm)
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
    arm_ordered = elovl$ordered, arm_reported = elovl$reported,
    elovl1_percent_of_control = elovl$elovl1_percent_of_control,
    elovl3_control_cpm = elovl$elovl3_control_cpm, stringsAsFactors = FALSE)
}

## ---- the drawing ------------------------------------------------------------

ekds_panel <- function(numbers, width_pt = EKDS_PAGE[3L], height_pt = EKDS_PAGE[4L]) {
  base <- ekds_base()
  extra <- width_pt - base$width - 2 * EKDS_PAD[["x"]]
  stopifnot("the knockdown schematic cannot be drawn narrower than the flow it re-flows" =
              extra >= 0)
  page <- c(EKDS_PAGE[1L], EKDS_PAGE[2L], width_pt, height_pt)
  right <- page[1L] + page[3L]
  bottom <- page[2L] + page[4L]

  text <- base$text
  text$x <- ekds_station_x(text$x, text$station, extra)
  text$baseline <- ekds_spread_y(text$baseline, text$spread)
  text$width <- vapply(text$label, msp_width_pt, numeric(1L), size = EKDS_TEXT_PT)
  text$right <- text$x + text$width
  # Arial sets capitals at .716 of the type size and descenders at .212 below the baseline.
  text$top <- text$baseline - .716 * EKDS_TEXT_PT
  text$bottom <- text$baseline + .212 * EKDS_TEXT_PT

  picture <- base$picture
  picture$x <- ekds_station_x(picture$x, picture$station, extra)
  picture$y <- ekds_spread_y(picture$y, picture$spread)
  picture$path <- file.path("data/artwork/instruments", picture$file)
  # Every picture must keep the sibling panel's own aspect ratio: these are photographs.
  native <- FIG3D_PICTURES[match(picture$file, FIG3D_PICTURES$file), ]

  sirna <- base$sirna
  sirna$x <- ekds_station_x(sirna$x, sirna$station, extra)
  sirna$y <- ekds_spread_y(sirna$y, sirna$spread)

  arrows <- base$arrows
  arrows$x <- ekds_station_x(arrows$x, arrows$start, extra)
  arrows$xend <- ekds_station_x(arrows$xend, arrows$end, extra)
  arrows$y <- ekds_spread_y(arrows$y, arrows$spread_start)
  arrows$yend <- ekds_spread_y(arrows$yend, arrows$spread_end)

  # Two text boxes may never touch: the stations only move apart, so this can only be broken by a
  # change to the sibling panel's own layout, which is exactly what it is here to catch.
  pairs <- utils::combn(nrow(text), 2L)
  apart <- text$right[pairs[1L, ]] <= text$x[pairs[2L, ]] |
    text$right[pairs[2L, ]] <= text$x[pairs[1L, ]] |
    text$bottom[pairs[1L, ]] <= text$top[pairs[2L, ]] |
    text$bottom[pairs[2L, ]] <= text$top[pairs[1L, ]]

  stopifnot(
    "A pictogram of the knockdown schematic is not one of the sibling panel's" = !anyNA(native$file),
    "A pictogram of the knockdown schematic is stretched" =
      max(abs(picture$width / picture$height - native$width / native$height)) < 1e-9,
    "A picture of the knockdown schematic is missing from data/artwork/instruments" =
      all(file.exists(picture$path)),
    "The knockdown schematic prints the arm it reports under another name" =
      !any(text$label == numbers$arm_ordered),
    "The knockdown schematic prints an arm name" =
      !any(text$label %in% c(ekds_wells()$arms, numbers$arm_reported)),
    "Text of the knockdown schematic runs past its page" =
      all(text$x >= page[1L] & text$right <= right) &&
      all(text$top >= page[2L] & text$bottom <= bottom),
    "A picture of the knockdown schematic runs past its page" = all(picture$x >= page[1L] &
      picture$y >= page[2L] & picture$x + picture$width <= right &
      picture$y + picture$height <= bottom),
    "Two labels of the knockdown schematic have run into each other" = all(apart),
    "The knockdown schematic does not draw one arrow to each read-out" =
      setequal(stats::na.omit(arrows$readout), c("lipidomics", "RNA-seq")),
    "The knockdown schematic does not flow to the right" = all(arrows$xend > arrows$x),
    "The knockdown schematic's split does not send one read-out up and the other down" = {
      split <- arrows[!is.na(arrows$readout), ]
      up <- split[split$readout == "lipidomics", ]
      down <- split[split$readout == "RNA-seq", ]
      up$yend < up$y && down$yend > down$y
    },
    "A read-out of the knockdown schematic is no longer labelled under its own instrument" = {
      ms <- picture[picture$file == "fig3h_lipidomics.png", ]
      sq <- picture[picture$file == "fig3d_sequencer.png", ]
      lip <- text[text$label == "lipidomics", ]
      rna <- text[text$label == "RNA-seq", ]
      lip$top > ms$y + ms$height && rna$top > sq$y + sq$height
    },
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
    msp_arrow_pt(arrows$x, arrows$y, arrows$xend, arrows$yend, EKDS_ARROW_PT, EKDS_HEAD_PT),
    list(msp_text_pt(text$x, text$baseline, text$label, EKDS_TEXT_PT, hjust = 0)))
  # Transparent, so that nothing beside the panel is covered by its page.
  msp_artboard_panel(unname(layers), list(numbers = numbers, text = text), page,
    bg = "transparent")
}

## ---- run --------------------------------------------------------------------

ekds_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: enzyme_knockdown_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  numbers <- ekds_numbers()
  panel <- ekds_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3C"), panel$width, panel$height,
    panel$bg)
  message(sprintf("Figure3C  %.2f x %.2f mm (%g x %g pt); %d arms, %d wells, %d libraries, %d lipids",
    panel$width, panel$height, EKDS_PAGE[3L], EKDS_PAGE[4L], numbers$arms, numbers$total_wells,
    numbers$rna_libraries, numbers$lipids))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) ekds_run()
