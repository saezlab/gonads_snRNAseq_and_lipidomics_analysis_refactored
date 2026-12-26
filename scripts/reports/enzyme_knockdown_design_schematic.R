# Figure 3D: the CSB334 enzyme-knockdown design, drawn from the repository.
#
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. One preparation of primary hepatocytes, one perturbation, two read-outs: siRNA
# transfection against five lipid enzymes and a negative control, read out by lipidomics and by
# RNA-seq on the same wells. The panel flows top to bottom - isolation, transfection, then the split
# into the two read-outs - so that it stands as a tall column beside the two result panels of its row.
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
# GEOMETRY. The page is 118 x 212 pt and every element is placed in absolute page points, measured
# from the panel's own top left corner. The pictograms, the siRNA duplex icon, the 8 pt type, the
# 0.3 pt arrow shafts and the 2.99 pt arrowheads are those of the sibling schematic
# scripts/reports/figure_4d_design_schematic.R, which this script sources rather than copies, so the
# two panels cannot drift apart. Each pictogram is asserted to keep that panel's own aspect ratio.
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
EKDS_PAGE <- c(0, 0, 118, 212)
EKDS_MID <- 59                        # the column the flow runs down

# The stage labels, by baseline, centred on the column.
EKDS_STAGE <- data.frame(
  label = c("1\u02da hepatocyte", "isolation", "siRNA", "transfection"),
  baseline = c(19.0, 28.6, 83.0, 92.6), stringsAsFactors = FALSE)

# Pictures by the top left corner and size, every one at the sibling panel's own aspect ratio.
# The two read-out pictures are mirrored about EKDS_MID: the sequencer's centre sits 31.096 pt
# right of the column, as far as the lipidomics picture's centre sits left of it.
EKDS_PICTURES <- data.frame(
  file = c("fig3d_perfusion.png", "fig3d_plate.png", rep("fig3d_hepatocyte.png", 3L),
    "fig3h_lipidomics.png", "fig3d_sequencer.png"),
  x = c(47.483, 49.509, 46.400, 53.876, 59.596, 17.000, 81.584),
  y = c(33.000, 97.000, 132.326, 137.895, 132.000, 170.000, 169.300),
  width = c(23.034, 18.982, 12.035, 12.035, 12.035, 21.807, 17.024),
  height = c(17.707, 15.094, 11.796, 11.796, 11.796, 16.087, 17.450), stringsAsFactors = FALSE)

# The two duplexes flank the plate, on its vertical centre: the siRNA going into the wells.
EKDS_SIRNA_AT <- data.frame(x = c(27.100, 72.500), y = c(103.100, 103.100))

# Down the column, then the split. x, y -> xend, yend, tip at the end. The two arms of the split
# are mirrored about EKDS_MID, so each tip sits the same distance inboard of its own read-out.
EKDS_ARROWS <- data.frame(
  readout = c(NA, NA, "lipidomics", "RNA-seq"),
  x    = c(EKDS_MID, EKDS_MID, EKDS_MID - 2, EKDS_MID + 2),
  y    = c(54.0, 115.5, 153.0, 153.0),
  xend = c(EKDS_MID, EKDS_MID, 32.0, 86.0),
  yend = c(68.0, 129.5, 167.0, 167.0), stringsAsFactors = FALSE)

# The read-out labels, centred under their own picture.
EKDS_READOUT <- data.frame(
  label = c("lipidomics", "RNA-seq"), centre = c(27.904, 90.096), baseline = c(198.0, 198.0),
  stringsAsFactors = FALSE)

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

ekds_panel <- function(numbers) {
  stage <- EKDS_STAGE
  stage$width <- vapply(stage$label, msp_width_pt, numeric(1L), size = EKDS_TEXT_PT)
  stage$x <- EKDS_MID - stage$width / 2
  readout <- EKDS_READOUT
  readout$width <- vapply(readout$label, msp_width_pt, numeric(1L), size = EKDS_TEXT_PT)
  readout$x <- readout$centre - readout$width / 2
  text <- rbind(stage[c("label", "x", "baseline", "width")],
                readout[c("label", "x", "baseline", "width")])
  text$right <- text$x + text$width

  picture <- EKDS_PICTURES
  picture$path <- file.path("data/artwork/instruments", picture$file)
  # Every picture must keep the sibling panel's own aspect ratio: these are photographs.
  native <- FIG3D_PICTURES[match(picture$file, FIG3D_PICTURES$file), ]
  right <- EKDS_PAGE[1L] + EKDS_PAGE[3L]
  bottom <- EKDS_PAGE[2L] + EKDS_PAGE[4L]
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
      all(text$x >= EKDS_PAGE[1L] & text$right <= right) &&
      all(text$baseline - .716 * EKDS_TEXT_PT >= EKDS_PAGE[2L] &
          text$baseline + .212 * EKDS_TEXT_PT <= bottom),
    "A picture of the knockdown schematic runs past its page" = all(picture$x >= EKDS_PAGE[1L] &
      picture$y >= EKDS_PAGE[2L] & picture$x + picture$width <= right &
      picture$y + picture$height <= bottom),
    "The knockdown schematic does not draw one arrow to each read-out" =
      setequal(stats::na.omit(EKDS_ARROWS$readout), c("lipidomics", "RNA-seq")),
    "The knockdown schematic does not flow downwards" = all(EKDS_ARROWS$yend > EKDS_ARROWS$y),
    "The two arms of the knockdown schematic's split are not mirrored about its column" = {
      split <- EKDS_ARROWS[!is.na(EKDS_ARROWS$readout), ]
      left <- split[split$readout == "lipidomics", ]
      rgt <- split[split$readout == "RNA-seq", ]
      max(abs(c(left$x + rgt$x, left$xend + rgt$xend) - 2 * EKDS_MID)) < 1e-9 &&
        isTRUE(all.equal(c(left$y, left$yend), c(rgt$y, rgt$yend)))
    },
    "A read-out of the knockdown schematic is not mirrored about its column" =
      abs(sum(EKDS_READOUT$centre) - 2 * EKDS_MID) < 1e-3,
    "The knockdown schematic draws a lipid-treatment branch" =
      !any(grepl("lipid", setdiff(text$label, "lipidomics"), ignore.case = TRUE)))

  layers <- c(
    lapply(seq_len(nrow(picture)), function(i)
      msp_picture_pt(picture$path[i], picture$x[i], picture$y[i], picture$width[i],
        picture$height[i])),
    unlist(lapply(seq_len(nrow(EKDS_SIRNA_AT)), function(i) fig3d_sirna_layers(EKDS_SIRNA_AT[i, ])),
      recursive = FALSE),
    msp_arrow_pt(EKDS_ARROWS$x, EKDS_ARROWS$y, EKDS_ARROWS$xend, EKDS_ARROWS$yend,
      EKDS_ARROW_PT, EKDS_HEAD_PT),
    list(msp_text_pt(text$x, text$baseline, text$label, EKDS_TEXT_PT, hjust = 0)))
  # Transparent, so that nothing beside the panel is covered by its page.
  msp_artboard_panel(unname(layers), list(numbers = numbers, text = text), EKDS_PAGE,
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
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3D"), panel$width, panel$height,
    panel$bg)
  message(sprintf("Figure3D  %.2f x %.2f mm (%g x %g pt); %d arms, %d wells, %d libraries, %d lipids",
    panel$width, panel$height, EKDS_PAGE[3L], EKDS_PAGE[4L], numbers$arms, numbers$total_wells,
    numbers$rna_libraries, numbers$lipids))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) ekds_run()
