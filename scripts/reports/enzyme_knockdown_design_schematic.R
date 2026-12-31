# old Figure 3D: the CSB334 enzyme-knockdown design, drawn from the repository.
#
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R                 # to results/figure_panels/orphaned_panels/
#   Rscript scripts/reports/enzyme_knockdown_design_schematic.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. One preparation of primary hepatocytes, one perturbation, two read-outs: siRNA
# transfection against five lipid enzymes and a negative control, read out 48 h later by lipidomics and
# by RNA-seq on the same wells (README.md of the CSB334 delivery, and the old Figure 3D legend).
#
# THE NAMES. The arms are not printed; the legend and the panels beside it name the enzymes. That the
# Elovl1 siRNA leaves Elovl1 at a quarter of control is recomputed from elovl_arm_depletion.csv on
# every run.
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
# GEOMETRY. The panel is the sibling of Figure 3H, the lipid treatment (James, 30 December 2026: "make D
# format-wise more like 4H"). Both are fig3d_flow_panel() of
# scripts/reports/hepatocyte_perturbation_design_schematic.R - one page, one type size, one set of
# pictograms and arrows - and differ only in the treatment line and the icons beside the cells.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
source("scripts/reports/hepatocyte_perturbation_design_schematic.R")  # fig3d_flow_panel and the siRNA duplex icon

# One siRNA duplex on either side of the hepatocytes: the left edge and the width of its ink, and the
# height of its middle, which is that of the cells.
EKDS_DUPLEX <- data.frame(left = c(1.4, 44.1), middle = c(58.6, 58.6))
EKDS_DUPLEX_WIDTH <- 14.5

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

ekds_panel <- function(numbers) {
  shape <- FIG3D_SIRNA_SHAPE
  unit <- EKDS_DUPLEX_WIDTH / (max(shape$xend) - min(shape$x))
  at <- data.frame(x = EKDS_DUPLEX$left - min(shape$x) * unit,
    y = EKDS_DUPLEX$middle - mean(range(shape$y, shape$yend)) * unit)
  icons <- unlist(lapply(seq_len(nrow(at)), function(i) fig3d_sirna_layers(at[i, ], unit)), recursive = FALSE)
  fig3d_flow_panel("siRNA transfection", "48 h", icons, numbers)
}

## ---- run --------------------------------------------------------------------

ekds_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: enzyme_knockdown_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/orphaned_panels"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  numbers <- ekds_numbers()
  panel <- ekds_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "old_Figure3D"), panel$width, panel$height,
    panel$bg)
  message(sprintf("old_Figure3D  %.2f x %.2f mm (%g x %g pt); %d arms, %d wells, %d libraries, %d lipids",
    panel$width, panel$height, FIG3D_FLOW_PAGE[3L], FIG3D_FLOW_PAGE[4L], numbers$arms, numbers$total_wells,
    numbers$rna_libraries, numbers$lipids))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) ekds_run()
