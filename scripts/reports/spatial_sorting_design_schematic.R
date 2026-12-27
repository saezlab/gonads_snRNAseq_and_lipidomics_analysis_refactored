# Figure 6I: the spatial sorting approach behind the sorted-hepatocyte fractions, drawn top to bottom.
#
#   Rscript scripts/reports/spatial_sorting_design_schematic.R                 # to results/figure_panels/Figure6/
#   Rscript scripts/reports/spatial_sorting_design_schematic.R --output=DIR    # to a scratch directory
#
# The three plots of Figure 6's bottom row are read against one experiment that the figure never showed:
# hepatocytes of a wild-type liver separated by zone and measured as two fractions of each mouse. This
# panel is that experiment, as a cartoon, in the column form the design schematics of this paper use.
#
# It is a schematic, so it is drawn rather than fitted, but the cohort it depicts is counted from the
# repository on every run, not written here: the lipidomics sample sheet of the sorted-hepatocyte
# experiment supplies the mice, their gonadal sexes and the two fractions of each. NO NUMBER IS PRINTED
# on the page - the n belongs in the legend, as it does in Figures 3C and 5G - but a delivery that is no
# longer ten mice in two fractions, balanced between the sexes, fails in sorting_design_cohort() below.
#
# The lobule slice is msp_lobule_wedge(), the cartoon Figures 5A, 5C, 6A, 6D and 7F all carry, laid on
# its side with the central vein at the left. Its two zones keep the greys that named the zones of the
# chain-length panel of this row until 27 December 2026, when that panel took the four sex x zonation
# colours and no longer needed a zone-only pair; the two fractions below the arrow carry the same two
# greys, so the colour says which end of the lobule a fraction came from.
#
# Everything is placed in absolute page points from the top left corner, x right and y down, as
# Illustrator shows them. Hard-coded coordinates are correct here, not a smell.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")   # msp_page, msp_page_text, msp_page_arrow, msp_lobule_wedge

# The sorted-hepatocyte lipidomics delivery: one pericentral-enriched and one periportal-enriched
# fraction of each mouse. Read for its roster alone; the measurements are Figure 6J's business.
SSD_SAMPLES <- paste0("data/metabolomics/sorted_hepatocytes_exp1_20261106/",
  "sorted_hepatocytes_exp1_20261106_samples.csv")
SSD_PAGE_PT <- c(width = 78, height = 175)   # the Fig6I row of results/figure_panels/main_figure_layout.csv
SSD_ZONE_GREYS <- c(PC = "grey25", PP = "grey62")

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

# The column, in page points. Each stage is given its own band so that a change to one does not push
# another off the page; the bands are checked against the page below rather than trusted.
SSD_LAYOUT <- list(
  heading = c(x = 39, baseline = 14),
  wedge = c(left = 6, top = 20, length = 66, width = 21),
  first_arrow = c(x = 39, from = 50, to = 72),
  method = c(x = 39, baseline = 85),
  fractions = c(left = 22, right = 56, centre_y = 112, radius = 11),
  second_arrow = c(x = 39, from = 130, to = 152),
  readout = c(x = 39, baseline = 166))

sorting_design_panel <- function(cohort) {
  at <- SSD_LAYOUT
  type <- MSP_TEXT_PT[1L]
  # A filled disc for each enriched fraction, with its zone named inside it in white, as the zones of
  # the lobule slice above are named. Arial capitals are .716 of the type size tall, so a baseline
  # .358 of it below the centre puts them on the middle of the disc.
  disc <- function(x, zone) list(
    grid::circleGrob(msp_x(x), msp_y(at$fractions[["centre_y"]]), grid::unit(at$fractions[["radius"]], "bigpts"),
      gp = grid::gpar(fill = SSD_ZONE_GREYS[[zone]], col = NA)),
    msp_page_text(zone, x, at$fractions[["centre_y"]] + .358 * type, size = type, colour = "white", hjust = .5))
  furniture <- c(
    list(msp_page_text("Wild-type liver", at$heading[["x"]], at$heading[["baseline"]], size = type, hjust = .5),
      msp_lobule_wedge(at$wedge[["left"]], at$wedge[["top"]], at$wedge[["length"]], at$wedge[["width"]],
        SSD_ZONE_GREYS, towards = "right", long_side = "top", label_size = type),
      msp_page_arrow(rep(at$first_arrow[["x"]], 2L), at$first_arrow[c("from", "to")]),
      msp_page_text("Magnetic sorting", at$method[["x"]], at$method[["baseline"]], size = type, hjust = .5)),
    disc(at$fractions[["left"]], "PC"), disc(at$fractions[["right"]], "PP"),
    list(msp_page_arrow(rep(at$second_arrow[["x"]], 2L), at$second_arrow[c("from", "to")]),
      msp_page_text("Lipidomics", at$readout[["x"]], at$readout[["baseline"]], size = type, hjust = .5)))
  # Every drawn element inside the page, the stages in order down it, and the two discs clear of each
  # other: a wider label or a taller stage fails here instead of printing over its neighbour.
  width <- SSD_PAGE_PT[["width"]]
  widest <- max(vapply(c("Wild-type liver", "Magnetic sorting", "Lipidomics"), function(label)
    msp_width_pt(label, type), numeric(1L)))
  stopifnot("A label of Figure 6I is wider than its page" = widest <= width,
    "The lobule slice of Figure 6I runs off its page" =
      at$wedge[["left"]] >= 5 && at$wedge[["left"]] + at$wedge[["length"]] <= width - 5,
    "The stages of Figure 6I are no longer in order down the page" =
      at$heading[["baseline"]] < at$wedge[["top"]] &&
      at$wedge[["top"]] + at$wedge[["width"]] < at$first_arrow[["from"]] &&
      at$first_arrow[["to"]] < at$method[["baseline"]] &&
      at$method[["baseline"]] < at$fractions[["centre_y"]] - at$fractions[["radius"]] &&
      at$fractions[["centre_y"]] + at$fractions[["radius"]] < at$second_arrow[["from"]] &&
      at$second_arrow[["to"]] < at$readout[["baseline"]] &&
      at$readout[["baseline"]] + .3 * type <= SSD_PAGE_PT[["height"]],
    "The two fractions of Figure 6I overlap" =
      at$fractions[["right"]] - at$fractions[["left"]] > 2 * at$fractions[["radius"]],
    "A fraction of Figure 6I runs off its page" =
      at$fractions[["left"]] - at$fractions[["radius"]] >= 5 &&
      at$fractions[["right"]] + at$fractions[["radius"]] <= width - 5)
  msp_panel(msp_page(width, SSD_PAGE_PT[["height"]], furniture), list(cohort = cohort),
    msp_page_mm(width), msp_page_mm(SSD_PAGE_PT[["height"]]), bg = "transparent")
}

ssd_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: spatial_sorting_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure6"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  cohort <- sorting_design_cohort()
  panel <- sorting_design_panel(cohort)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure6I"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure6I  %g x %g pt; %d mice, %d per gonadal sex, %d fractions each (%s)",
    SSD_PAGE_PT[["width"]], SSD_PAGE_PT[["height"]], cohort$mice, cohort$per_sex,
    cohort$fractions_per_mouse, cohort$zones))
  invisible(panel)
}

if (sys.nframe() == 0L) ssd_run()
