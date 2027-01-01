# Figure 3D: the design of the Cyp2c38 heterozygous knockout cohort. Two-by-two grid of livers (columns sex, rows
# genotype) and one forked arrow into the two read-outs. Lying flat, it was Figure 3I until 30 December 2026; it
# came back upright on 1 January 2027 as Figure 3D, beside the protein (3E) and lipid (3F, 3G) panels of the same mice.
#
#   Rscript scripts/reports/cyp2c38_hetko_design_schematic.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/cyp2c38_hetko_design_schematic.R --output=DIR    # to a scratch directory
#
# The group sizes are counted on every run from the CSB327 delivery rosters of both read-outs, which have to agree
# mouse for mouse before anything is drawn. They are kept in the panel's source data and are not drawn; the legend
# gives them. The two instrument pictures are drawings of particular machines (support/artwork/instruments).
#
# The page is transparent, 91 x 135 pt, and the coordinates below are points from its top left corner. All three
# vertical lines of the arrow stand a multiple of 0.72 pt apart, and main_figure_layout.csv puts the page where they
# and the bar fall on the line grid of tests/test_figure_3_page.py.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
# FEMALE, MALE, s10_liver() and s10_rect(). pnpla3_hetko_design already redraws the paper's liver icon (itself
# copied from sdp_shapes in scripts/reports/cf453_study_design_panel.R, which ends in its own run call
# and cannot be sourced); that file guards its own run behind sys.nframe(), so it can be sourced and the
# liver stays in one place rather than being copied a third time.
source("scripts/reports/pnpla3_and_lipid_treatment_design_schematics.R")

HETKO_PAGE <- c(91, 135)
HETKO_ARROW_PT <- .4            # the paper's one connector weight
HETKO_HEAD_PT <- 3.2            # arrowhead side = msp_page_arrow()'s head
HETKO_RULE_PT <- .2             # cell rule
HETKO_LIVER_WIDTH <- 17.68
HETKO_PITCH <- 34.56            # from column to column, 48 x 0.72 pt
HETKO_CELL <- c(33.44, 27)
HETKO_COL_X <- c(female = 10.64, male = 10.64 + HETKO_PITCH)   # left edge of each column
HETKO_ROW_Y <- c(`+/+` = 27, `+/-` = 55.1)                     # top edge of each row
HETKO_HEADING <- c("IN VIVO CYP2C38", "KNOCKOUT")              # two lines (James, 1 January 2027)
HETKO_WORD_OUT <- 1.2           # each read-out word stands this far outside its arrow, so the two keep a space
HETKO_PICTURES <- data.frame(file = c("lipidomics.png", "proteomics.png"), readout = c("lipidomics", "proteomics"),
  width = c(21.60, 11.31), height = c(15.72, 16.68), stringsAsFactors = FALSE)
stopifnot("A hetKO design instrument picture is missing from support/artwork/instruments" =
  all(file.exists(file.path("support/artwork/instruments", HETKO_PICTURES$file))))

# The CSB327 Cyp2c38 heterozygous knockout cohort. Both read-outs drawn in the panel were run on the same
# animals, so both rosters are read and required to agree: the lipidomics delivery's own sample list and
# the proteomics sample sheet, which uses the same sample names. A mouse that reached one assay and
# not the other, or a regrouped animal, stops the panel instead of being drawn as a group it is not in.
hetko_cohort <- function(lipidomics = paste0("data/metabolomics/cyp2c38ko_liver_20260609/",
                           "cyp2c38ko_liver_20260609_samples.csv"),
                         proteomics = "data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv") {
  lip <- utils::read.csv(lipidomics, stringsAsFactors = FALSE)
  pro <- utils::read.csv(proteomics, stringsAsFactors = FALSE)
  msp_require(lip, c("column", "sample_id", "class"), "sample_id")
  msp_require(pro, c("mouse_id", "sex", "genotype", "group", "sample_id"), "mouse_id")
  groups <- c("F-Ctrl", "F-KO", "M-Ctrl", "M-KO")
  lip$class <- factor(lip$class, groups)
  # The proteomics key writes the same four groups with an underscore; map it onto the lipidomics labels
  # rather than trusting either spelling, so a renamed group fails the comparison below.
  pro$class <- factor(paste0(pro$sex, "-", c(WT = "Ctrl", KO = "KO")[pro$genotype]), groups)
  paired <- merge(lip[c("sample_id", "class")], pro[c("sample_id", "class")],
    by = "sample_id", suffixes = c("_lipid", "_protein"))
  n <- table(lip$class)
  stopifnot(
    "The hetKO design is drawn for the four delivered Cyp2c38 groups" =
      !anyNA(lip$class) && !anyNA(pro$class) && all(n > 0L),
    "the Cyp2c38 hetKO design's lipidomics and proteomics deliveries are the same 32 mice" =
      nrow(lip) == 32L && nrow(pro) == 32L && nrow(paired) == 32L,
    "Every hetKO design mouse is in the same group in both deliveries" =
      identical(as.character(paired$class_lipid), as.character(paired$class_protein)),
    "the Cyp2c38 hetKO design's controls and heterozygotes are both present in both sexes" =
      all(table(lip$class) >= 5L))
  design <- data.frame(group = groups, sex = c("female", "female", "male", "male"),
    genotype = c("+/+", "+/-", "+/+", "+/-"), mice = as.integer(n[groups]),
    stringsAsFactors = FALSE)
  design$colour <- c(female = FEMALE, male = MALE)[design$sex]
  design
}

hetko_design_panel <- function(design) {
  design$left <- HETKO_COL_X[design$sex]
  design$top <- HETKO_ROW_Y[design$genotype]
  middle <- HETKO_COL_X + HETKO_CELL[1L] / 2
  stem <- mean(middle)
  foot <- max(HETKO_ROW_Y) + HETKO_CELL[2L]
  bar <- foot + 9
  tip <- bar + 11
  picture <- HETKO_PICTURES
  picture$x <- unname(middle[c("female", "male")])
  base <- tip + 3 + max(picture$height)
  heading <- max(vapply(HETKO_HEADING, msp_width_pt, numeric(1L), 9, "bold"))
  words <- vapply(picture$readout, msp_width_pt, numeric(1L), 7)
  stopifnot("The two read-out words of Figure 3D touch" = HETKO_PITCH + 2 * HETKO_WORD_OUT - sum(words) / 2 > 3,
    "Figure 3D runs past its page" = stem - heading / 2 > 0 && stem + heading / 2 < HETKO_PAGE[1L] && base + 11 < HETKO_PAGE[2L])
  layers <- c(
    list(msp_text_pt(rep(stem, 2L), 8.5 + 11 * 0:1, HETKO_HEADING, 9, fontface = "bold")),
    lapply(seq_len(nrow(design)), function(i)
      s10_rect(design$left[i], design$top[i], HETKO_CELL[1L], HETKO_CELL[2L], line = HETKO_RULE_PT)),
    unlist(lapply(seq_len(nrow(design)), function(i)
      s10_liver(design$left[i] + HETKO_CELL[1L] / 2, design$top[i] + 17.6, HETKO_LIVER_WIDTH, design$colour[i])), recursive = FALSE),
    list(msp_text_pt(design$left + HETKO_CELL[1L] / 2, design$top + 8.4, sub("-", "\u2212", design$genotype, fixed = TRUE), 7),
      msp_line_pt(stem, foot + 2.8, stem, bar, HETKO_ARROW_PT),
      msp_line_pt(middle[[1L]] - .2, bar, middle[[2L]] + .2, bar, HETKO_ARROW_PT),
      msp_arrow_pt(unname(middle), rep(bar, 2L), unname(middle), rep(tip, 2L), HETKO_ARROW_PT, HETKO_HEAD_PT),
      msp_text_pt(picture$x + c(-HETKO_WORD_OUT, HETKO_WORD_OUT), base + 8.5, picture$readout, 7)),
    lapply(seq_len(nrow(picture)), function(i) msp_picture_pt(file.path("support/artwork/instruments", picture$file[i]),
      picture$x[i] - picture$width[i] / 2, base - picture$height[i], picture$width[i], picture$height[i])))
  msp_artboard_panel(layers, list(groups = design), c(0, 0, HETKO_PAGE), bg = "transparent")
}

hetko_design_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: cyp2c38_hetko_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  design <- hetko_cohort()
  panel <- hetko_design_panel(design)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3D"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure3D  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height, HETKO_PAGE[1L], HETKO_PAGE[2L]))
  print(design)
  invisible(panel)
}

if (sys.nframe() == 0L) hetko_design_run()
