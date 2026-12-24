# Figure 3H: the Cyp2c38 heterozygous knockout study design, drawn from the repository.
#
#   Rscript scripts/reports/figure_3h_design_schematic.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/figure_3h_design_schematic.R --output=DIR    # to a scratch directory
#
# 3H was one of the last hand-made panels of Figure 3. It is a two-by-two design grid of livers with the
# two read-outs beside it, and a schematic made of boxes, text, arrows and the paper's own liver icon is
# exactly what a script can draw, so the paper's hard rule applies to it like any other panel: derived
# from scripts and data here, written to results/figure_panels/, linked into Illustrator and never
# embedded (James, 23 December 2026). Nothing below is traced from the artwork except geometry; the four
# group sizes are recomputed on every run and asserted before they are drawn.
#
#   8 / 8 / 7 / 9 mice   F-Ctrl, F-KO, M-Ctrl, M-KO, counted from the CSB327 delivery rosters of both
#                        read-outs, which have to agree mouse for mouse before anything is drawn
#
# The artwork printed no n at all: it showed four livers labelled +/+ and +/-. The counts are the one
# thing the panel was missing and the one thing the repository can supply, so each cell now carries its
# own n, as the sibling panel Figure S10B does.
#
# GEOMETRY, measured from FCGL_Fig3.ai (24 December 2026). The artwork is a PDF whose page is the
# artboard, so the Illustrator positions are the page's own and every coordinate below is an artboard
# point, directly comparable with the .ai. Hard-coded coordinates are correct here, not a smell.
#
# TYPE SIZE, and why the panel does NOT grow. Unlike Figures 1I and 2H, nothing in 3H is set under the
# paper's floor: the title is 9 pt, the read-out words 8 pt and the genotype labels 7 pt, and MSP_TEXT_PT
# is c(7, 9). The schematic is therefore drawn at the artwork's own size, the link page keeps the
# artwork's coordinates and James places it at 100% without resizing anything.
#
# WHAT IS NOT DRAWN, and why. Two stock photographs of mass spectrometers sit beside the read-out words,
# one above "lipidomics" (x 138.08-160.04, y 477.92-494.12 on the artboard) and one below "proteomics"
# (x 142.28-156.68, y 529.16-550.40). They are pictures of particular instruments with no outline in this
# repository, and drawing them with the repository's own LC-MS icon would name the wrong machine, so they
# are left out and the page is TRANSPARENT: both pictures stay where they are in Illustrator and show
# through the link. They, and the panel letter, are the only manual parts of Figure 3H.
#
# TWO DEPARTURES FROM THE ARTWORK, both deliberate and both reported to James on 24 December 2026:
#   1. The livers are 15.6 pt wide on a centre 3.05 pt higher than the artwork's 17.68 pt livers, which
#      is the room the new "n = " line in each cell takes. Nothing else in the grid moves.
#   2. "proteomics" sits 1.663 pt below its arrow tip, the offset the artwork gives "lipidomics". In the
#      artwork it sits 4.564 pt below its own tip, so the two read-out words were not set alike.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
# FEMALE, MALE, s10_liver() and s10_rect(). Figure S10B already redraws the paper's liver icon (itself
# copied from sdp_shapes in scripts/reports/cf453_study_design_panel.R, which ends in its own run call
# and cannot be sourced); that file guards its own run behind sys.nframe(), so it can be sourced and the
# liver stays in one place rather than being copied a third time.
source("scripts/reports/figure_s10_design_schematics.R")

FIG3H_TITLE_PT <- 9             # "Cyp2c38 hetKO", measured in FCGL_Fig3.ai
FIG3H_READOUT_PT <- 8           # "lipidomics", "proteomics"
FIG3H_CELL_PT <- 7              # "+/+", "+/-" and the new "n = " line
FIG3H_RULE_PT <- .2             # cell rule, measured in FCGL_Fig3.ai
FIG3H_ARROW_PT <- .3            # arrow shaft, measured in FCGL_Fig3.ai
FIG3H_HEAD_PT <- 2.99           # arrowhead side, from the head corners in FCGL_Fig3.ai

# The link's rectangle on the FCGL_Fig3.ai artboard: left, top, width and height in points, width and
# height whole because cairo cuts a page down to whole points. Everything drawn below is placed in the
# artboard's own coordinates inside it, so each number can be compared with the .ai directly.
FIG3H_PAGE <- c(41, 477.8, 132, 68)

## ---- the cohort, and what must still be true of it --------------------------

# The CSB327 Cyp2c38 heterozygous knockout cohort. Both read-outs drawn in the panel were run on the same
# animals, so both rosters are read and required to agree: the lipidomics delivery's own sample list and
# the proteomics sample key, which carries each mouse's lipidomics id. A mouse that reached one assay and
# not the other, or a regrouped animal, stops the panel instead of being drawn as a group it is not in.
fig3h_cohort <- function(lipidomics = paste0("data/lipidomics/cyp2c38ko_liver_20260609/",
                           "cyp2c38ko_liver_20260609_samples.csv"),
                         proteomics = "data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv") {
  lip <- utils::read.csv(lipidomics, stringsAsFactors = FALSE)
  pro <- utils::read.csv(proteomics, stringsAsFactors = FALSE)
  msp_require(lip, c("column", "sample_id", "class"), "sample_id")
  msp_require(pro, c("mouse_id", "sex", "genotype", "group", "lipidomics_sample_id"), "mouse_id")
  groups <- c("F-Ctrl", "F-KO", "M-Ctrl", "M-KO")
  lip$class <- factor(lip$class, groups)
  # The proteomics key writes the same four groups with an underscore; map it onto the lipidomics labels
  # rather than trusting either spelling, so a renamed group fails the comparison below.
  pro$class <- factor(paste0(pro$sex, "-", c(WT = "Ctrl", KO = "KO")[pro$genotype]), groups)
  paired <- merge(lip[c("sample_id", "class")], pro[c("lipidomics_sample_id", "class")],
    by.x = "sample_id", by.y = "lipidomics_sample_id", suffixes = c("_lipid", "_protein"))
  n <- table(lip$class)
  stopifnot(
    "Figure 3H is drawn for the four delivered Cyp2c38 groups" =
      !anyNA(lip$class) && !anyNA(pro$class) && all(n > 0L),
    "Figure 3H's lipidomics and proteomics deliveries are the same 32 mice" =
      nrow(lip) == 32L && nrow(pro) == 32L && nrow(paired) == 32L,
    "Every Figure 3H mouse is in the same group in both deliveries" =
      identical(as.character(paired$class_lipid), as.character(paired$class_protein)),
    "Figure 3H's controls and heterozygotes are both present in both sexes" =
      all(table(lip$class) >= 5L))
  design <- data.frame(group = groups, sex = c("female", "female", "male", "male"),
    genotype = c("+/+", "+/-", "+/+", "+/-"), mice = as.integer(n[groups]),
    stringsAsFactors = FALSE)
  design$colour <- c(female = FEMALE, male = MALE)[design$sex]
  design
}

## ---- the drawing ------------------------------------------------------------

# The grid, in artboard points from FCGL_Fig3.ai. Columns are the sex (the left liver is red, the right
# blue), rows the genotype, which is why the cell is keyed on both.
FIG3H_COL_X <- c(female = 48.639, male = 76.843)       # left edge of each column
FIG3H_ROW_Y <- c(`+/+` = 494.107, `+/-` = 519.101)     # top edge of each row
FIG3H_CELL <- c(width = 27.109, height = 23.923)
FIG3H_GENOTYPE_DROP <- 6.493    # cell top to the genotype baseline, measured in FCGL_Fig3.ai
FIG3H_N_RISE <- 1.630           # cell bottom to the new "n = " baseline
FIG3H_LIVER_WIDTH <- 15.6       # the artwork's liver is 17.68 pt; see the note at the head of the file

FIG3H_TITLE <- c(x = 43.058, baseline = 486.588)
# The two arrows, start and tip, measured in FCGL_Fig3.ai; the read-out word sits FIG3H_LABEL_DROP below
# its own tip, the offset the artwork gives the upper one.
FIG3H_ARROWS <- data.frame(readout = c("lipidomics", "proteomics"), x = 106.712,
  y = c(506.539, 516.074), xend = 127.331, yend = c(502.997, 519.616), stringsAsFactors = FALSE)
FIG3H_LABEL_X <- 131.819
FIG3H_LABEL_DROP <- 1.663

fig3h_panel <- function(design) {
  cell <- expand.grid(genotype = names(FIG3H_ROW_Y), sex = names(FIG3H_COL_X),
    stringsAsFactors = FALSE)
  cell <- merge(cell, design, by = c("sex", "genotype"))
  cell$left <- FIG3H_COL_X[cell$sex]
  cell$top <- FIG3H_ROW_Y[cell$genotype]
  cell$centre <- cell$left + FIG3H_CELL[["width"]] / 2
  cell$genotype_baseline <- cell$top + FIG3H_GENOTYPE_DROP
  cell$n_baseline <- cell$top + FIG3H_CELL[["height"]] - FIG3H_N_RISE
  cell$n_label <- paste("n =", cell$mice)
  # The liver fills what is left between the two baselines, centred in it. s10_liver() draws the icon
  # 0.662 of its width tall, so the height follows from the width.
  liver_height <- .662 * FIG3H_LIVER_WIDTH
  cap <- function(pt) .716 * pt
  band <- c(max(cell$genotype_baseline - cell$top), min(cell$n_baseline - cell$top) - cap(FIG3H_CELL_PT))
  cell$liver_y <- cell$top + mean(band)

  label <- FIG3H_ARROWS
  label$baseline <- label$yend + FIG3H_LABEL_DROP
  label$width <- msp_width_pt(label$readout, FIG3H_READOUT_PT)
  title_width <- msp_width_pt("Cyp2c38 ", FIG3H_TITLE_PT, "bold.italic") +
    msp_width_pt("hetKO", FIG3H_TITLE_PT, "bold")

  # The drawing has to hold the numbers it is given, not the ones it was measured with: a two-digit n, a
  # renamed genotype or a longer gene name fails here instead of running over a cell rule in the artwork.
  right <- FIG3H_PAGE[1L] + FIG3H_PAGE[3L]
  bottom <- FIG3H_PAGE[2L] + FIG3H_PAGE[4L]
  stopifnot(
    "A Figure 3H cell label is wider than its cell" =
      all(c(msp_width_pt(cell$n_label, FIG3H_CELL_PT), msp_width_pt(cell$genotype, FIG3H_CELL_PT)) + 3 <=
        FIG3H_CELL[["width"]]),
    # Mirrors Figure 1I: every line has to sit inside the cell it belongs to, with room for the cap
    # height above its baseline, so a cell that outgrew its box stops here.
    "Figure 3H's text stays inside its own cell" =
      all(c(cell$genotype_baseline, cell$n_baseline) - cap(FIG3H_CELL_PT) > rep(cell$top, 2L) &
        c(cell$genotype_baseline, cell$n_baseline) < rep(cell$top + FIG3H_CELL[["height"]], 2L)),
    "A Figure 3H liver runs into a line of its own cell" =
      all(cell$liver_y - liver_height / 2 > cell$genotype_baseline) &&
      all(cell$liver_y + liver_height / 2 < cell$n_baseline - cap(FIG3H_CELL_PT)),
    # Mirrors Figure 1I's second assertion: the read-out words are set alike, each the same distance
    # below its own arrow tip, so the looser one of the artwork cannot come back unnoticed.
    "Figure 3H's read-out words are not set alike" =
      length(unique(round(label$baseline - label$yend, 4L))) == 1L,
    "Figure 3H's drawing runs past its page" =
      FIG3H_TITLE[["x"]] >= FIG3H_PAGE[1L] &&
      FIG3H_TITLE[["x"]] + title_width <= right && max(label$x + label$width) <= right &&
      max(FIG3H_LABEL_X + label$width) <= right &&
      FIG3H_TITLE[["baseline"]] - cap(FIG3H_TITLE_PT) >= FIG3H_PAGE[2L] &&
      max(cell$top) + FIG3H_CELL[["height"]] <= bottom)

  layers <- c(
    # "Cyp2c38 hetKO", the gene bold-italic as the artwork sets it. Two runs on one baseline rather than
    # plotmath, which Illustrator opens as loose pieces; the seam is measured so the pair reads as one
    # line whatever the gene name is.
    list(msp_text_pt(FIG3H_TITLE[["x"]], FIG3H_TITLE[["baseline"]], "Cyp2c38 ", FIG3H_TITLE_PT,
        hjust = 0, fontface = "bold.italic"),
      msp_text_pt(FIG3H_TITLE[["x"]] + msp_width_pt("Cyp2c38 ", FIG3H_TITLE_PT, "bold.italic"),
        FIG3H_TITLE[["baseline"]], "hetKO", FIG3H_TITLE_PT, hjust = 0, fontface = "bold")),
    lapply(seq_len(nrow(cell)), function(i)
      s10_rect(cell$left[i], cell$top[i], FIG3H_CELL[["width"]], FIG3H_CELL[["height"]],
        line = FIG3H_RULE_PT)),
    unlist(lapply(seq_len(nrow(cell)), function(i)
      s10_liver(cell$centre[i], cell$liver_y[i], FIG3H_LIVER_WIDTH, cell$colour[i])), recursive = FALSE),
    list(msp_text_pt(cell$centre, cell$genotype_baseline, cell$genotype, FIG3H_CELL_PT),
      msp_text_pt(cell$centre, cell$n_baseline, cell$n_label, FIG3H_CELL_PT)),
    list(msp_arrow_pt(label$x, label$y, label$xend, label$yend, FIG3H_ARROW_PT, FIG3H_HEAD_PT),
      msp_text_pt(FIG3H_LABEL_X, label$baseline, label$readout, FIG3H_READOUT_PT, hjust = 0)))
  # Transparent, so the two instrument photographs of the artwork keep showing through the link.
  msp_artboard_panel(layers, list(groups = design, cells = cell[c("group", "mice", "liver_y")]),
    FIG3H_PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fig3h_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_3h_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  design <- fig3h_cohort()
  panel <- fig3h_panel(design)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure3H"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure3H  %.2f x %.2f mm (%g x %g pt), top left %g, %g on the artboard",
    panel$width, panel$height, FIG3H_PAGE[3L], FIG3H_PAGE[4L], FIG3H_PAGE[1L], FIG3H_PAGE[2L]))
  print(design)
  invisible(panel)
}

if (sys.nframe() == 0L) fig3h_run()
