# The Cyp2c38 heterozygous knockout study design, drawn from the repository. It was Figure 4I and is in
# no figure since 30 December 2026; the design is described in the Figure 4 legend and the Methods.
#
#   Rscript scripts/reports/cyp2c38_hetko_design_schematic.R                 # to results/figure_panels/_candidates/
#   Rscript scripts/reports/cyp2c38_hetko_design_schematic.R --output=DIR    # to a scratch directory
#
# This panel was one of the last hand-made panels of Figure 3. It is a two-by-two design grid of livers with the
# two read-outs beside it, and a schematic made of boxes, text, arrows and the paper's own liver icon is
# exactly what a script can draw, so the paper's hard rule applies to it like any other panel: derived
# from scripts and data here, written to results/figure_panels/, linked into Illustrator and never
# embedded. Nothing below is traced from the artwork except geometry; the four
# group sizes are recomputed on every run and asserted before they are drawn.
#
#   8 / 8 / 7 / 9 mice   F-Ctrl, F-KO, M-Ctrl, M-KO, counted from the CSB327 delivery rosters of both
#                        read-outs, which have to agree mouse for mouse before anything is drawn
#
# The artwork printed no n at all: it showed four livers labelled +/+ and +/-. The n numbers are
# dropped and the livers moved down slightly to make space for the genotype symbols, which stay,
# so the panel is back to the artwork's four labelled livers. The counts are still
# recomputed and asserted on every run, and are kept in the panel's source data; they are simply not
# drawn, and the legend is where they belong. What was the one
# thing the panel was missing and the one thing the repository can supply, so each cell now carries its
# own n, as the sibling panel pnpla3_hetko_design does.
#
# GEOMETRY, measured from FCGL_Fig3.ai (24 December 2026). The artwork is a PDF whose page is the
# artboard, so the Illustrator positions are the page's own and every coordinate below is an artboard
# point, directly comparable with the .ai. Hard-coded coordinates are correct here, not a smell.
#
# TYPE SIZE, and why the panel does NOT grow. Unlike Figures 1I and 2H, nothing here is set under the
# paper's floor: the title is 9 pt, the read-out words 8 pt and the genotype labels 7 pt, and MSP_TEXT_PT
# is c(7, 9). The schematic is therefore drawn at the artwork's own size, the link page keeps the
# artwork's coordinates and it is placed at 100% without resizing anything.
#
# THE INSTRUMENT PICTURES ARE DRAWN HERE. Two instrument photographs sit beside the read-out words, one
# above "lipidomics" and one below "proteomics". They are pictures of particular machines that no script
# or data here can produce, and drawing them with the repository's own LC-MS icon would name the wrong
# machine, so until 25 December 2026 they were left out and the page was kept transparent on the
# assumption that both would keep showing through the link from Illustrator. They did not: they went the
# moment the artwork under the link was deleted. Since commit 7a02b17 the script places both itself with
# msp_picture_pt(), from the crops tracked in support/artwork/instruments/ (see FIG3I_PICTURES below). The
# page is still transparent, but nothing of the panel depends on that any more, and the panel letter is
# now its only manual part.
#
# TWO DEPARTURES FROM THE ARTWORK, both deliberate and both reported:
#   1. The livers are the artwork's own 17.68 pt again, centred in what is left of the cell below the
#      genotype label, which puts them 3.32 pt lower than when the n line was drawn. Nothing else moves.
#   2. "proteomics" sits 1.663 pt below its arrow tip, the offset the artwork gives "lipidomics". In the
#      artwork it sits 4.564 pt below its own tip, so the two read-out words were not set alike.
#
# WIDER AND SHORTER, 29 December 2026. James: "4I: to avoid having too much white space either side, you
# can make the panel wider, e.g. move the instrument cartoons to the right of the text or move the +/+ and
# +/- to the left of the livers (making the boxes wider and shorter accordingly)". Both moves are made,
# because the panel has to fill the column its row then shared with the protein panel and one of them alone does not reach:
#   - the genotype label now sits BESIDE its liver instead of above it, so each cell is 39 x 16.5 pt
#     rather than 27.109 x 23.923, and the grid is 79.1 pt wide and 34.1 pt tall instead of 55.3 x 48.9;
#   - the two instrument pictures now sit in a column to the RIGHT of "lipidomics" and "proteomics"
#     rather than above and below them, which is what takes 14 pt off the panel's height.
# The page is 184 x 54 pt instead of 132 x 68, drawn at that size and never scaled: every type size,
# rule weight, arrow and the liver icon itself are the ones measured off FCGL_Fig3.ai, and only the
# arrangement has changed. The panel's ink now spans 178.6 pt, the width of the column above it at the time.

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

FIG3I_TITLE_PT <- 9             # "Cyp2c38 hetKO", measured in FCGL_Fig3.ai
FIG3I_READOUT_PT <- 8           # "lipidomics", "proteomics"
FIG3I_CELL_PT <- 7              # "+/+", "+/-" and the new "n = " line
FIG3I_RULE_PT <- .2             # cell rule, measured in FCGL_Fig3.ai
FIG3I_ARROW_PT <- .4            # the paper's one connector weight (28 Dec 2026; was .3 in FCGL_Fig3.ai)
FIG3I_HEAD_PT <- 3.2            # arrowhead side = msp_page_arrow()'s head (was 2.99 in the artwork)

# The link's rectangle on the FCGL_Fig3.ai artboard: left, top, width and height in points, width and
# height whole because cairo cuts a page down to whole points. Everything drawn below is placed in the
# artboard's own coordinates inside it, so each number can be compared with the .ai directly.
# The page is 184 x 54 pt from 29 December 2026 (132 x 68 before): see WIDER AND SHORTER above. Its left
# and top are still the artwork's, so every coordinate below is still an artboard point; the panel's own
# place on the figure page is main_figure_layout.csv's, not this.
FIG3I_PAGE <- c(41, 477.8, 184, 54)

# The two instrument photographs: the mass spectrometer over "lipidomics" and the proteomics instrument under
# "proteomics": there is room in I for the lipidomics instrument above the word and the proteomics one below,
# both at panel D's size. The crops in support/artwork/instruments/ were cut
# from that artwork at 1200 dpi with transparency (pdftocairo -png -transp), so they carry no background.
#
# SIZE is taken from panel D, which is drawn by hand, rather than from the positions these two held in the old
# Figure 3 artwork. Measured off FCGL_Fig3.ai, D's mass spectrometer is 21.60 x 15.72 pt and its sequencer
# 15.96 x 16.68 pt; the lipidomics crop was already 21.96 x 16.20, so it is set to D's spectrometer exactly, and
# the proteomics crop is scaled to D's instrument height at its own aspect ratio. In the old artwork the
# proteomics instrument ran to y 550.4, four and a half points BELOW this panel's page, which is why it could
# never simply be copied across: it was drawn free of the link, and reproducing it in place would have forced the
# page taller and forced a re-placement.
FIG3I_D_INSTRUMENT_H <- 16.68   # the height of panel D's instruments, the size these must match
FIG3I_PICTURE_GAP <- 6.2        # from the right of the longer read-out word to the left of the pictures
FIG3I_PICTURE_SPLIT <- 3.6      # between the two pictures, which are a column centred on the grid's middle
FIG3I_PICTURES <- local({
  size <- data.frame(file = c("fig3h_lipidomics.png", "fig3h_proteomics.png"),
    readout = c("lipidomics", "proteomics"), width = c(21.60, 11.31),
    height = c(15.72, FIG3I_D_INSTRUMENT_H), above = c(TRUE, FALSE), stringsAsFactors = FALSE)
  stopifnot("A hetKO design instrument picture is missing from support/artwork/instruments" =
    all(file.exists(file.path("support/artwork/instruments", size$file))))
  size
})

## ---- the cohort, and what must still be true of it --------------------------

# The CSB327 Cyp2c38 heterozygous knockout cohort. Both read-outs drawn in the panel were run on the same
# animals, so both rosters are read and required to agree: the lipidomics delivery's own sample list and
# the proteomics sample sheet, which uses the same sample names. A mouse that reached one assay and
# not the other, or a regrouped animal, stops the panel instead of being drawn as a group it is not in.
fig3h_cohort <- function(lipidomics = paste0("../misc/data/metabolomics/cyp2c38ko_liver_20260609/",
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

## ---- the drawing ------------------------------------------------------------

# The grid, in artboard points from FCGL_Fig3.ai. Columns are the sex (the left liver is red, the right
# blue), rows the genotype, which is why the cell is keyed on both.
# The cell is wider and shorter than the artwork's 27.109 x 23.923 because the genotype label moved out
# from above the liver to beside it (29 December 2026). The 1.095 pt between the columns and the 1.071 pt
# between the rows are the artwork's own gaps, kept.
FIG3I_COL_X <- c(female = 48.639, male = 88.734)       # left edge of each column
FIG3I_ROW_Y <- c(`+/+` = 494.107, `+/-` = 511.678)     # top edge of each row
FIG3I_CELL <- c(width = 39, height = 16.5)
FIG3I_LABEL_OFFSET <- 9.5       # cell left to the centre of "+/+" or "+/-"
FIG3I_LIVER_OFFSET <- 26.5      # cell left to the centre of the liver, which follows the label
FIG3I_LIVER_WIDTH <- 17.68      # the artwork's own liver, restored with the n line gone

FIG3I_TITLE <- c(x = 43.058, baseline = 486.588)
# The two arrows, start and tip, measured in FCGL_Fig3.ai; the read-out word sits FIG3I_LABEL_DROP below
# its own tip, the offset the artwork gives the upper one.
# The two arrows keep the artwork's own length (20.619 pt), its 9.535 pt between their tails and its
# 16.619 pt between their tips; the pair is re-centred on the shorter grid's middle and starts the
# artwork's 2.76 pt clear of the grid's right edge.
FIG3I_ARROWS <- data.frame(readout = c("lipidomics", "proteomics"), x = 130.494,
  y = c(506.375, 515.910), xend = 151.113, yend = c(502.833, 519.452), stringsAsFactors = FALSE)
FIG3I_LABEL_X <- 155.601
FIG3I_LABEL_DROP <- 1.663

fig3h_panel <- function(design) {
  cell <- expand.grid(genotype = names(FIG3I_ROW_Y), sex = names(FIG3I_COL_X),
    stringsAsFactors = FALSE)
  cell <- merge(cell, design, by = c("sex", "genotype"))
  cell$left <- FIG3I_COL_X[cell$sex]
  cell$top <- FIG3I_ROW_Y[cell$genotype]
  cell$centre <- cell$left + FIG3I_CELL[["width"]] / 2
  # The genotype label and the liver share one line, the label to the left of the liver, and both are
  # centred on the cell's own middle: the label on its cap height, the liver on the icon. s10_liver()
  # draws the icon 0.662 of its width tall, so the height follows from the width.
  liver_height <- .662 * FIG3I_LIVER_WIDTH
  cap <- function(pt) .716 * pt
  cell$liver_x <- cell$left + FIG3I_LIVER_OFFSET
  cell$liver_y <- cell$top + FIG3I_CELL[["height"]] / 2
  cell$label_x <- cell$left + FIG3I_LABEL_OFFSET
  cell$genotype_baseline <- cell$liver_y + cap(FIG3I_CELL_PT) / 2

  label <- FIG3I_ARROWS
  label$baseline <- label$yend + FIG3I_LABEL_DROP
  label$width <- msp_width_pt(label$readout, FIG3I_READOUT_PT)

  # The two pictures are a column to the right of the read-out words, left-aligned on the longer of the
  # two words so that the pair reads as one column whichever word is longer, and split either side of the
  # grid's own middle. Centring each on its own word instead would leave 0.4 pt between them: the words
  # are 16.619 pt apart and each picture is about 16 pt tall.
  picture <- merge(FIG3I_PICTURES, label[c("readout", "baseline", "width")], by = "readout")
  picture$x <- FIG3I_LABEL_X + max(label$width) + FIG3I_PICTURE_GAP
  picture$width <- picture$width.x
  middle <- mean(c(min(FIG3I_ROW_Y), max(FIG3I_ROW_Y) + FIG3I_CELL[["height"]]))
  picture$y <- ifelse(picture$above, middle - FIG3I_PICTURE_SPLIT / 2 - picture$height,
    middle + FIG3I_PICTURE_SPLIT / 2)
  title_width <- msp_width_pt("Cyp2c38 ", FIG3I_TITLE_PT, "bold.italic") +
    msp_width_pt("hetKO", FIG3I_TITLE_PT, "bold")

  # The drawing has to hold the numbers it is given, not the ones it was measured with: a two-digit n, a
  # renamed genotype or a longer gene name fails here instead of running over a cell rule in the artwork.
  right <- FIG3I_PAGE[1L] + FIG3I_PAGE[3L]
  bottom <- FIG3I_PAGE[2L] + FIG3I_PAGE[4L]
  stopifnot(
    # The label now stands beside the liver, so what has to be true is horizontal: it keeps 1.5 pt
    # clear of the cell rule on its left and 1.5 pt clear of the liver on its right, whatever the
    # genotype is written as.
    "A hetKO design genotype label does not fit beside its liver" =
      all(FIG3I_LABEL_OFFSET - msp_width_pt(cell$genotype, FIG3I_CELL_PT) / 2 >= 1.5) &&
      all(FIG3I_LABEL_OFFSET + msp_width_pt(cell$genotype, FIG3I_CELL_PT) / 2 + 1.5 <=
        FIG3I_LIVER_OFFSET - FIG3I_LIVER_WIDTH / 2),
    "the Cyp2c38 hetKO design's two columns overlap" =
      FIG3I_COL_X[["female"]] + FIG3I_CELL[["width"]] < FIG3I_COL_X[["male"]] &&
      FIG3I_ROW_Y[["+/+"]] + FIG3I_CELL[["height"]] < FIG3I_ROW_Y[["+/-"]],
    # Mirrors Figure 1I: every line has to sit inside the cell it belongs to, with room for the cap
    # height above its baseline, so a cell that outgrew its box stops here.
    "the Cyp2c38 hetKO design's text stays inside its own cell" =
      all(cell$genotype_baseline - cap(FIG3I_CELL_PT) > cell$top &
        cell$genotype_baseline < cell$top + FIG3I_CELL[["height"]]),
    "A hetKO design liver runs outside its own cell" =
      all(cell$liver_y - liver_height / 2 > cell$top) &&
      all(cell$liver_y + liver_height / 2 < cell$top + FIG3I_CELL[["height"]]) &&
      all(cell$liver_x + FIG3I_LIVER_WIDTH / 2 < cell$left + FIG3I_CELL[["width"]]),
    # Mirrors Figure 1I's second assertion: the read-out words are set alike, each the same distance
    # below its own arrow tip, so the looser one of the artwork cannot come back unnoticed.
    "the Cyp2c38 hetKO design's read-out words are not set alike" =
      length(unique(round(label$baseline - label$yend, 4L))) == 1L,
    "the Cyp2c38 hetKO design's drawing runs past its page" =
      FIG3I_TITLE[["x"]] >= FIG3I_PAGE[1L] &&
      FIG3I_TITLE[["x"]] + title_width <= right &&
      max(FIG3I_LABEL_X + label$width) <= right &&
      max(picture$x + picture$width) <= right &&
      FIG3I_TITLE[["baseline"]] - cap(FIG3I_TITLE_PT) >= FIG3I_PAGE[2L] &&
      min(picture$y) >= FIG3I_PAGE[2L] &&
      max(cell$top) + FIG3I_CELL[["height"]] <= bottom &&
      max(picture$y + picture$height) <= bottom,
    # The arrows have to start clear of the grid they come out of, which a shorter, wider grid is the
    # thing most likely to break.
    "A hetKO design arrow starts inside the design grid" =
      min(FIG3I_ARROWS$x) > max(FIG3I_COL_X) + FIG3I_CELL[["width"]])

  layers <- c(
    # "Cyp2c38 hetKO", the gene bold-italic as the artwork sets it. Two runs on one baseline rather than
    # plotmath, which Illustrator opens as loose pieces; the seam is measured so the pair reads as one
    # line whatever the gene name is.
    list(msp_text_pt(FIG3I_TITLE[["x"]], FIG3I_TITLE[["baseline"]], "Cyp2c38 ", FIG3I_TITLE_PT,
        hjust = 0, fontface = "bold.italic"),
      msp_text_pt(FIG3I_TITLE[["x"]] + msp_width_pt("Cyp2c38 ", FIG3I_TITLE_PT, "bold.italic"),
        FIG3I_TITLE[["baseline"]], "hetKO", FIG3I_TITLE_PT, hjust = 0, fontface = "bold")),
    lapply(seq_len(nrow(cell)), function(i)
      s10_rect(cell$left[i], cell$top[i], FIG3I_CELL[["width"]], FIG3I_CELL[["height"]],
        line = FIG3I_RULE_PT)),
    unlist(lapply(seq_len(nrow(cell)), function(i)
      s10_liver(cell$liver_x[i], cell$liver_y[i], FIG3I_LIVER_WIDTH, cell$colour[i])), recursive = FALSE),
    list(msp_text_pt(cell$label_x, cell$genotype_baseline, cell$genotype, FIG3I_CELL_PT)),
    list(msp_arrow_pt(label$x, label$y, label$xend, label$yend, FIG3I_ARROW_PT, FIG3I_HEAD_PT),
      msp_text_pt(FIG3I_LABEL_X, label$baseline, label$readout, FIG3I_READOUT_PT, hjust = 0)),
    # The two instrument photographs, at the positions they occupy on the artboard. They used to be left to
    # Illustrator and the page was kept transparent so they showed through the link, which lost both of
    # them the moment the artwork under the panel was deleted. They are drawings of particular machines
    # that no script or data here can produce, so they are cropped out of that artwork rather than redrawn.
    lapply(seq_len(nrow(picture)), function(i)
      msp_picture_pt(file.path("support/artwork/instruments", picture$file[i]),
        picture$x[i], picture$y[i], picture$width[i], picture$height[i])))
  # Transparent, so that the panel letter and anything else kept in Illustrator still shows through.
  msp_artboard_panel(layers, list(groups = design, cells = cell[c("group", "mice", "liver_x", "liver_y")]),
    FIG3I_PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fig3h_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: cyp2c38_hetko_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/_candidates"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  design <- fig3h_cohort()
  panel <- fig3h_panel(design)
  manuscript_panel_graphics(panel$plot, file.path(output, "cyp2c38_hetko_design"), panel$width, panel$height, panel$bg)
  message(sprintf("cyp2c38_hetko_design  %.2f x %.2f mm (%g x %g pt), top left %g, %g on the artboard",
    panel$width, panel$height, FIG3I_PAGE[3L], FIG3I_PAGE[4L], FIG3I_PAGE[1L], FIG3I_PAGE[2L]))
  print(design)
  invisible(panel)
}

if (sys.nframe() == 0L) fig3h_run()
