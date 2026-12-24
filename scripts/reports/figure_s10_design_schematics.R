# Figures S10B and S10H: the two design schematics of Figure S10, drawn from the repository.
#
#   Rscript scripts/reports/figure_s10_design_schematics.R                 # to results/figure_panels/FigureS10/
#   Rscript scripts/reports/figure_s10_design_schematics.R --output=DIR    # to a scratch directory
#
# Both panels were grey placeholders in results/figure_panels/full_supp_figures/assembly.csv until
# 24 December 2026. They are schematics, but a schematic made of text, boxes, arrows and simple icons
# is exactly what a script can draw, so the paper's hard rule applies to them like any other panel:
# every panel derived from scripts and data in the repository, linked into Illustrator, never embedded
# (James, 23 December 2026). Nothing here is traced from artwork; every group, every n and every arm is
# read from the cohort rosters below and asserted before it is drawn.
#
#   S10B  Pnpla3 knockout liver design, read from data/metabolomics/pnpla3ko/samples.csv
#   S10H  CSB335 lipid-treatment design, read from data/metabolomics/lipid_treatment/samples.csv
#
# Style and geometry follow FCGL_Fig3.ai, whose two hand-drawn schematics (3D, the hepatocyte flow, and
# 3H, the Cyp2c38 grid) are the pattern these two copy. Measured from the .ai: 9 pt titles, 8 pt column
# heads and read-out names, 7 pt in-panel labels, 0.3 pt boxes and arrow shafts, a 2.9 pt arrowhead.
# Everything is placed in absolute page points from the top left of the panel's own page, through
# msp_artboard_panel(); hard-coded coordinates are correct here, not a smell.
#
# TWO THINGS THIS SCRIPT DELIBERATELY DOES NOT DRAW
#
# 1. No construct diagram in S10B. data/metabolomics/pnpla3ko/README.md: "Nothing in the manuscript may
#    state the allele until that is confirmed from the colony records." Age, diet, the knockout allele
#    and the colony's background strain are all absent from the delivery, and no genotyping result came
#    with it. So no exons, no loxP sites, no cut sites, no allele name, no background strain - groups
#    and read-out only, which is what the Figure 3H pattern shows anyway. The group names are the
#    facility's own, Ctrl and KO, for the same reason.
#
# 2. No male knockout cell in S10B. The cohort is Female-Ctrl 7, Female-KO 9, Male-Ctrl 5 and nothing
#    else; a 2 x 2 grid copied from Figure 3H would invent a group that does not exist. The fourth cell
#    is therefore drawn as an empty dashed box reading "none", and the panel says in words what follows
#    from it: the genotype contrast is within females and the sex contrast is within controls. That is
#    the README's own sentence, and the reason the two contrasts are fitted in one model.
#
# Page size. Both panels reserve 80 x 55 mm in assembly.csv. Cairo cuts a PDF page down to whole points,
# so the drawn page is 226 x 155 pt = 79.74 x 54.68 mm, a quarter of a millimetre inside the reserved
# box on each axis. Every other panel of Figure S10 lands the same way (S10I is asked for 46 x 62 mm and
# is 45.86 x 61.74 mm), so nothing has to be repositioned in Illustrator.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_text_pt's font, manuscript_panel_graphics
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_line_pt, msp_arrow_pt

# The paper's female red and male blue (GONADAL_COLORS and ALLOSOME_COLORS carry the same two values
# under names that do not fit these cohorts: the Pnpla3 mice are ordinary males and females, not Four
# Core Genotypes). Red and blue are reserved for the sexes (James, 20 December 2026); S10B's rows are
# the sexes, so it earns them, and S10H has one sex only and stays greyscale.
FEMALE <- "#e54141"
MALE <- "#4173d8"
stopifnot(identical(unname(GONADAL_COLORS[["Ovaries"]]), FEMALE),
  identical(unname(GONADAL_COLORS[["Testes"]]), MALE))

S10_PAGE <- c(0, 0, 226, 155)   # left, top, width, height in points; y runs down the page
S10_BOX_PT <- .3                # box and shaft weight measured in FCGL_Fig3.ai
S10_HEAD_PT <- 2.9              # arrowhead side, measured in FCGL_Fig3.ai

# Printed width of a label in points, measured on the device that draws the panel, so that the layout
# below is checked against the real Arial metrics rather than against an estimate. Every assertion that
# a label still fits its column goes through this, and a longer name then fails the build instead of
# running over its neighbour in the artwork.
msp_width_pt <- function(label, size, face = "plain") {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = 4, height = 4, family = manuscript_panel_font, pointsize = size)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0),
    font = c(plain = 1L, bold = 2L, italic = 3L, bold.italic = 4L)[[face]])
  graphics::plot.new()
  max(graphics::strwidth(label, units = "inches")) * 72
}

## ---- the rosters, and what must still be true of them ----------------------

# Figure S10B. 21 mice in three groups; there is no male knockout group, so the grid has three cells
# and a hole. If a male knockout is ever added, or an n moves, this stops rather than drawing a design
# the data do not support.
s10a_design <- function(path = "data/metabolomics/pnpla3ko/samples.csv") {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(d, c("sample_id", "sex", "genotype", "group", "batch"), "sample_id")
  n <- table(factor(d$group, c("Female-Ctrl", "Female-KO", "Male-Ctrl", "Male-KO")))
  design <- data.frame(group = names(n), sex = sub("-.*", "", names(n)),
    genotype = sub(".*-", "", names(n)), mice = as.integer(n))
  stopifnot(
    "Figure S10B is drawn for the three delivered Pnpla3 groups" =
      identical(design$mice, c(7L, 9L, 5L, 0L)),
    "Figure S10B's missing cell is the male knockout" =
      design$mice[design$group == "Male-KO"] == 0L,
    "Figure S10B is drawn for 21 mice in one batch" =
      nrow(d) == 21L && length(unique(d$batch)) == 1L,
    "Figure S10B's genotype contrast is within females" =
      setequal(d$sex[d$genotype == "Pnpla3 KO"], "female"),
    "Figure S10B's sex contrast is within controls" =
      setequal(d$sex[d$genotype == "control"], c("female", "male")))
  design
}

# Figure S10H. Seven arms of four wells, vehicle first, from one pooled hepatocyte preparation. The
# compound of each arm is the delivery roster's own applied_compound, so a relabelled arm fails here
# rather than being drawn wrong - which is how the C24 arm came to be printed as C24:0 on Figure S14A
# when it received Cer(d18:1/24:1(15Z)) (docs/corrections/2026-12-17_c24_ceramide_arm_mislabelled.md).
s10h_design <- function(path = "data/metabolomics/lipid_treatment/samples.csv") {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(d, c("sample_id", "treatment", "applied_compound", "replicate_block"), "sample_id")
  arms <- c("VO", "C16-Cer", "C18-Cer", "C22-Cer", "C24-Cer", "SM", "LPS")
  d$treatment <- factor(d$treatment, arms)
  compound <- vapply(split(d$applied_compound, d$treatment), function(x) unique(x), character(1L))
  design <- data.frame(arm = arms, applied_compound = unname(compound[arms]),
    wells = as.integer(table(d$treatment)[arms]))
  # Drawn without the double-bond position, which does not fit the column; 24:1 is the whole point of
  # the label and is kept. The roster's full name is asserted, not the shortened one.
  design$label <- sub("Cer\\(d18:1/24:1\\(15Z\\)\\)", "Cer(d18:1/24:1)", design$applied_compound)
  design$label[design$arm == "VO"] <- "Vehicle"
  stopifnot(
    "Figure S10H is drawn for seven arms" = nrow(design) == 7L,
    "Figure S10H is drawn for four wells per arm" = all(design$wells == 4L),
    "Figure S10H is drawn for 28 wells in four replicate sets" =
      nrow(d) == 28L && length(unique(d$replicate_block)) == 4L,
    "Figure S10H's applied compounds are the delivery roster's own" =
      identical(design$applied_compound, c("vehicle only", "Cer(d18:1/16:0)", "Cer(d18:1/18:0)",
        "Cer(d18:1/22:0)", "Cer(d18:1/24:1(15Z))", "SM(d18:0/16:0)", "LPS(18:0)")))
  design
}

## ---- icons -----------------------------------------------------------------

# The liver of Figure 6A and Figure 1A, as five outlines in the pixels of the enlarged icon (1200 wide,
# y downwards). Copied from sdp_shapes in scripts/reports/cf453_study_design_panel.R so that S10B's
# livers are the paper's liver; that script ends in its own run call and cannot be sourced for them.
s10_liver_shapes <- list(
  whole = c(22,635, 40,530, 85,420, 165,285, 270,185, 420,130, 545,102, 600,112, 622,126, 655,112, 720,138, 790,205, 838,285,
    910,365, 985,480, 1030,570, 1040,620, 1010,675, 920,710, 800,765, 720,778, 620,762, 530,722, 480,660, 435,612, 380,598,
    270,630, 195,632, 160,595, 132,550, 90,605, 45,672),
  main = c(195,632, 270,630, 380,580, 450,520, 530,425, 600,290, 625,200, 612,125, 545,102, 420,130, 270,185, 165,285, 125,370,
    122,470, 145,560),
  upper = c(655,112, 720,138, 790,205, 838,285, 862,370, 835,455, 775,503, 700,510, 620,478, 570,430, 578,380, 630,310, 662,230,
    652,160),
  lower = c(910,365, 985,480, 1030,570, 1040,620, 1010,675, 920,710, 800,765, 720,778, 620,762, 530,722, 480,660, 465,600,
    490,540, 560,500, 640,508, 720,528, 800,515, 857,462, 880,385, 872,335),
  tail = c(22,635, 40,530, 85,440, 100,500, 125,548, 90,605, 45,672))

# Closed smooth curve through the points, in a unit box about the origin (centripetal parameter keeps
# the corners tight). y comes back pointing UP, as in Figure 6A; s10_liver() turns it over for a page
# whose y runs down.
s10_liver_curve <- function(xy, n = 240L) {
  p <- matrix(xy, ncol = 2L, byrow = TRUE)
  p <- rbind(p, p[1L, ])
  t <- c(0, cumsum(sqrt(sqrt(rowSums(diff(p)^2)))))
  at <- seq(0, max(t), length.out = n)
  data.frame(x = (stats::spline(t, p[, 1L], method = "periodic", xout = at)$y - 531) / 1020,
    y = -(stats::spline(t, p[, 2L], method = "periodic", xout = at)$y - 440) / 1020)
}

# Liver centred at x, y and `width` points across, in one sex colour: the silhouette in a darkened
# shade with the four lobes laid over it, exactly as Figure 6A builds it.
s10_liver <- function(x, y, width, colour) {
  shade <- grDevices::colorRampPalette(c(colour, "black"))(100L)[18L]
  place <- function(s) data.frame(x = x + width * s$x, y = y - width * s$y)
  curves <- lapply(s10_liver_shapes, s10_liver_curve)
  c(list(ggplot2::geom_polygon(data = place(curves$whole), ggplot2::aes(x, y), fill = shade)),
    lapply(curves[-1L], function(lobe)
      ggplot2::geom_polygon(data = place(lobe), ggplot2::aes(x, y), fill = colour)))
}

# Female or male symbol, centred on its ring, in the geometry msp_gonad_symbol() takes from FCGL_Fig3.ai
# but with the colour given rather than looked up by gonad, because these mice have ordinary sexes.
s10_sex_symbol <- function(sex, x, y, colour, line = .73) {
  female <- sex == "female"
  radius <- if (female) 2.04 else 2.11
  strokes <- if (female) {
    data.frame(path = c(1, 1, 2, 2), x = x + c(0, 0, -2.26, 2.26), y = y + c(2.04, 6.09, 3.91, 3.91))
  } else {
    data.frame(path = c(1, 1, 2, 2, 2), x = x + c(.84, 2.5, -.09, 2.5, 3.2),
      y = y + c(-2.06, -5.62, -4.37, -5.62, -2.84))
  }
  list(ggplot2::geom_polygon(data = msp_ellipse(data.frame(x, y), radius, radius), ggplot2::aes(x, y),
      fill = NA, colour = colour, linewidth = msp_pt_to_linewidth(line)),
    ggplot2::geom_path(data = strokes, ggplot2::aes(x, y, group = path), colour = colour,
      linewidth = msp_pt_to_linewidth(line), linejoin = "mitre"))
}

s10_circles <- function(x, y, radius, fill = "white", colour = "black", line = S10_BOX_PT) {
  d <- data.frame(x, y, id = seq_along(x))
  ring <- do.call(rbind, lapply(seq_len(nrow(d)), function(k) {
    theta <- seq(0, 2 * pi, length.out = 49L)
    data.frame(x = d$x[k] + radius * cos(theta), y = d$y[k] + radius * sin(theta), id = k)
  }))
  ggplot2::geom_polygon(data = ring, ggplot2::aes(x, y, group = id), fill = fill, colour = colour,
    linewidth = msp_pt_to_linewidth(line))
}

s10_rect <- function(x, y, width, height, colour = "black", line = S10_BOX_PT, linetype = "solid") {
  ggplot2::annotate("rect", xmin = x, xmax = x + width, ymin = y, ymax = y + height,
    fill = NA, colour = colour, linewidth = msp_pt_to_linewidth(line), linetype = linetype)
}

# A culture dish of primary hepatocytes. Seven cells at fixed places; the dish says "a preparation of
# cells" and nothing about plate format, which the delivery does not record.
s10_dish <- function(x, y, radius) {
  cells <- data.frame(x = x + c(-6.5, 3.5, 9.5, -7.5, 1.5, 8.0, -4.0),
    y = y + c(-8.0, -10.0, -2.0, 2.0, 1.0, 7.0, 10.0))
  list(s10_circles(x, y, radius, fill = "white", colour = "grey35", line = .4),
    s10_circles(x, y, radius - 2.6, fill = "white", colour = "grey55", line = .25),
    s10_circles(cells$x, cells$y, 2.9, fill = "grey88", colour = "grey35", line = .25))
}

## ---- Figure S10B: the Pnpla3 knockout design -------------------------------

s10a_panel <- function(design) {
  mice <- stats::setNames(design$mice, design$group)
  col_x <- c(24, 76); row_y <- c(34, 80); box <- c(44, 40)   # grid cells, top left corners
  col_c <- col_x + box[1L] / 2
  row_c <- row_y + box[2L] / 2
  cells <- expand.grid(column = 1:2, row = 1:2)
  cells$group <- paste0(c("Female", "Male")[cells$row], "-", c("Ctrl", "KO")[cells$column])
  cells$mice <- mice[cells$group]
  cells$colour <- c(FEMALE, MALE)[cells$row]
  drawn <- cells[cells$mice > 0L, ]
  empty <- cells[cells$mice == 0L, ]
  stopifnot(nrow(drawn) == 3L, nrow(empty) == 1L, empty$group == "Male-KO")

  # The borrowed geometry has to keep holding: a longer title or a two-digit n must fail here rather
  # than run over the arrow, the read-out column or the edge of the page.
  title <- 2 + msp_width_pt("Pnpla3", 9, "bold.italic") + msp_width_pt(" knockout liver", 9, "bold")
  stopifnot(
    "Figure S10B's title runs past the page" = title < S10_PAGE[3L] - 2,
    "A Figure S10B cell label is wider than its cell" =
      msp_width_pt(paste("n =", drawn$mice), 7) < box[1L] - 4,
    "Figure S10B's read-out column runs past the page" =
      151 + max(msp_width_pt(c("lipidomics", "LC-MS/MS", "21 mice, one batch"), 8)) < S10_PAGE[3L] - 2,
    "A Figure S10B footnote runs past the page" =
      2 + msp_width_pt(c("No male knockout group: the genotype contrast",
        "is within females, the sex contrast within controls."), 7) < S10_PAGE[3L] - 2)

  layers <- c(
    # "Pnpla3 knockout liver", the gene bold-italic as FCGL_Fig3.ai sets "Cyp2c38 hetKO". Two runs on
    # one baseline rather than plotmath, which Illustrator opens as loose pieces; the seam is measured
    # so the pair reads as one line whatever the gene name is.
    list(msp_text_pt(2, 11, "Pnpla3", 9, hjust = 0, fontface = "bold.italic"),
      msp_text_pt(2 + msp_width_pt("Pnpla3", 9, "bold.italic"), 11, " knockout liver", 9, hjust = 0,
        fontface = "bold")),
    # Columns are the delivery's own genotype labels; no genotyping result came with the data.
    list(msp_text_pt(col_c, 30, c("Ctrl", "KO"), 7)),
    list(s10_sex_symbol("female", 13, row_c[1L], FEMALE), s10_sex_symbol("male", 13, row_c[2L], MALE)),
    lapply(seq_len(nrow(drawn)), function(i)
      s10_rect(col_x[drawn$column[i]], row_y[drawn$row[i]], box[1L], box[2L])),
    unlist(lapply(seq_len(nrow(drawn)), function(i)
      s10_liver(col_c[drawn$column[i]], row_y[drawn$row[i]] + 17, 34, drawn$colour[i])), recursive = FALSE),
    list(msp_text_pt(col_c[drawn$column], row_y[drawn$row] + 36, paste("n =", drawn$mice), 7)),
    # The group that does not exist: a dashed, empty cell reading "none" in grey, so that the hole is
    # read as an absence rather than as a cell someone forgot to fill.
    list(s10_rect(col_x[empty$column], row_y[empty$row], box[1L], box[2L], colour = "grey55",
        linetype = "22"),
      msp_text_pt(col_c[empty$column], row_y[empty$row] + 23, "none", 7, colour = "grey45")),
    list(msp_arrow_pt(124, 77, 147, 77, S10_BOX_PT, S10_HEAD_PT),
      msp_text_pt(151, 74, "lipidomics", 8, hjust = 0),
      msp_text_pt(151, 85, "LC-MS/MS", 7, hjust = 0),
      msp_text_pt(151, 96, "21 mice, one batch", 7, hjust = 0)),
    list(msp_text_pt(2, 137, "No male knockout group: the genotype contrast", 7, hjust = 0),
      msp_text_pt(2, 147, "is within females, the sex contrast within controls.", 7, hjust = 0)))
  msp_artboard_panel(layers, list(groups = design), S10_PAGE)
}

## ---- Figure S10H: the primary-hepatocyte lipid treatment -------------------

s10h_panel <- function(design) {
  arm_y <- 46 + 12 * (seq_len(nrow(design)) - 1L)
  well_x <- 137 + 7.5 * (0:3)
  spread <- range(arm_y) + c(-6, 2)   # the rule the one preparation is split along, beside the arms

  # The borrowed geometry has to keep holding: a longer species name, an eighth arm or a fifth well
  # must fail here rather than run into the wells, the read-outs or the edge of the page.
  stopifnot(
    "A Figure S10H arm label runs into its wells" =
      80 + max(msp_width_pt(design$label, 7)) < min(well_x) - 2.5 - 2,
    "Figure S10H's wells run into the read-out arrows" = max(well_x) + 2.5 < 166 - 2,
    "Figure S10H's arms run past the foot of the page" = max(arm_y) + 4 < 138 - 10,
    "Figure S10H's read-out column runs past the page" =
      188 + max(msp_width_pt(c("RNA-seq", "lipidomics"), 8)) < S10_PAGE[3L] - 2,
    "Figure S10H's footnote runs past the page" =
      2 + msp_width_pt("Wells are technical replicates of the one preparation.", 7) < S10_PAGE[3L] - 2,
    "Figure S10H's left column runs into the lipid column" =
      2 + max(msp_width_pt(c("2 female C57BL/6J", "one pooled preparation"), 7)) < 80 - 2)

  layers <- c(
    list(msp_text_pt(2, 11, "1\u00b0 hepatocytes", 8, hjust = 0, fontface = "bold"),
      msp_text_pt(2, 23, "2 female C57BL/6J", 7, hjust = 0),
      msp_text_pt(2, 33, "one pooled preparation", 7, hjust = 0)),
    s10_dish(34, mean(spread), 17),
    # The preparation is split along a rule beside the arms rather than by an arrow into the middle of
    # the list, which at seven rows would read as though it pointed at the fourth one.
    list(msp_arrow_pt(55, mean(spread), 73.5, mean(spread), S10_BOX_PT, S10_HEAD_PT),
      msp_line_pt(74, spread[1L], 74, spread[2L], S10_BOX_PT)),
    list(msp_text_pt(80, 11, "Lipid treatment", 8, hjust = 0, fontface = "bold"),
      msp_text_pt(80, 23, "7 arms, 4 wells each", 7, hjust = 0)),
    # Vehicle is bold because it is the arm every other one is tested against (limma vs VO, Table S21
    # and Table S31), in the first-submission idiom of a bold keyword rather than a legend key.
    list(msp_text_pt(80, arm_y, design$label, 7, hjust = 0,
      fontface = ifelse(design$arm == "VO", "bold", "plain"))),
    lapply(seq_along(arm_y), function(i) s10_circles(well_x, arm_y[i] - 2.4, 2.5)),
    # Read-outs in the order FCGL_Fig3.ai's hepatocyte schematic sets them, lipidomics on the upper arm.
    list(msp_arrow_pt(c(166, 166), mean(spread) - 2.4, c(184, 184), c(66, 96), S10_BOX_PT, S10_HEAD_PT),
      msp_text_pt(188, 69, "lipidomics", 8, hjust = 0),
      msp_text_pt(188, 99, "RNA-seq", 8, hjust = 0)),
    list(msp_text_pt(2, 138, "Wells are technical replicates of the one preparation.", 7, hjust = 0)))
  msp_artboard_panel(layers, list(arms = design), S10_PAGE)
}

## ---- run -------------------------------------------------------------------

s10_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_s10_design_schematics.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/FigureS10"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panels <- list(FigureS10B = s10a_panel(s10a_design()), FigureS10H = s10h_panel(s10h_design()))
  for (name in names(panels)) {
    panel <- panels[[name]]
    manuscript_panel_graphics(panel$plot, file.path(output, name), panel$width, panel$height, panel$bg)
    message(sprintf("%s  %.2f x %.2f mm", name, panel$width, panel$height))
    print(panel$data[[1L]])
  }
  invisible(panels)
}

if (sys.nframe() == 0L) s10_run()
