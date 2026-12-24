# Figures 1A and 2A: the Four Core Genotypes design, drawn from the repository.
#
#   Rscript scripts/reports/figures_1a_2a_fcg_design_schematic.R                 # to results/figure_panels/
#   Rscript scripts/reports/figures_1a_2a_fcg_design_schematic.R --output=DIR    # to a scratch directory
#
# 1A and 2A are the same drawing: the 2 x 2 Four Core Genotypes grid, a liver in each cell, and an arm
# to each of the two assays. Figure 1A is about the bulk lipidome, so its lipidomics arm is black and
# its sci-RNA-seq arm is the artwork's 33% grey; Figure 2A is about the nuclei, and the two swap.
# Figure 1A also carries the title "Four Core Genotypes", which Figure 2A does not. Everything else is
# one layout, written once here, so the two panels cannot drift apart - which they already had: in
# FCGL_Fig1.ai and FCGL_Fig2.ai the livers sit 0.6 pt differently inside their boxes, the instrument is
# 2.8 pt higher in Figure 2 than in Figure 1, and the two "Chr3" column heads of each grid are on
# baselines 0.097 pt apart. The regularised layout is Figure 1A's; see GEOMETRY below.
#
# Both were hand-made panels until 24 December 2026, with the livers, the instrument and the
# sci-RNA-seq thumbnail placed as bitmaps, so the paper's hard rule applies to them like any other
# panel: derived from scripts and data here, written to results/figure_panels/, linked into
# Illustrator and never embedded (James, 23 December 2026). Nothing below is traced or copied from the
# artwork except geometry.
#
# WHAT THE PANEL ASSERTS. It prints no counts, so what is recomputed is the design itself:
#   the four groups      XXO, XXT, XYO, XYT, read from the lipidomics roster of
#                        data/Suppl_Table_1_OverviewData.xlsx and from the sci-RNA-seq roster of
#                        FigureS5A_per_mouse.csv, and required to be the same four in both, so the
#                        grid cannot name a group that one of the two assays never measured
#   the two columns      the gonadal types, Ovaries then Testes; the two rows the chromosomal ones
#   the liver colours    the gonadal type of each cell, through GONADAL_COLORS
#   the thumbnail        the five cell types of the FCG atlas at their own UMAP centres, each disc's
#                        area its share of the 419,906 nuclei, from FigureS4F_centres.csv
# The five XYT-WT reference males of the lipidomics roster are not Four Core Genotypes mice and are
# left out here, as they are from the Workflow 03 contrast.
#
# THE sci-RNA-SEQ THUMBNAIL, and what it is not. The artwork placed a bitmap of the nucleus UMAP. The
# per-nucleus coordinates are written by Workflow 00b into a saved run, not into data/ or
# results/current/, so no tracked file in this repository can redraw that scatter. What is tracked is
# FigureS4F_centres.csv: the five cell types, where each sits in the embedding and how many nuclei it
# holds. The thumbnail is therefore five discs at the real cluster centres with areas in the real
# proportions - the same statement the bitmap made, from data this repository keeps. If the
# per-nucleus export is ever tracked, this is the one icon to replace with the scatter itself.
#
# GEOMETRY, measured from FCGL_Fig1.ai and FCGL_Fig2.ai (24 December 2026). The artwork is a PDF whose
# page is the artboard, so Illustrator's positions are the page's own. Everything below is in points
# from the TOP LEFT CORNER OF THE FIRST BOX, which is at (55.238, 53.637) on the Figure 1 artboard and
# at (53.801, 55.141) on the Figure 2 artboard; FCG_PAGE places the page around it. Boxes are 45.828 x
# 40.445 pt on a 47.680 x 42.254 pt pitch with 0.5 pt rules, the axis rules are 1 pt, the arrow shafts
# 0.5 pt (Figure 1) and 0.6 pt (Figure 2) with an equilateral head. Hard-coded coordinates are correct
# here, not a smell.
#
# TYPE SIZE. Unlike Figures 1I and 2H, which are set in 6 pt and have to be drawn at 7/6, these two
# panels are already inside the paper's range: 8 pt for every label and 9 pt bold for Figure 1A's
# title, measured glyph by glyph against the Arial metrics (ArialMT "Chr3" is 17.336 pt wide in the
# artwork and 17.340 pt here). They are therefore drawn at the artwork's own size and the link goes
# back at 100% where the drawing is now. The ONE piece of type outside MSP_TEXT_PT is the "Sry" of the
# column and row heads, which the artwork sets as a 5.302 pt superscript; see FCG_SUPER_PT.
#
# THE PAGE IS TRANSPARENT. Figure 1A has the two leader lines to Figure 1B starting 0.37 pt below the
# bottom box, and Figure 2A has the connector to Figure 2B starting 0.7 pt right of the drawing, both
# of which a white page would cover. Those lines run between panels and stay in Illustrator, so the
# page behind these two panels is transparent and the old artwork underneath has to be deleted rather
# than covered. Panel letters stay in Illustrator too.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_line_pt, msp_arrow_pt
source("scripts/reports/study_design_icons.R")        # sdi_liver, sdi_icon, sdi_fade, sdp_instrument
suppressPackageStartupMessages(source("scripts/core/data_loading.R"))   # load_metadata

FCG_TEXT_PT <- 8                # every label of the artwork, measured against the Arial metrics
FCG_TITLE_PT <- 9               # "Four Core Genotypes", bold, Figure 1A only
# The artwork's superscript. msp_type_rules() clamps a text layer's size into MSP_TEXT_PT = c(7, 9)
# unless the size is mapped rather than set, which is the escape it documents ("mapped sizes are left
# to the producer"); fcg_text() maps it, so the superscript reaches the page at the size set here.
# This is the only type in the three design schematics outside the 7-9 pt range, and it is a
# superscript taken over from James's artwork, like the 5 pt "CV" of Figure 4A.
FCG_SUPER_PT <- 5.302
FCG_SUPER_RISE <- 2.664         # how far the superscript's baseline sits above the line's
FCG_RULE_PT <- .5               # box rules, measured in both files
FCG_AXIS_PT <- 1                # the two rules that carry "Gonadal sex" and "Chromosomal sex"
FCG_HEAD_PT <- 3.988            # arrowhead side; the heads are equilateral in both files
FCG_MARGIN_PT <- 2              # clear paper around the drawing, as in every other panel

## ---- the layout, in points from the top left corner of the first box --------

FCG_BOX <- c(width = 45.828, height = 40.445)
FCG_PITCH <- c(x = 47.680, y = 42.254)
FCG_GRID_CENTRE <- FCG_PITCH[["x"]] / 2 + FCG_BOX[["width"]] / 2        # 46.754
FCG_COLUMN_LEFT <- c(0, FCG_PITCH[["x"]])
FCG_ROW_TOP <- c(0, FCG_PITCH[["y"]])

FCG_TITLE <- c(left = 1.089, baseline = -33.463)
FCG_GONADAL <- c(left = 24.273, baseline = -18.518)                     # "Gonadal sex", italic
FCG_GONADAL_RULE <- c(left = 12.375, right = 82.692, y = -15.207)
FCG_COLUMN_HEAD <- c(baseline = -3.787, left_1 = 9.968, left_2 = 57.066,
  super_1 = 27.308, super_2 = 74.406)
FCG_CHROMOSOMAL_RULE <- c(x = -12.562, top = 6.769, bottom = 77.086)
FCG_CHROMOSOMAL <- c(baseline = -15.840, start = 73.882)                # rotated 90 degrees, italic
FCG_ROW_HEAD <- c(baseline = -2.577, super_baseline = -5.241,
  start_1 = 27.210, start_2 = 73.258, super_2 = 62.587)
FCG_CELL_BASELINE <- c(11.427, 53.579)
# One offset for all four livers: the mean of the four the artwork gives, which disagree by up to
# 0.66 pt. Ink width 30.0 pt, measured off the bitmaps at 600 dpi in both files.
FCG_LIVER <- c(width = 30, below_box_top = 25.151)

FCG_ARM <- c(centre = 137.242,            # the assay column, centred on x
  stem_left = 94.860, stem_right = 104.528, tip = 112.867,
  top_y = 3.254, bottom_y = 62.476,       # the two arms, on the instrument and the thumbnail
  junction_y = 41.804)                    # where the stem leaves the grid
FCG_ASSAY <- data.frame(
  arm = c("lipidomics", "sci_rna_seq"),
  first_baseline = c(-23.316, 35.724), second_baseline = c(-13.716, NA),
  icon_centre = c(6.365, 62.371), icon_width = c(36.48, 40.08), stringsAsFactors = FALSE)
FCG_THUMBNAIL_HEIGHT <- 39.96             # the thumbnail's box; the discs are fitted into it

# Where the drawing sits on each artboard: left, top, width and height in points, width and height
# whole because cairo cuts a page down to whole points. The first box goes back to (55.238, 53.637) on
# the Figure 1 artboard and to (53.801, 55.141) on the Figure 2 one.
FCG_PAGES <- list(
  Figure1A = list(page = c(29.414, 9.084, 188, 130), origin = c(55.238, 53.637),
    title = TRUE, black = "lipidomics", figure = "Figure1", shaft = .5),
  Figure2A = list(page = c(27.977, 26.638, 188, 114), origin = c(53.801, 55.141),
    title = FALSE, black = "sci_rna_seq", figure = "Figure2", shaft = .6))

## ---- the design, and what must still be true of it --------------------------

# The Four Core Genotypes themselves. The two rosters are read by different paths - the lipidomics one
# from the overview workbook, the sci-RNA-seq one from the per-mouse atlas export - and the grid is
# only drawn if they name the same four groups with the same chromosomal and gonadal sex. The five
# XYT-WT reference males of the overview workbook are not Four Core Genotypes mice and are dropped.
fcg_design <- function(overview = "data/Suppl_Table_1_OverviewData.xlsx",
                       sci = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                         "fcg_atlas/FigureS5A_per_mouse.csv"))) {
  lipid <- load_metadata(overview, verbose = FALSE)
  msp_require(lipid, c("sample", "group", "gonadal_type", "allosome_type"), "sample")
  lipid <- lipid[lipid$group %in% c("XXO", "XXT", "XYO", "XYT"), ]
  rna <- utils::read.csv(sci, stringsAsFactors = FALSE)
  msp_require(rna, c("sample_name", "group", "gonadal_type", "allosome_type", "cell_type", "n_nuclei"))
  mice <- unique(rna[c("sample_name", "group", "gonadal_type", "allosome_type")])

  key <- function(d) unique(d[c("group", "gonadal_type", "allosome_type")])
  design <- key(lipid)
  design <- design[order(design$allosome_type, design$gonadal_type), ]
  rownames(design) <- NULL
  design$lipid_mice <- as.integer(table(lipid$group)[design$group])
  design$sci_mice <- as.integer(table(mice$group)[design$group])
  stopifnot(
    "Figures 1A and 2A are drawn for the four Four Core Genotypes groups" =
      identical(sort(design$group), c("XXO", "XXT", "XYO", "XYT")),
    "The lipidomics and sci-RNA-seq rosters describe the same four groups" =
      identical(design[c("group", "gonadal_type", "allosome_type")][order(design$group), ],
        key(mice)[order(key(mice)$group), c("group", "gonadal_type", "allosome_type")],
        ignore.environment = TRUE) || setequal(paste(design$group, design$gonadal_type, design$allosome_type),
        paste(key(mice)$group, key(mice)$gonadal_type, key(mice)$allosome_type)),
    # The grid is a 2 x 2: two chromosomal sexes down the rows, two gonadal sexes across the columns,
    # and one group in each cell. A fifth group, or a group with no mice in one of the two assays,
    # has no cell to go in and stops the panel.
    "The grid has two chromosomal sexes and two gonadal sexes" =
      identical(sort(unique(design$allosome_type)), c("XX", "XY")) &&
      identical(sort(unique(design$gonadal_type)), c("Ovaries", "Testes")),
    "Each cell of the grid holds exactly one group" = nrow(design) == 4L && !anyDuplicated(design$group),
    "Every group was measured by both assays" = all(design$lipid_mice > 0L & design$sci_mice > 0L),
    # The group names are the grid: XX or XY, then O for ovaries and T for testes. The panel writes the
    # cell labels from the names rather than typing them, so this is what makes that safe.
    "Each group is named for its chromosomal and gonadal sex" =
      identical(design$group, paste0(design$allosome_type,
        ifelse(design$gonadal_type == "Ovaries", "O", "T"))))
  design
}

# The sci-RNA-seq thumbnail. One disc per cell type at its own UMAP centre, with area in proportion to
# its nuclei, from the tracked FCG atlas export. The radius of the largest is set to FCG_DISC_UNITS of
# the embedding and the rest follow by the square root of their share, so the picture says what the
# bitmap said: one large hepatocyte cluster with four smaller ones around it.
FCG_DISC_UNITS <- 4.6

fcg_thumbnail <- function(path = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                            "fcg_atlas/FigureS4F_centres.csv")),
                          totals = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                            "fcg_atlas/fcg_atlas_nuclei.csv"))) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(d, c("cell_type", "umap_1", "umap_2", "n_nuclei"), "cell_type")
  n <- utils::read.csv(totals, stringsAsFactors = FALSE)
  msp_require(n, c("population", "value"), "population")
  fcg_nuclei <- n$value[grepl("^Nuclei of the ", n$population)]
  stopifnot(
    "The thumbnail draws the five annotated cell types of the FCG atlas" =
      setequal(d$cell_type, names(CELLTYPE_COLORS)),
    "The cell types of the thumbnail account for every FCG nucleus" =
      length(fcg_nuclei) == 1L && sum(d$n_nuclei) == fcg_nuclei,
    "Hepatocytes are the largest cluster of the thumbnail" =
      which.max(d$n_nuclei) == match("Hepatocytes", d$cell_type))
  d$radius <- FCG_DISC_UNITS * sqrt(d$n_nuclei / max(d$n_nuclei))
  d$colour <- unname(CELLTYPE_COLORS[d$cell_type])
  d
}

## ---- the drawing ------------------------------------------------------------

# Text on the page. size is mapped rather than set so that msp_type_rules() leaves the superscripts
# alone; everything else is given at 8 or 9 pt and is unaffected either way.
fcg_text <- function(x, y, label, size, face = "plain", colour = "black", angle = 0, hjust = 0) {
  ggplot2::geom_text(data = data.frame(x = x, y = y, label = label, size = size),
    ggplot2::aes(x, y, label = label, size = size), inherit.aes = FALSE, hjust = hjust, vjust = 0,
    angle = angle, fontface = face, colour = colour, family = manuscript_panel_font, size.unit = "pt")
}

# A rectangle given by its left, top, width and height, as a closed polygon.
fcg_rect <- function(left, top, width, height) data.frame(
  x = left + c(0, width, width, 0), y = top + c(0, 0, height, height))

fcg_discs <- function(thumbnail, centre_x, centre_y, width, height) {
  ring <- seq(0, 2 * pi, length.out = 73L)
  span_x <- range(c(thumbnail$umap_1 - thumbnail$radius, thumbnail$umap_1 + thumbnail$radius))
  span_y <- range(c(thumbnail$umap_2 - thumbnail$radius, thumbnail$umap_2 + thumbnail$radius))
  scale <- min(width / diff(span_x), height / diff(span_y))
  at_x <- centre_x + (thumbnail$umap_1 - mean(span_x)) * scale
  # The embedding's second axis points up and the page's y points down.
  at_y <- centre_y - (thumbnail$umap_2 - mean(span_y)) * scale
  order_by_size <- order(thumbnail$n_nuclei, decreasing = TRUE)
  lapply(order_by_size, function(i) {
    disc <- data.frame(x = at_x[i] + thumbnail$radius[i] * scale * cos(ring),
      y = at_y[i] + thumbnail$radius[i] * scale * sin(ring))
    ggplot2::geom_polygon(data = disc, ggplot2::aes(x, y), fill = thumbnail$colour[i], alpha = .85)
  })
}

fcg_panel <- function(spec, design, thumbnail) {
  left <- spec$origin[1L]
  top <- spec$origin[2L]
  at_x <- function(v) left + v
  at_y <- function(v) top + v
  faded <- spec$black != "lipidomics"

  columns <- c("Ovaries", "Testes")
  rows <- c("XX", "XY")
  cell <- function(allosome, gonad) design$group[design$allosome_type == allosome & design$gonadal_type == gonad]
  centre_x <- at_x(FCG_COLUMN_LEFT + FCG_BOX[["width"]] / 2)

  # The grid, the livers and the cell labels.
  boxes <- do.call(rbind, lapply(seq_along(rows), function(r) do.call(rbind, lapply(seq_along(columns), function(c)
    cbind(fcg_rect(at_x(FCG_COLUMN_LEFT[c]), at_y(FCG_ROW_TOP[r]), FCG_BOX[["width"]], FCG_BOX[["height"]]),
      cell = (r - 1L) * 2L + c)))))
  livers <- unlist(lapply(seq_along(rows), function(r) unlist(lapply(seq_along(columns), function(c)
    sdi_liver(centre_x[c], at_y(FCG_ROW_TOP[r] + FCG_LIVER[["below_box_top"]]), FCG_LIVER[["width"]],
      GONADAL_COLORS[[columns[c]]])), recursive = FALSE)), recursive = FALSE)
  labels <- unlist(lapply(seq_along(rows), function(r) lapply(seq_along(columns), function(c)
    fcg_text(centre_x[c], at_y(FCG_CELL_BASELINE[r]), cell(rows[r], columns[c]), FCG_TEXT_PT, hjust = .5))),
    recursive = FALSE)

  # The two heads. "Chr3 Sry-" and "Chr3 Sry+" name the Sry transgene the gonadal sex comes from, and
  # "XY Sry-" the Sry-deleted Y of the chromosomal one; which column carries which sign follows the
  # roster's own gonadal type, through the group names fcg_design() has already checked.
  sry <- stats::setNames(c("Sry-", "Sry+"), columns)
  heads <- list(
    fcg_text(at_x(FCG_COLUMN_HEAD[["left_1"]]), at_y(FCG_COLUMN_HEAD[["baseline"]]), "Chr3", FCG_TEXT_PT),
    fcg_text(at_x(FCG_COLUMN_HEAD[["super_1"]]), at_y(FCG_COLUMN_HEAD[["baseline"]] - FCG_SUPER_RISE),
      sry[[columns[1L]]], FCG_SUPER_PT, face = "italic"),
    fcg_text(at_x(FCG_COLUMN_HEAD[["left_2"]]), at_y(FCG_COLUMN_HEAD[["baseline"]]), "Chr3", FCG_TEXT_PT),
    fcg_text(at_x(FCG_COLUMN_HEAD[["super_2"]]), at_y(FCG_COLUMN_HEAD[["baseline"]] - FCG_SUPER_RISE),
      sry[[columns[2L]]], FCG_SUPER_PT, face = "italic"),
    fcg_text(at_x(FCG_GONADAL[["left"]]), at_y(FCG_GONADAL[["baseline"]]), "Gonadal sex", FCG_TEXT_PT,
      face = "italic"),
    msp_line_pt(at_x(FCG_GONADAL_RULE[["left"]]), at_y(FCG_GONADAL_RULE[["y"]]),
      at_x(FCG_GONADAL_RULE[["right"]]), at_y(FCG_GONADAL_RULE[["y"]]), FCG_AXIS_PT),
    fcg_text(at_x(FCG_ROW_HEAD[["baseline"]]), at_y(FCG_ROW_HEAD[["start_1"]]), rows[1L], FCG_TEXT_PT, angle = 90),
    fcg_text(at_x(FCG_ROW_HEAD[["baseline"]]), at_y(FCG_ROW_HEAD[["start_2"]]), rows[2L], FCG_TEXT_PT, angle = 90),
    fcg_text(at_x(FCG_ROW_HEAD[["super_baseline"]]), at_y(FCG_ROW_HEAD[["super_2"]]), "Sry-",
      FCG_SUPER_PT, face = "italic", angle = 90),
    fcg_text(at_x(FCG_CHROMOSOMAL[["baseline"]]), at_y(FCG_CHROMOSOMAL[["start"]]), "Chromosomal sex",
      FCG_TEXT_PT, face = "italic", angle = 90),
    msp_line_pt(at_x(FCG_CHROMOSOMAL_RULE[["x"]]), at_y(FCG_CHROMOSOMAL_RULE[["top"]]),
      at_x(FCG_CHROMOSOMAL_RULE[["x"]]), at_y(FCG_CHROMOSOMAL_RULE[["bottom"]]), FCG_AXIS_PT))
  if (spec$title) heads <- c(heads,
    list(fcg_text(at_x(FCG_TITLE[["left"]]), at_y(FCG_TITLE[["baseline"]]), "Four Core Genotypes",
      FCG_TITLE_PT, face = "bold")))

  # The two arms. One is black and one the artwork's grey; which is which is the panel's subject.
  colour_of <- function(arm) if (arm == spec$black) "black" else SDI_GREY
  arm_y <- stats::setNames(c(FCG_ARM[["top_y"]], FCG_ARM[["bottom_y"]]), FCG_ASSAY$arm)
  arms <- c(
    list(msp_line_pt(at_x(FCG_ARM[["stem_left"]]), at_y(FCG_ARM[["junction_y"]]),
      at_x(FCG_ARM[["stem_right"]]), at_y(FCG_ARM[["junction_y"]]), spec$shaft,
      colour = colour_of(spec$black))),
    unlist(lapply(FCG_ASSAY$arm, function(arm) list(
      msp_line_pt(at_x(FCG_ARM[["stem_right"]]), at_y(FCG_ARM[["junction_y"]]),
        at_x(FCG_ARM[["stem_right"]]), at_y(arm_y[[arm]]), spec$shaft, colour = colour_of(arm)),
      msp_arrow_pt(at_x(FCG_ARM[["stem_right"]]), at_y(arm_y[[arm]]), at_x(FCG_ARM[["tip"]]),
        at_y(arm_y[[arm]]), spec$shaft, FCG_HEAD_PT, colour = colour_of(arm)))), recursive = FALSE))

  # The two assay icons and their labels.
  lipid_row <- FCG_ASSAY[FCG_ASSAY$arm == "lipidomics", ]
  rna_row <- FCG_ASSAY[FCG_ASSAY$arm == "sci_rna_seq", ]
  ink <- function(arm) if (arm == spec$black) identity else sdi_fade
  assays <- c(
    sdi_icon(sdp_instrument(), at_x(FCG_ARM[["centre"]]), at_y(lipid_row$icon_centre),
      lipid_row$icon_width, colour = ink("lipidomics")),
    fcg_discs(if (spec$black == "sci_rna_seq") thumbnail
      else transform(thumbnail, colour = vapply(thumbnail$colour, sdi_pale, "")),
      at_x(FCG_ARM[["centre"]]), at_y(rna_row$icon_centre), rna_row$icon_width, FCG_THUMBNAIL_HEIGHT),
    list(fcg_text(at_x(FCG_ARM[["centre"]]), at_y(lipid_row$first_baseline), "bulk", FCG_TEXT_PT,
        colour = colour_of("lipidomics"), hjust = .5),
      fcg_text(at_x(FCG_ARM[["centre"]]), at_y(lipid_row$second_baseline), "lipidomics", FCG_TEXT_PT,
        colour = colour_of("lipidomics"), hjust = .5),
      fcg_text(at_x(FCG_ARM[["centre"]]), at_y(rna_row$first_baseline), "sci-RNA-seq", FCG_TEXT_PT,
        colour = colour_of("sci_rna_seq"), hjust = .5)))

  # The drawing has to hold the design it is given, not the one it was measured with: a longer group
  # name or a renamed assay fails here instead of running over a box rule in the artwork.
  widths <- vapply(design$group, msp_width_pt, numeric(1L), size = FCG_TEXT_PT)
  page <- spec$page
  right <- FCG_ARM[["centre"]] + msp_width_pt("sci-RNA-seq", FCG_TEXT_PT) / 2
  stopifnot(
    "Every cell label of the Four Core Genotypes grid fits its box" =
      all(widths + 3 <= FCG_BOX[["width"]]),
    "The liver of each cell fits its box" =
      FCG_LIVER[["width"]] + 2 <= FCG_BOX[["width"]] &&
      FCG_LIVER[["width"]] / SDI_LIVER_ASPECT / 2 + FCG_LIVER[["below_box_top"]] <= FCG_BOX[["height"]],
    "The instrument of the lipidomics arm fits beside its label" =
      sdi_icon_height(sdp_instrument(), lipid_row$icon_width) / 2 + lipid_row$icon_centre <=
        FCG_ARM[["bottom_y"]] - FCG_THUMBNAIL_HEIGHT / 2,
    "Figures 1A and 2A fit their page" =
      left + right <= page[1L] + page[3L] - FCG_MARGIN_PT &&
      at_x(FCG_CHROMOSOMAL[["baseline"]] - FCG_TEXT_PT) >= page[1L] &&
      at_y(max(FCG_ROW_TOP) + FCG_BOX[["height"]]) <= page[2L] + page[4L] - FCG_MARGIN_PT &&
      at_y(if (spec$title) FCG_TITLE[["baseline"]] - FCG_TITLE_PT else FCG_GONADAL[["baseline"]] - FCG_TEXT_PT) >= page[2L])

  layers <- c(
    list(ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = cell), fill = "white",
      colour = "black", linewidth = msp_pt_to_linewidth(FCG_RULE_PT))),
    livers, labels, heads, arms, assays,
    list(ggplot2::scale_size_identity()))
  msp_artboard_panel(layers, list(design = design, thumbnail = thumbnail), page, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fcg_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figures_1a_2a_fcg_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels"
  design <- fcg_design()
  thumbnail <- fcg_thumbnail()
  print(design)
  print(thumbnail[c("cell_type", "umap_1", "umap_2", "n_nuclei", "radius")])
  for (name in names(FCG_PAGES)) {
    spec <- FCG_PAGES[[name]]
    panel <- fcg_panel(spec, design, thumbnail)
    folder <- file.path(output, spec$figure)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    manuscript_panel_graphics(panel$plot, file.path(folder, name), panel$width, panel$height, panel$bg)
    message(sprintf("%s  %.2f x %.2f mm (%g x %g pt) at (%.3f, %.3f) on the artboard", name,
      panel$width, panel$height, spec$page[3L], spec$page[4L], spec$page[1L], spec$page[2L]))
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) fcg_run()
