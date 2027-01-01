# Figures 1A, 2A and old 2A: the Four Core Genotypes design, drawn from the repository. 2A is old 2A condensed in x;
# it has its own section, fcg_condensed_panel(), and everything above that section is about 1A and old 2A.
#
#   Rscript scripts/reports/fcg_design_schematic.R                 # to results/figure_panels/
#   Rscript scripts/reports/fcg_design_schematic.R --output=DIR    # to a scratch directory
#
# 1A and old 2A are the same drawing: the 2 x 2 Four Core Genotypes grid, a liver in each cell, and an arm
# to each of the two assays. Figure 1A is about the bulk lipidome, so its lipidomics arm is black and
# its sci-RNA-seq arm is the artwork's 33% grey; old Figure 2A is about the nuclei, and the two swap.
# Figure 1A also carries the title "Four Core Genotypes", which old Figure 2A does not. Everything else is
# one layout, written once here, so the two panels cannot drift apart - which they already had: in
# FCGL_Fig1.ai and FCGL_Fig2.ai the livers sit 0.6 pt differently inside their boxes, the instrument is
# 2.8 pt higher in Figure 2 than in Figure 1, and the two "Chr3" column heads of each grid are on
# baselines 0.097 pt apart. The regularised layout is Figure 1A's; see GEOMETRY below.
#
# Both were hand-made panels until 24 December 2026, with the livers, the instrument and the
# sci-RNA-seq thumbnail placed as bitmaps, so the paper's hard rule applies to them like any other
# panel: derived from scripts and data here, written to results/figure_panels/, linked into
# Illustrator and never embedded. Nothing below is traced or copied from the
# artwork except geometry.
#
# WHAT THE PANEL ASSERTS. It prints no counts, so what is recomputed is the design itself:
#   the four groups      XXO, XXT, XYO, XYT, read from the lipidomics roster of
#                        data/Suppl_Table_1_OverviewData.xlsx and from the sci-RNA-seq roster of
#                        FigureS3H_per_mouse.csv, and required to be the same four in both, so the
#                        grid cannot name a group that one of the two assays never measured
#   the two columns      the gonadal types, Ovaries then Testes; the two rows the chromosomal ones
#   the liver colours    the gonadal type of each cell, through GONADAL_COLORS
#   the thumbnail        the real embedding of the 419,906 FCG nuclei, every nucleus drawn, coloured
#                        by cell type as Figure S3F colours it, from data/cohorts/fcg/umap_coordinates.csv.gz
# The five XYT-WT reference males of the lipidomics roster are not Four Core Genotypes mice and are
# left out here, as they are from the Workflow 03 contrast.
#
# THE sci-RNA-SEQ THUMBNAIL. The artwork placed a bitmap of the nucleus UMAP, and until 25 December
# 2026 this script drew five discs at the cluster centres instead, because the per-nucleus coordinates
# lived only in a Workflow 00b run. The panel now draws the real embedding, so the coordinates of
# the 43 FCG mice were cut out of that run into
# data/cohorts/fcg/umap_coordinates.csv.gz - cell, mouse, cell type and the two UMAP axes, the columns
# Figure S3F plots - and the thumbnail is now that scatter, drawn exactly as Figure 6A draws the
# chronic Western diet embedding: rendered to a raster here from the tracked coordinates rather than
# read from a stored image, so the panel stays reproducible from data this repository keeps.
#
# Colour is CELLTYPE_COLORS, the five cell-type colours Figure S3F labels, not Figure 6A's one class
# black and the rest grey. Figure 6A is grey because the rest of Figure 6 uses hepatocytes only;
# Figure S4F and old Figure 2C use all five cell types, and at the 40 pt the artwork gives the thumbnail the five
# clusters are far enough apart that colour alone separates them, with no room for a 7 pt label. In
# Figure 1A, where sci-RNA-seq is the arm that is not the subject, the same colours are paled towards
# white by sdi_pale(), as the discs were.
#
# The render is cropped to the cloud's own extent, so no empty margin is drawn, and the raster keeps
# the cloud's aspect and is centred in the box the discs occupied. Its rows are NOT reversed: see
# msp_picture_pt() in saved_panels_networks.R, where reversing them shipped the Cyp2c38 hetKO design's cartoons
# upside down. annotation_raster() resolves ymin and ymax through scale_y_reverse() itself. Checked
# numerically rather than by eye, which is what missed it the first time: the drawn thumbnail matches
# the embedding and not its mirror or its rotation, and fcg_thumbnail() additionally requires each
# cell type's median coordinates to equal the ones FigureS3F_centres.csv records, so neither axis can
# be swapped or flipped on the way in.
#
# GEOMETRY, measured from FCGL_Fig1.ai and FCGL_Fig2.ai (24 December 2026). The artwork is a PDF whose
# page is the artboard, so Illustrator's positions are the page's own. Everything below is in points
# from the TOP LEFT CORNER OF THE FIRST BOX, which is at (55.238, 53.637) on the Figure 1 artboard and
# at (53.801, 55.141) on the Figure 2 artboard; FCG_PAGE places the page around it. Boxes are 45.828 x
# 40.445 pt on a 47.680 x 42.254 pt pitch with 0.5 pt rules, the axis rules are 1 pt, the arrow shafts
# 0.4 pt in both (the paper's one connector weight, 28 Dec 2026; the artwork drew 0.5 and 0.6) with an
# equilateral head, kept at the artwork's 3.988 pt because it is a designed head, not a flow head. Hard-coded coordinates are correct
# here, not a smell.
#
# TYPE SIZE. Unlike Figures 1I and old 2H, which are set in 6 pt and have to be drawn at 7/6, these two
# panels are already inside the paper's range: 8 pt for every label and 9 pt bold for Figure 1A's
# title, measured glyph by glyph against the Arial metrics (ArialMT "Chr3" is 17.336 pt wide in the
# artwork and 17.340 pt here). They are therefore drawn at the artwork's own size and the link goes
# back at 100% where the drawing is now. The ONE piece of type outside MSP_TEXT_PT is the "Sry" of the
# column and row heads, which the artwork sets as a 5.302 pt superscript; see FCG_SUPER_PT.
#
# THE PAGE IS TRANSPARENT. Figure 1A has the two leader lines to Figure 1B starting 0.37 pt below the
# bottom box, and old Figure 2A has the connector to Figure S4F starting 0.7 pt right of the drawing, both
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

FCG_AXIS_TITLE_PT <- 8          # "Gonadal sex" and "Chromosomal sex"
FCG_TEXT_PT <- 7                # every label of the artwork, measured against the Arial metrics
FCG_TITLE_PT <- 9               # "Four Core Genotypes", bold, Figure 1A only
# The artwork's superscript. msp_type_rules() clamps a text layer's size into MSP_TEXT_PT = c(7, 9)
# unless the size is mapped rather than set, which is the escape it documents ("mapped sizes are left
# to the producer"); fcg_text() maps it, so the superscript reaches the page at the size set here.
# This is the only type in the three design schematics outside the 7-9 pt range, and it is a
# superscript taken over from the artwork, like the 5 pt "CV" of Figure 4A.
FCG_SUPER_PT <- 5.302
FCG_SUPER_RISE <- 2.664         # how far the superscript's baseline sits above the line's
FCG_RULE_PT <- .5               # box rules, measured in both files
FCG_AXIS_PT <- 1                # the two rules that carry "Gonadal sex" and "Chromosomal sex"
FCG_ARROW_PT <- .4              # the paper's one connector weight; both figures draw the same shaft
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
FCG_COLUMN_HEAD <- c(baseline = -3.787, left_1 = 11.052, left_2 = 58.150,
  super_1 = 26.225, super_2 = 73.323)
FCG_CHROMOSOMAL_RULE <- c(x = -12.562, top = 6.769, bottom = 77.086)
FCG_CHROMOSOMAL <- c(baseline = -15.840, start = 73.882)                # rotated 90 degrees, italic
FCG_ROW_HEAD <- c(baseline = -2.577, super_baseline = -5.241,
  start_1 = 26.543, start_2 = 72.591, super_2 = 63.254)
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
  first_baseline = c(-22.116, 35.724), second_baseline = c(-13.716, NA),
  icon_centre = c(6.365, 62.371), icon_width = c(36.48, 40.08), stringsAsFactors = FALSE)
FCG_THUMBNAIL_HEIGHT <- 39.96             # the thumbnail's box; the discs are fitted into it

# Where the drawing sits on each artboard: left, top, width and height in points, width and height
# whole because cairo cuts a page down to whole points. The first box goes back to (55.238, 53.637) on
# the Figure 1 artboard and to (53.801, 55.141) on the Figure 2 one.
FCG_PAGES <- list(
  Figure1A = list(page = c(29.414, 9.084, 188, 130), origin = c(55.238, 53.637),
    title = TRUE, black = "lipidomics", figure = "Figure1", shaft = FCG_ARROW_PT),
  old_Figure2A = list(page = c(27.977, 26.638, 188, 114), origin = c(53.801, 55.141),
    title = FALSE, black = "sci_rna_seq", figure = "orphaned_panels", shaft = FCG_ARROW_PT))

## ---- the design, and what must still be true of it --------------------------

# The Four Core Genotypes themselves. The two rosters are read by different paths - the lipidomics one
# from the overview workbook, the sci-RNA-seq one from the per-mouse atlas export - and the grid is
# only drawn if they name the same four groups with the same chromosomal and gonadal sex. The five
# XYT-WT reference males of the overview workbook are not Four Core Genotypes mice and are dropped.
fcg_design <- function(overview = "data/Suppl_Table_1_OverviewData.xlsx",
                       sci = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                         "fcg_atlas/FigureS3H_per_mouse.csv"))) {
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
    "Figures 1A and old 2A are drawn for the four Four Core Genotypes groups" =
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

# The sci-RNA-seq thumbnail: every one of the 419,906 nuclei of the 43 FCG mice, at its own place in
# the embedding, from the tracked coordinates. Three things are required of them, and the third is the
# one that makes the drawing safe: each cell type's median coordinates have to be the ones Figure S3F
# records in FigureS3F_centres.csv, so the two axes cannot arrive swapped, shifted or flipped.
FCG_UMAP_CENTRE_TOL <- .01

fcg_thumbnail <- function(path = "data/cohorts/fcg/umap_coordinates.csv.gz",
                          centres = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                            "fcg_atlas/FigureS3F_centres.csv")),
                          totals = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                            "fcg_atlas/fcg_atlas_nuclei.csv"))) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(d, c("cell", "sample_name", "cell_type", "umap_1", "umap_2"), "cell")
  centre <- utils::read.csv(centres, stringsAsFactors = FALSE)
  msp_require(centre, c("cell_type", "umap_1", "umap_2", "n_nuclei"), "cell_type")
  n <- utils::read.csv(totals, stringsAsFactors = FALSE)
  msp_require(n, c("population", "value"), "population")
  fcg_nuclei <- n$value[grepl("^Nuclei of the ", n$population)]
  drawn <- centre[order(centre$cell_type), ]
  here <- stats::aggregate(d[c("umap_1", "umap_2")], list(cell_type = d$cell_type), stats::median)
  here$n_nuclei <- as.integer(table(d$cell_type)[here$cell_type])
  here <- here[order(here$cell_type), ]
  stopifnot(
    "The thumbnail draws the five annotated cell types of the FCG atlas" =
      setequal(d$cell_type, names(CELLTYPE_COLORS)),
    "The thumbnail draws every nucleus of the 43 FCG mice" =
      length(fcg_nuclei) == 1L && nrow(d) == fcg_nuclei && !anyNA(d$umap_1) && !anyNA(d$umap_2),
    "Each cell type holds the nuclei Figure S3F counts" =
      identical(here$cell_type, drawn$cell_type) && all(here$n_nuclei == drawn$n_nuclei),
    # The orientation check, in the data rather than in the drawing: a swapped or negated axis moves
    # every centre, and no centre may move at all.
    "Each cell type sits where Figure S3F puts it" =
      max(abs(here$umap_1 - drawn$umap_1), abs(here$umap_2 - drawn$umap_2)) < FCG_UMAP_CENTRE_TOL,
    "Hepatocytes are the largest cluster of the thumbnail" =
      which.max(here$n_nuclei) == match("Hepatocytes", here$cell_type))
  d$colour <- unname(CELLTYPE_COLORS[d$cell_type])
  attr(d, "centres") <- here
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

# The embedding, rendered off-screen to a raster, cropped to the cloud's own extent. A vector layer of
# 419,906 points cannot be opened in Illustrator, which is why Figure 6A rasterises its own UMAP too.
# FCG_UMAP_PIXELS is the long side: 800 px over the 40 pt the artwork gives the thumbnail is about
# 1,440 dpi at the printed size. The page behind these panels is transparent, so the raster is drawn on
# a transparent ground and paints no white square over the artwork underneath.
FCG_UMAP_PIXELS <- 800L
# Nucleus size and ink, chosen on the rendered thumbnail at its drawn size against a sweep of both:
# smaller or more transparent than this and the five clusters read as haze at 14 mm, larger or more
# opaque and each becomes a solid blob with no structure in it.
FCG_UMAP_CEX <- .11
FCG_UMAP_ALPHA <- .7

fcg_umap_raster <- function(thumbnail, pale = FALSE, pixels = FCG_UMAP_PIXELS) {
  span_x <- range(thumbnail$umap_1)
  span_y <- range(thumbnail$umap_2)
  # A hundredth of the cloud either side - about two drawn nuclei - so that the outermost ones are
  # whole rather than cut in half by the edge, and the crop is still its own extent and no more.
  pad <- .01 * max(diff(span_x), diff(span_y))
  span_x <- span_x + c(-pad, pad)
  span_y <- span_y + c(-pad, pad)
  aspect <- diff(span_x) / diff(span_y)
  size <- if (aspect >= 1) c(pixels, round(pixels / aspect)) else c(round(pixels * aspect), pixels)
  colour <- if (pale) vapply(thumbnail$colour, sdi_pale, "") else thumbnail$colour
  # A fixed random order, so no cell type is painted over the others.
  order_drawn <- withr::with_seed(1L, sample.int(nrow(thumbnail)))
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file), add = TRUE)
  grDevices::png(file, width = size[1L], height = size[2L], bg = "transparent", type = "cairo")
  old <- graphics::par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  graphics::plot(thumbnail$umap_1[order_drawn], thumbnail$umap_2[order_drawn], pch = 16L,
    cex = FCG_UMAP_CEX, xlim = span_x, ylim = span_y, axes = FALSE, ann = FALSE,
    col = grDevices::adjustcolor(colour[order_drawn], alpha.f = FCG_UMAP_ALPHA))
  graphics::par(old)
  grDevices::dev.off()
  grDevices::as.raster(png::readPNG(file))
}

# The raster, fitted into the box the artwork gives the thumbnail and centred in it, keeping the
# cloud's own aspect. The rows are NOT reversed: annotation_raster() resolves ymin and ymax through
# scale_y_reverse() and lays the raster's first row along the top of the rectangle either way, so
# reversing them would turn the embedding upside down, as it did to the Cyp2c38 hetKO design's cartoons.
fcg_umap <- function(raster, centre_x, centre_y, width, height) {
  scale <- min(width / ncol(raster), height / nrow(raster))
  drawn <- c(ncol(raster), nrow(raster)) * scale
  ggplot2::annotation_raster(raster, xmin = centre_x - drawn[1L] / 2, xmax = centre_x + drawn[1L] / 2,
    ymin = centre_y - drawn[2L] / 2, ymax = centre_y + drawn[2L] / 2, interpolate = FALSE)
}

fcg_panel <- function(spec, design, rasters, centres) {
  left <- spec$origin[1L]
  top <- spec$origin[2L]
  at_x <- function(v) left + v
  at_y <- function(v) top + v
  page_at <- spec$page[1:2]; figure_at <- fig1_layout_at("Fig1A")   # the arms stand on the page grid of Figure 1
  on_figure_1 <- spec$figure == "Figure1"
  if (!on_figure_1) {   # old Figure 2A is in no figure and keeps the type and the lines it was last printed with
    FCG_TEXT_PT <- 8
    FCG_COLUMN_HEAD <- c(baseline = -3.787, left_1 = 9.968, left_2 = 57.066, super_1 = 27.308, super_2 = 74.406)
    FCG_ROW_HEAD[c("start_1", "start_2", "super_2")] <- c(27.210, 73.258, 62.587)
    FCG_ASSAY$first_baseline[1L] <- -23.316
  }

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
    fcg_text(at_x(FCG_GONADAL[["left"]]), at_y(FCG_GONADAL[["baseline"]]), "Gonadal sex", FCG_AXIS_TITLE_PT,
      face = "italic"),
    msp_line_pt(at_x(FCG_GONADAL_RULE[["left"]]), at_y(FCG_GONADAL_RULE[["y"]]),
      at_x(FCG_GONADAL_RULE[["right"]]), at_y(FCG_GONADAL_RULE[["y"]]), FCG_AXIS_PT),
    fcg_text(at_x(FCG_ROW_HEAD[["baseline"]]), at_y(FCG_ROW_HEAD[["start_1"]]), rows[1L], FCG_TEXT_PT, angle = 90),
    fcg_text(at_x(FCG_ROW_HEAD[["baseline"]]), at_y(FCG_ROW_HEAD[["start_2"]]), rows[2L], FCG_TEXT_PT, angle = 90),
    fcg_text(at_x(FCG_ROW_HEAD[["super_baseline"]]), at_y(FCG_ROW_HEAD[["super_2"]]), "Sry-",
      FCG_SUPER_PT, face = "italic", angle = 90),
    fcg_text(at_x(FCG_CHROMOSOMAL[["baseline"]]), at_y(FCG_CHROMOSOMAL[["start"]]), "Chromosomal sex",
      FCG_AXIS_TITLE_PT, face = "italic", angle = 90),
    msp_line_pt(at_x(FCG_CHROMOSOMAL_RULE[["x"]]), at_y(FCG_CHROMOSOMAL_RULE[["top"]]),
      at_x(FCG_CHROMOSOMAL_RULE[["x"]]), at_y(FCG_CHROMOSOMAL_RULE[["bottom"]]), FCG_AXIS_PT))
  if (spec$title) heads <- c(heads,
    list(fcg_text(at_x(FCG_TITLE[["left"]]), at_y(FCG_TITLE[["baseline"]]), "Four Core Genotypes",
      FCG_TITLE_PT, face = "bold")))

  # The two arms. One is black and one the artwork's grey; which is which is the panel's subject.
  colour_of <- function(arm) if (arm == spec$black) "black" else SDI_GREY
  arm_y <- stats::setNames(c(FCG_ARM[["top_y"]], FCG_ARM[["bottom_y"]]), FCG_ASSAY$arm)
  snap_x <- function(v) if (!on_figure_1) at_x(v) else unname(fig1_snap(at_x(v) - page_at[1L] + figure_at[1L]) - figure_at[1L] + page_at[1L])
  snap_y <- function(v) if (!on_figure_1) at_y(v) else unname(fig1_snap(at_y(v) - page_at[2L] + figure_at[2L]) - figure_at[2L] + page_at[2L])
  overlap <- if (on_figure_1) .2 else 0   # closes the corners of the arms
  arms <- c(
    list(msp_line_pt(at_x(FCG_ARM[["stem_left"]]), snap_y(FCG_ARM[["junction_y"]]),
      snap_x(FCG_ARM[["stem_right"]]) + overlap, snap_y(FCG_ARM[["junction_y"]]), spec$shaft,
      colour = colour_of(spec$black))),
    unlist(lapply(FCG_ASSAY$arm, function(arm) list(
      msp_line_pt(snap_x(FCG_ARM[["stem_right"]]), snap_y(FCG_ARM[["junction_y"]]),
        snap_x(FCG_ARM[["stem_right"]]), snap_y(arm_y[[arm]]), spec$shaft, colour = colour_of(arm)),
      msp_arrow_pt(snap_x(FCG_ARM[["stem_right"]]) - overlap, snap_y(arm_y[[arm]]), at_x(FCG_ARM[["tip"]]),
        snap_y(arm_y[[arm]]), spec$shaft, FCG_HEAD_PT, colour = colour_of(arm)))), recursive = FALSE))

  # The two assay icons and their labels.
  lipid_row <- FCG_ASSAY[FCG_ASSAY$arm == "lipidomics", ]
  rna_row <- FCG_ASSAY[FCG_ASSAY$arm == "sci_rna_seq", ]
  ink <- function(arm) if (arm == spec$black) identity else sdi_fade
  assays <- c(
    sdi_icon(sdp_instrument(), at_x(FCG_ARM[["centre"]]), at_y(lipid_row$icon_centre),
      lipid_row$icon_width, colour = ink("lipidomics")),
    list(fcg_umap(rasters[[if (spec$black == "sci_rna_seq") "full" else "pale"]],
      at_x(FCG_ARM[["centre"]]), at_y(rna_row$icon_centre), rna_row$icon_width, FCG_THUMBNAIL_HEIGHT)),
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
    # The thumbnail is fitted into the box the discs had, so it cannot grow past it; what has to hold
    # is that the box still clears the "sci-RNA-seq" label above it and the page below it.
    "The sci-RNA-seq thumbnail clears its label and its page" =
      rna_row$icon_centre - FCG_THUMBNAIL_HEIGHT / 2 >= rna_row$first_baseline + 2 &&
      at_y(rna_row$icon_centre + FCG_THUMBNAIL_HEIGHT / 2) <= page[2L] + page[4L] - FCG_MARGIN_PT,
    "Figures 1A and old 2A fit their page" =
      left + right <= page[1L] + page[3L] - FCG_MARGIN_PT &&
      at_x(FCG_CHROMOSOMAL[["baseline"]] - FCG_TEXT_PT) >= page[1L] &&
      at_y(max(FCG_ROW_TOP) + FCG_BOX[["height"]]) <= page[2L] + page[4L] - FCG_MARGIN_PT &&
      at_y(if (spec$title) FCG_TITLE[["baseline"]] - FCG_TITLE_PT else FCG_GONADAL[["baseline"]] - FCG_TEXT_PT) >= page[2L])

  layers <- c(
    list(ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = cell), fill = "white",
      colour = "black", linewidth = msp_pt_to_linewidth(FCG_RULE_PT))),
    livers, labels, heads, arms, assays,
    list(ggplot2::scale_size_identity()))
  # The panel's record keeps the thumbnail's five centres and counts, not its 419,906 rows; the rows
  # themselves are the tracked data/cohorts/fcg/umap_coordinates.csv.gz the thumbnail is drawn from.
  msp_artboard_panel(layers, list(design = design, thumbnail = centres), page, bg = "transparent")
}

## ---- Figure 2A: the same design condensed -----------------------------------

# Figure 2A is this drawing again, condensed in x so that it sits beside Figure 2B: the structure, the
# type and the line weights of Figure 1A are kept and only the geometry is squeezed, where the words allow
# it. The layout is placed in absolute page points rather than through fcg_panel(), because every piece is
# condensed by a different amount and each amount has its own floor, written beside it. The panel carries no
# heading: James deleted "Four Core Genotypes" from it on 1 January 2027, so Figure 2 has no 9 pt text at all.
FCG2_S <- .795            # Figure 1A's scale everywhere the panel is not condensed further; heights are untouched
FCG2_BOX_W <- 28.5        # box width; 36.43 at FCG2_S. Floor: the liver icon (23.85) and the "Chr3 Sry" column head (26.2 at 7/5.3 pt)
FCG2_A <- .59             # the assay arm and its column, condensed harder than the grid; floor: the arrowhead must still reach the icon
FCG2_ICON <- 24.5         # instrument and thumbnail width; 29.0 and 31.9 at FCG2_S
FCG2_CHROM_BASE <- -14.04; FCG2_CHROM_RULE <- -11.54   # the left apparatus, 1.8 and 1.0 pt tighter than Figure 1A (-15.840, -12.562)
FCG2_PAGE <- c(0, 0, 125, 114); FCG2_GRID <- c(22, 42.5)
FCG2_GREY_UP <- 3.6       # the gray bulk-lipidomics branch, lifted to make room for the two-line "sci-RNA-seq" under it
FCG2_GREY_DOWN <- 3.0     # its two words alone, back down again now that the heading above them is gone (James, 1 January 2027)

fcg_condensed_panel <- function(design, raster) {
  S <- FCG2_S; BOX_W <- FCG2_BOX_W; A <- FCG2_A; ICON <- FCG2_ICON
  CHROM_BASE <- FCG2_CHROM_BASE; CHROM_RULE <- FCG2_CHROM_RULE
  PAGE <- FCG2_PAGE; GRID <- FCG2_GRID; GREY_UP <- FCG2_GREY_UP; GREY_DOWN <- FCG2_GREY_DOWN
  BOX <- c(BOX_W, unname(FCG_BOX[["height"]]) * S); PITCH <- BOX + unname(FCG_PITCH - FCG_BOX); LIVER <- FCG_LIVER[["width"]] * S
  GR <- (PITCH[1L] + BOX[1L]) / (FCG_PITCH[["x"]] + FCG_BOX[["width"]])   # how wide the grid is against Figure 1A's, for the rule under "Gonadal sex"
  columns <- c("Ovaries", "Testes"); rows <- c("XX", "XY"); sry <- c("Sry-", "Sry+")
  left <- GRID[1L] + c(0, PITCH[1L]); top <- GRID[2L] + c(0, PITCH[2L]); cx <- left + BOX[1L] / 2; cy <- top + BOX[2L] / 2
  mid <- mean(cx); foot <- top[2L] + BOX[2L]
  cells <- expand.grid(c = 1:2, r = 1:2)
  cells$group <- mapply(function(c, r) design$group[design$allosome_type == rows[r] & design$gonadal_type == columns[c]], cells$c, cells$r)
  stopifnot(!anyDuplicated(cells$group), nrow(cells) == 4L)
  boxes <- do.call(rbind, lapply(1:4, function(i) cbind(fcg_rect(left[cells$c[i]], top[cells$r[i]], BOX[1L], BOX[2L]), cell = i)))
  w <- msp_width_pt("Chr3", FCG_TEXT_PT); s <- msp_width_pt("Sry+", FCG_SUPER_PT)
  xy <- msp_width_pt("XY", FCG_TEXT_PT); m <- msp_width_pt("Sry-", FCG_SUPER_PT)
  right <- left[2L] + BOX[1L]; x0 <- GRID[1L]; y0 <- GRID[2L]
  from_grid <- function(v) right + A * (v - (FCG_PITCH[["x"]] + FCG_BOX[["width"]]))
  # The arm lines stand whole steps of .72 pt from each other; the page assembly sets them on the page grid.
  JUNCTION <- top[2L] - (PITCH[2L] - BOX[2L]) / 2; STEM <- from_grid(FCG_ARM[["stem_right"]])
  TIP <- from_grid(FCG_ARM[["tip"]]); ARM_X <- from_grid(FCG_ARM[["centre"]])
  ARM_Y <- JUNCTION + .72 * round(S * (FCG_ARM[c("top_y", "bottom_y")] - FCG_ARM[["junction_y"]]) / .72)
  arm <- function(y, colour) c(list(msp_line_pt(STEM, JUNCTION, STEM, y, FCG_ARROW_PT, colour = colour)),
    msp_arrow_pt(STEM - .2, y, TIP, y, FCG_ARROW_PT, FCG_HEAD_PT, colour = colour))
  stopifnot(
    "The condensed Figure 2A box no longer holds its liver or its column head" =
      BOX_W >= FCG_LIVER[["width"]] * S && BOX_W >= w + s,
    "Figure 2A runs off its page" = foot <= PAGE[4L] && right <= PAGE[3L])
  layers <- c(
    list(ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = cell), fill = "white", colour = "black", linewidth = msp_pt_to_linewidth(FCG_RULE_PT))),
    unlist(lapply(1:4, function(i) sdi_liver(cx[cells$c[i]], top[cells$r[i]] + S * FCG_LIVER[["below_box_top"]], LIVER, GONADAL_COLORS[[columns[cells$c[i]]]])), recursive = FALSE),
    lapply(1:4, function(i) fcg_text(cx[cells$c[i]], top[cells$r[i]] + S * FCG_CELL_BASELINE[1L], cells$group[i], FCG_TEXT_PT, hjust = .5)),
    unlist(lapply(1:2, function(i) list(fcg_text(cx[i] - (w + s) / 2, y0 + FCG_COLUMN_HEAD[["baseline"]], "Chr3", FCG_TEXT_PT),
      fcg_text(cx[i] - (w + s) / 2 + w, y0 + FCG_COLUMN_HEAD[["baseline"]] - FCG_SUPER_RISE, sry[i], FCG_SUPER_PT, face = "italic"))), recursive = FALSE),
    # no "Four Core Genotypes" heading: James deleted it on 1 January 2027, so this panel carries no 9 pt heading at all
    list(fcg_text(mid, y0 + FCG_GONADAL[["baseline"]], "Gonadal sex", FCG_AXIS_TITLE_PT, face = "italic", hjust = .5),
      msp_line_pt(x0 + GR * FCG_GONADAL_RULE[["left"]], y0 + FCG_GONADAL_RULE[["y"]], right - GR * (FCG_PITCH[["x"]] + FCG_BOX[["width"]] - FCG_GONADAL_RULE[["right"]]), y0 + FCG_GONADAL_RULE[["y"]], FCG_AXIS_PT),
      fcg_text(x0 + CHROM_BASE, mean(c(GRID[2L], foot)), "Chromosomal sex", FCG_AXIS_TITLE_PT, face = "italic", angle = 90, hjust = .5),
      msp_line_pt(x0 + CHROM_RULE, y0 + S * FCG_CHROMOSOMAL_RULE[["top"]], x0 + CHROM_RULE, foot - S * 5.613, FCG_AXIS_PT),
      fcg_text(x0 + FCG_ROW_HEAD[["baseline"]], cy[1L], "XX", FCG_TEXT_PT, angle = 90, hjust = .5),
      fcg_text(x0 + FCG_ROW_HEAD[["baseline"]], cy[2L] + (xy + m) / 2, "XY", FCG_TEXT_PT, angle = 90),
      fcg_text(x0 + FCG_ROW_HEAD[["super_baseline"]], cy[2L] + (xy + m) / 2 - xy, "Sry-", FCG_SUPER_PT, face = "italic", angle = 90)),
    # as in Figure 1A with the two arms exchanged: sci-RNA-seq black and in color, lipidomics in the gray and the faded ink of that figure
    arm(ARM_Y[1L], SDI_GREY), list(msp_line_pt(from_grid(FCG_ARM[["stem_left"]]), JUNCTION, STEM + .2, JUNCTION, FCG_ARROW_PT)), arm(ARM_Y[2L], "black"),
    sdi_icon(sdp_instrument(), ARM_X, y0 + S * FCG_ASSAY$icon_centre[1L] - GREY_UP, ICON, colour = sdi_fade),
    list(fcg_text(ARM_X, y0 - 20.9 - GREY_UP + GREY_DOWN, "bulk", FCG_TEXT_PT, colour = SDI_GREY, hjust = .5),
      fcg_text(ARM_X, y0 - 12.5 - GREY_UP + GREY_DOWN, "lipidomics", FCG_TEXT_PT, colour = SDI_GREY, hjust = .5),
      # "sci-RNA-seq" over two lines, the 8.4 pt of the gray branch apart, centred where the one line stood
      fcg_text(ARM_X, y0 + S * FCG_ASSAY$first_baseline[2L] - 4.2, "sci-RNA-", FCG_TEXT_PT, hjust = .5),
      fcg_text(ARM_X, y0 + S * FCG_ASSAY$first_baseline[2L] + 4.2, "seq", FCG_TEXT_PT, hjust = .5),
      fcg_umap(raster, ARM_X, y0 + S * FCG_ASSAY$icon_centre[2L], ICON, ICON * FCG_THUMBNAIL_HEIGHT / FCG_ASSAY$icon_width[2L]),
      ggplot2::scale_size_identity()))
  message(sprintf("Figure2A  condensed arm x %.3f y %.3f", STEM, JUNCTION))
  msp_artboard_panel(layers, list(design = design), PAGE, bg = "transparent")
}

## ---- run --------------------------------------------------------------------

fcg_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: fcg_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels"
  design <- fcg_design()
  thumbnail <- fcg_thumbnail()
  centres <- attr(thumbnail, "centres")
  # One render of each ink, shared by the two panels: full colour where sci-RNA-seq is the subject
  # (old Figure 2A), paled where it is not (Figure 1A).
  rasters <- list(full = fcg_umap_raster(thumbnail), pale = fcg_umap_raster(thumbnail, pale = TRUE))
  print(design)
  print(centres)
  message(sprintf("UMAP thumbnail: %s nuclei of %d FCG mice, %d x %d px, cropped to UMAP 1 %.2f to %.2f and UMAP 2 %.2f to %.2f",
    format(nrow(thumbnail), big.mark = ","), length(unique(thumbnail$sample_name)),
    ncol(rasters$full), nrow(rasters$full), min(thumbnail$umap_1), max(thumbnail$umap_1),
    min(thumbnail$umap_2), max(thumbnail$umap_2)))
  for (name in names(FCG_PAGES)) {
    spec <- FCG_PAGES[[name]]
    panel <- fcg_panel(spec, design, rasters, centres)
    folder <- file.path(output, spec$figure)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    manuscript_panel_graphics(panel$plot, file.path(folder, name), panel$width, panel$height, panel$bg)
    message(sprintf("%s  %.2f x %.2f mm (%g x %g pt) at (%.3f, %.3f) on the artboard", name,
      panel$width, panel$height, spec$page[3L], spec$page[4L], spec$page[1L], spec$page[2L]))
  }
  # The third drawing: Figure 2A, the same design condensed in x. It is laid out in absolute page
  # points rather than through FCG_PAGES, so it is drawn here on its own.
  condensed <- fcg_condensed_panel(design, rasters$full)
  dir.create(file.path(output, "Figure2"), recursive = TRUE, showWarnings = FALSE)
  manuscript_panel_graphics(condensed$plot, file.path(output, "Figure2", "Figure2A"),
    condensed$width, condensed$height, condensed$bg)
  invisible(NULL)
}

if (sys.nframe() == 0L) fcg_run()
