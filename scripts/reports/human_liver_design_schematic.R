# old Figure 2H: the mouse-liver-to-human-liver single-nucleus schematic, drawn from the repository.
#
#   Rscript scripts/reports/human_liver_design_schematic.R                 # to results/figure_panels/orphaned_panels/
#   Rscript scripts/reports/human_liver_design_schematic.R --output=DIR    # to a scratch directory
#
# old 2H was the last hand-made panel of Figure 2, and it is the single-nucleus counterpart of Figure 1I:
# four boxes of text joined by three arrows, on exactly the same grid. Every number in it comes from
# this repository, so the paper's hard rule applies to it like any other panel: derived from scripts
# and data here, written to results/figure_panels/, linked into Illustrator and never embedded
# Nothing below is traced or copied from the artwork except geometry; the
# six numbers are recomputed on every run and asserted before they are drawn.
#
#   43 mice, 280,620 hepatocyte nuclei   the FCG sci-RNA-seq hepatocytes, counted from the tracked
#                                        per-nucleus zonation score and checked per mouse against the
#                                        Workflow 19 atlas export and the Workflow 02 limma design
#   35 donors, 119,218 hepatocyte nuclei the Rahman GSE210077 nuclei of the fitted donor roster
#                                        (Workflow 00e), counted from human_rahman_cells.csv.gz
#   12,421 orthologs                     the mouse-human pairs of the <=50 y run of Table S14, which
#                                        Workflow 19 --cohort=human writes (see the note below)
#   <=50 y and >50 y                     the age bands of human_rahman_run_summary.csv, not typed here
#
# ONE NUMBER TO WATCH. "matched on 12,421 orthologs" is the <=50 y run's matched-gene count. The >50 y
# run of the same table matches 12,234 pairs and the all-ages run 12,289, so the one number the box
# prints does not cover both comparisons it sits above. The script recomputes and asserts the <=50 y
# value, because that is what the artwork printed; to make the box describe both bands, change the
# label, not the source.
#
# GEOMETRY, measured from FCGL_Fig2.ai (24 December 2026). The artwork is a PDF whose page is the
# artboard, so the Illustrator positions are the page's own: boxes 90 pt wide on a centre line at
# x = 61.5106, box tops at y = 589.7192, 629.6841, 671.8482 and 703.3132 from the top of the artboard,
# three 0.8 pt grey arrows on the centre line between them, and 0.2 pt rounded box rules. Box sizes,
# corner radii, arrow positions and the heading baselines are the same numbers as Figure 1I's, to
# four decimal places: the two schematics were built from one template and the copy moved sideways.
# Every measurement is kept below and placed in absolute points, as the hard rule for redrawing
# that artwork requires; hard-coded coordinates are correct here, not a smell.
#
# LINE SPACING is regularised, so that the text within each box of 1I and old 2H is spaced the same way;
# the artwork left the third box with bigger gaps between lines. The
# artwork's gaps are irregular -- 5.892 pt under a bold heading and 5.202 pt elsewhere in boxes 1 and
# 4, but 5.512 and 5.660 pt in box 2 and 7.200 pt in box 3. fig2h_regular_baselines() imposes the two
# dominant values on every box and then slides each box's block back so that the midpoint between its
# first and last baseline is where the artwork had it. Box heights and the page size do not change.
#
# TYPE SIZE, and why the panel grows, and why this script does not know about 92%. The artwork sets
# all of old 2H in 6 pt Arial. That is under the paper's own floor: MSP_TEXT_PT is c(7, 9) and
# msp_type_rules() clamps every panel's type into it, so a 6 pt layer would reach the page at 7 pt and
# overrun boxes drawn for 6 pt text. The whole schematic is therefore drawn at FIG2H_SCALE = 7/6:
# every length, gap and radius keeps its proportion and the panel reads exactly as it was, one size
# larger. The link page goes from 95 x 142 pt to 109 x 163 pt, so the link must be repositioned once.
# The 1I link is placed at 92% in Illustrator and old 2H is meant to match; that 92% belongs in the
# artwork and not here, because 7 pt x 0.92 is 6.44 pt and msp_type_rules() would clamp it straight
# back to 7. The panel letter H stays in Illustrator, above the page.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt

FIG2H_SCALE <- 7 / 6            # the artwork is set in 6 pt; the paper's floor is 7 pt
FIG2H_TEXT_PT <- 7
FIG2H_RULE_PT <- .2             # box rule, measured in FCGL_Fig2.ai and the paper's line weight
# 28 December 2026: the three arrows take the paper's one connector arrow, a 0.4 pt shaft with
# msp_page_arrow()'s head (2.76 pt deep, 1.6 pt half-width). msp_arrow_pt() takes the head as the side
# of an equilateral triangle, and 3.2 gives that head to within 0.01 pt. They were the artwork's own
# 0.8 pt shaft and the 2.8 pt head Figure 1I still draws; 1I is the same template and has yet to follow.
FIG2H_ARROW_PT <- .4            # arrow shaft, the paper's one connector weight
FIG2H_HEAD_PT <- 3.2            # arrowhead side, msp_page_arrow()'s head as an equilateral side
FIG2H_ARROW_GREY <- "#555555"   # the artwork's 33% grey
FIG2H_MARGIN_PT <- 2            # clear paper around the drawing, as in every other panel

# Where the drawing sits on the FCGL_Fig2.ai artboard: left, top, width and height in points, width
# and height whole because cairo cuts a page down to whole points. The left and top put the centre
# line back on x = 61.5106 and the first box back on y = 589.7192 once the 2 pt margin is added.
FIG2H_PAGE <- c(7.0106, 587.7192, 109, 163)

## ---- the numbers, and what must still be true of them -----------------------

# The mouse side: the FCG sci-RNA-seq hepatocytes behind the Workflow 02 pseudobulk fit. Counted from
# the tracked per-nucleus zonation score, which is one row per hepatocyte nucleus, and checked mouse by
# mouse against the Workflow 19 atlas export, which was written from the annotated object by a
# different path. The mouse roster is then required to be the roster of the Workflow 02 limma design,
# so a cohort that changed upstream cannot be drawn here as 43 mice.
fig2h_mouse <- function(nuclei = "data/cohorts/fcg/zonation_score_per_nucleus.csv.gz",
                        atlas = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                          "fcg_atlas/FigureS3H_per_mouse.csv")),
                        design = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                          "qc/sample_celltype_design.csv"))) {
  z <- utils::read.csv(nuclei, stringsAsFactors = FALSE)
  msp_require(z, c("X", "sample_name", "group", "zonation_score"), "X")   # X is the nucleus barcode
  a <- utils::read.csv(atlas, stringsAsFactors = FALSE)
  msp_require(a, c("sample_name", "cell_type", "n_nuclei"), c("sample_name", "cell_type"))
  hep <- a[a$cell_type == "Hepatocytes", ]
  d <- utils::read.csv(design, stringsAsFactors = FALSE)
  msp_require(d, c("sample_name", "Hepatocytes"), "sample_name")
  per_mouse <- table(z$sample_name)
  stopifnot(
    "old Figure 2H is drawn for the Four Core Genotypes, four groups of mice" = length(unique(z$group)) == 4L,
    "old Figure 2H's mouse roster is the roster of the Workflow 02 hepatocyte design" =
      setequal(names(per_mouse), d$sample_name) && setequal(names(per_mouse), hep$sample_name),
    "Every mouse of the Workflow 02 design contributes hepatocytes" = all(d$Hepatocytes == 1L),
    "The scored hepatocyte nuclei agree mouse by mouse with the Workflow 19 atlas export" =
      identical(as.integer(per_mouse[hep$sample_name]), as.integer(hep$n_nuclei)),
    "old Figure 2H is drawn for the 43 FCG mice" = length(per_mouse) == 43L)
  list(mice = length(per_mouse), nuclei = sum(per_mouse))
}

# The human side: the Rahman GSE210077 nuclei behind the Workflow 00e donor x zone fits. The nucleus
# table is one row per post-QC nucleus with the hepatocyte call the preprocessing made; the donors it
# covers must be exactly the fitted roster, which is where the 35 comes from (36 eligible donors, less
# Liver-9, which failed nucleus QC). The drawn hepatocyte count is the hepatocyte call itself and not
# the per-donor zone counts, which come to 119,200: eighteen hepatocyte nuclei have no zone.
fig2h_human <- function(cells = "data/external/GSE210077/human_rahman_cells.csv.gz",
                        donors = "data/external/GSE210077/human_rahman_fitted_donors.csv") {
  d <- utils::read.csv(donors, stringsAsFactors = FALSE)
  msp_require(d, c("gsm", "title", "sex", "n_nuclei_post_qc", "fitted_all_ages_min20"), "gsm")
  fitted <- d[d$fitted_all_ages_min20, ]
  c_ <- utils::read.csv(cells, stringsAsFactors = FALSE)
  msp_require(c_, c("cell_id", "donor_id", "sex", "is_hep"), "cell_id")
  stopifnot(
    "old Figure 2H's nucleus table covers exactly the fitted human donors" =
      setequal(c_$donor_id, fitted$title),
    "Every fitted human donor is in one of the two age bands the panel compares" =
      all(fitted$fitted_age_le50_min20 | fitted$fitted_age_gt50_min20),
    "No human donor is counted in both age bands" =
      !any(fitted$fitted_age_le50_min20 & fitted$fitted_age_gt50_min20),
    "The nucleus table holds the post-QC nuclei the donor roster records" =
      nrow(c_) == sum(fitted$n_nuclei_post_qc),
    "old Figure 2H is drawn for the 35 fitted human donors" = nrow(fitted) == 35L,
    "old Figure 2H's human hepatocytes are a part of the post-QC nuclei" = sum(c_$is_hep) < nrow(c_))
  list(donors = nrow(fitted), nuclei = sum(c_$is_hep))
}

# The match itself, as released in Table S14 by Workflow 19 --cohort=human. The drawn count is the
# <=50 y run's matched mouse-human pairs; the table is tied back to the resolved orthologue list and to
# the Workflow 02 mouse t-statistics, so a Table S14 from another run of the pipeline cannot be drawn
# beside this mouse fit without the mismatch stopping the panel. The two age bands and their labels are
# read from the run summary rather than typed, so a change of cut point fails here instead of printing
# a band the fits never used.
fig2h_match <- function(statistics = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                          "supplementary_tables/TableS14_matched_gene_statistics.csv")),
                        orthologs = "data/external/GSE210077/human_rahman_orthologs_resolved.csv",
                        mouse_t = analysis_current(paste0("02_gonadal_sex_and_hepatocyte_gene_expression/",
                          "pseudobulk/tval_full_df.csv")),
                        runs = "data/external/GSE210077/human_rahman_run_summary.csv") {
  s <- utils::read.csv(statistics, stringsAsFactors = FALSE)
  msp_require(s, c("run", "mouse", "human", "mouse_t", "human_t", "contrast"), c("run", "mouse", "contrast"))
  o <- utils::read.csv(orthologs, stringsAsFactors = FALSE)
  # No key: the resolution table also lists mouse genes it could not match, whose human name is NA.
  msp_require(o, c("mouse", "human", "in_data"))
  t_ <- utils::read.csv(mouse_t, stringsAsFactors = FALSE)
  r <- utils::read.csv(runs, stringsAsFactors = FALSE)
  msp_require(r, c("run", "age_setting", "min_age", "max_age", "min_cells", "donors"), "run")

  # The panel's two comparisons are the two age bands of the min20 fits: 0-50 and 51-200 years.
  band <- function(setting) {
    row <- r[r$age_setting == setting & r$min_cells == 20L, ]
    stopifnot("Each age band has one min20 run in the human run summary" = nrow(row) == 1L)
    row
  }
  young <- band("age_le50")
  old <- band("age_gt50")
  stopifnot(
    "The human age bands meet at the cut point the panel prints" =
      young$max_age + 1L == old$min_age && young$min_age == 0L,
    "The <=50 y band is the smaller of the two donor groups" = young$donors < old$donors)

  pairs <- function(run) unique(s[s$run == run, c("mouse", "human")])
  matched <- pairs("age_le50")
  per_contrast <- table(s$run[s$run == "age_le50"], s$contrast[s$run == "age_le50"])
  stopifnot(
    "Table S14's <=50 y run tests the same gene set in every contrast" =
      length(unique(as.integer(per_contrast))) == 1L && as.integer(per_contrast)[1L] == nrow(matched),
    "Every matched pair is a resolved orthologue present in the human data" =
      all(paste(matched$mouse, matched$human) %in% paste(o$mouse[o$in_data], o$human[o$in_data])),
    "Every matched mouse gene is in the Workflow 02 hepatocyte t-statistics" =
      all(matched$mouse %in% t_[[1L]]),
    "No mouse gene is matched to two human genes in the drawn run" = !anyDuplicated(matched$mouse))
  list(orthologs = nrow(matched), young_max_age = young$max_age, old_min_age = old$min_age,
    other_runs = vapply(setdiff(unique(s$run), "age_le50"), function(x) nrow(pairs(x)), integer(1L)))
}

fig2h_numbers <- function() {
  mouse <- fig2h_mouse()
  human <- fig2h_human()
  match <- fig2h_match()
  list(frame = data.frame(mouse_mice = mouse$mice, mouse_hepatocyte_nuclei = mouse$nuclei,
      human_donors = human$donors, human_hepatocyte_nuclei = human$nuclei,
      matched_orthologs = match$orthologs, young_max_age = match$young_max_age,
      old_min_age = match$old_min_age),
    other_runs = match$other_runs)
}

## ---- the drawing ------------------------------------------------------------

# A rounded rectangle as Illustrator draws one: straight sides and quarter-ellipse corners, given by
# the left, top, width and height of the box and the two corner radii. The artwork's corners are
# elliptical (2.836 pt across, 1.57-1.91 pt down), because the rectangles were scaled after rounding.
# The same shape as Figure 1I's boxes; kept here so each panel's script stands on its own.
fig2h_round_rect <- function(left, top, width, height, rx, ry) {
  quarter <- seq(0, pi / 2, length.out = 16L)
  # Each corner runs from the side it starts on to the side it ends on; the four together close the ring.
  corner <- function(cx, cy, sx, sy, reverse = FALSE) {
    arc <- data.frame(x = cx + sx * rx * cos(quarter), y = cy + sy * ry * sin(quarter))
    if (reverse) arc[rev(seq_len(nrow(arc))), ] else arc
  }
  right <- left + width
  bottom <- top + height
  rbind(corner(left + rx, top + ry, -1, -1),                     # left side to top side
    corner(right - rx, top + ry, 1, -1, reverse = TRUE),         # top side to right side
    corner(right - rx, bottom - ry, 1, 1),                       # right side to bottom side
    corner(left + rx, bottom - ry, -1, 1, reverse = TRUE))       # bottom side to left side
}

# Everything below is in artwork points at 6 pt, measured from the left edge of the boxes and the top
# of the first box in FCGL_Fig2.ai; fig2h_panel() scales them to the 7 pt floor and places them on the
# page. Keeping the measurements in the artwork's own units is what lets each be compared with the .ai.
FIG2H_BOX_WIDTH <- 90
FIG2H_CENTRE <- 45                                           # x = 61.5106 on the artboard
FIG2H_BOXES <- data.frame(top = c(0, 39.9649, 82.1290, 113.5940),
  height = c(29.2, 30.835, 20.659, 22.672), ry = c(1.574, 1.852, 1.913, 1.614), rx = 2.836)
FIG2H_ARROWS <- data.frame(from = c(33.2961, 74.4608, 106.9256), to = c(36.8708, 78.0356, 110.5003))

# The baselines as FCGL_Fig2.ai set them, before the spacing rule above. They are kept here rather than
# the regularised values so that each can still be compared with the artwork, and so that the rule
# below is visible as a rule. face is the artwork's: TT0 is Arial-BoldMT, TT1 ArialMT, TT6 Arial-Italic.
FIG2H_LINES <- data.frame(
  box = c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 3L, 3L, 4L, 4L, 4L),
  artwork_baseline = c(7.7989, 13.6909, 18.8929, 24.0949, 48.7632, 54.6552, 60.1675, 65.8272,
    90.3374, 97.5374, 120.8472, 126.7392, 131.9412),
  face = c("bold", rep("plain", 3L), "bold", rep("plain", 3L), rep("plain", 2L), "bold", rep("plain", 2L)),
  slot = c("mouse_head", "mouse_cohort", "mouse_mice", "mouse_nuclei", "human_head", "human_source",
    "human_donors", "human_nuclei", "match_statistic", "match_orthologs", "contrast_head",
    "contrast_gonadal", "contrast_age"), stringsAsFactors = FALSE)

# The spacing rule: within a box the gap from a bold heading to the next line is
# FIG2H_HEAD_GAP and every other line-to-line gap is FIG2H_LINE_GAP, these being the two gaps the
# regular boxes of the artwork already use. The block is then re-centred on the midpoint the box is
# given below, so each box keeps the vertical position it was drawn in.
FIG2H_HEAD_GAP <- 5.892
FIG2H_LINE_GAP <- 5.202

# The midpoint each box's regularised block is centred on, old 2H being formatted the same as 1I.
# Three of the four are the midpoint between that box's own first and last artwork
# baseline, which is also what Figure 1I uses; box 3 is Figure 1I's midpoint rather than old 2H's own,
# because FCGL_Fig2.ai drew that one block a point higher in an otherwise identical box (same top,
# same height) and the two panels sit side by side in the paper. It moves box 3 down 1.0001 pt.
FIG2H_BOX_CENTRE <- c(15.9469, 57.2952, 94.9375, 126.3942)

fig2h_regular_baselines <- function(lines = FIG2H_LINES, centres = FIG2H_BOX_CENTRE) {
  lines$baseline <- NA_real_
  for (b in unique(lines$box)) {
    i <- which(lines$box == b)
    gaps <- ifelse(lines$face[i][-length(i)] == "bold", FIG2H_HEAD_GAP, FIG2H_LINE_GAP)
    offsets <- c(0, cumsum(gaps))
    lines$baseline[i] <- offsets - mean(range(offsets)) + centres[b]
  }
  stopifnot(
    "Each box of old Figure 2H is centred on the midpoint it is given" =
      all(abs(vapply(split(lines, lines$box), function(x) mean(range(x$baseline)), numeric(1L)) -
        centres) < 1e-9),
    "old Figure 2H's lines stay in the order the artwork set them" =
      all(diff(lines$baseline) > 0),
    # Box 3 moves furthest, by the 1.0001 pt its centre was shifted onto Figure 1I's plus the 0.9990
    # pt the spacing rule itself costs its two lines; every other line moves under half a point.
    "No line of old Figure 2H moves more than two and a half points from where it was drawn" =
      max(abs(lines$baseline - lines$artwork_baseline)) < 2.5)
  lines
}

# A line is a run of pieces, each with its own face, so that the italic gene-free statistic of box 3
# reads "Per-gene sex t in hepatocytes" with only the t italic, as FCGL_Fig2.ai sets it. The Pnpla3 design schematic's
# schematics place a two-face title the same way: measure each piece and butt them together.
fig2h_labels <- function(numbers) {
  count <- function(x) formatC(as.integer(x), format = "d", big.mark = ",")
  piece <- function(...) data.frame(text = c(...), face = "plain", stringsAsFactors = FALSE)
  one <- function(text, face = "plain") data.frame(text = text, face = face, stringsAsFactors = FALSE)
  list(
    mouse_head = one("Mouse liver", "bold"),
    mouse_cohort = one("Four Core Genotypes"),
    mouse_mice = one(paste(count(numbers$mouse_mice), "mice")),
    mouse_nuclei = one(paste(count(numbers$mouse_hepatocyte_nuclei), "hepatocyte nuclei")),
    human_head = one("Human liver", "bold"),
    human_source = one("Rahman et al. 2026"),            # the citation scripts/workflows/30_table_s30.py uses
    human_donors = one(paste(count(numbers$human_donors), "donors")),
    human_nuclei = one(paste(count(numbers$human_hepatocyte_nuclei), "hepatocyte nuclei")),
    match_statistic = rbind(one("Per-gene sex "), one("t", "italic"), one(" in hepatocytes")),
    match_orthologs = one(paste("matched on", count(numbers$matched_orthologs), "orthologs")),
    contrast_head = one("Two comparisons", "bold"),
    contrast_gonadal = one("1) gonadal vs chromosomal sex"),
    # "\u2264" is the artwork's own glyph, set from the ArialMT subset of FCGL_Fig2.ai.
    contrast_age = one(sprintf("2) donors \u2264%d y vs >%d y",
      as.integer(numbers$young_max_age), as.integer(numbers$young_max_age))))
}

fig2h_line_width <- function(run, size) sum(vapply(seq_len(nrow(run)), function(i)
  msp_width_pt(run$text[i], size, run$face[i]), numeric(1L)))

# One line, centred on x, each piece drawn from the left edge of the piece before it.
fig2h_line_layers <- function(run, x, y, size) {
  widths <- vapply(seq_len(nrow(run)), function(i)
    msp_width_pt(run$text[i], size, run$face[i]), numeric(1L))
  left <- x - sum(widths) / 2 + c(0, cumsum(widths)[-length(widths)])
  lapply(seq_len(nrow(run)), function(i)
    msp_text_pt(left[i], y, run$text[i], size, hjust = 0, fontface = run$face[i]))
}

fig2h_panel <- function(numbers) {
  k <- FIG2H_SCALE
  left <- FIG2H_PAGE[1L] + FIG2H_MARGIN_PT
  top <- FIG2H_PAGE[2L] + FIG2H_MARGIN_PT
  width <- FIG2H_BOX_WIDTH * k
  centre <- left + FIG2H_CENTRE * k

  lines <- fig2h_regular_baselines()
  runs <- fig2h_labels(numbers)[lines$slot]
  lines$label <- vapply(runs, function(r) paste(r$text, collapse = ""), character(1L))
  lines$width <- vapply(runs, fig2h_line_width, numeric(1L), size = FIG2H_TEXT_PT)
  # The drawing has to hold the numbers it is given, not the ones it was measured with. A longer count
  # or a renamed cohort fails here instead of running over a box rule in the artwork.
  stopifnot(
    "Every line of old Figure 2H fits its box with a point and a half of clearance on each side" =
      all(lines$width + 3 <= width),
    "old Figure 2H's drawing fits its page" =
      max(FIG2H_BOXES$top + FIG2H_BOXES$height) * k + 2 * FIG2H_MARGIN_PT <= FIG2H_PAGE[4L] &&
      width + 2 * FIG2H_MARGIN_PT <= FIG2H_PAGE[3L],
    # As in Figure 1I: each line has to sit inside the box it belongs to, with room for the cap height
    # above the first baseline, so a regularised block that outgrew its box stops here.
    "old Figure 2H's text stays inside its own box" =
      all(lines$baseline - 4.3 > FIG2H_BOXES$top[lines$box] &
        lines$baseline < (FIG2H_BOXES$top + FIG2H_BOXES$height)[lines$box]),
    "old Figure 2H's lines are spaced by the panel's two gaps and nothing else" =
      all(round(diff(lines$baseline)[diff(lines$box) == 0L], 4L) %in%
        round(c(FIG2H_HEAD_GAP, FIG2H_LINE_GAP), 4L)))

  boxes <- do.call(rbind, lapply(seq_len(nrow(FIG2H_BOXES)), function(i) {
    box <- FIG2H_BOXES[i, ]
    corners <- fig2h_round_rect(left, top + box$top * k, width, box$height * k, box$rx * k, box$ry * k)
    cbind(corners, box = i)
  }))
  layers <- c(
    list(ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = box), fill = "white",
      colour = "black", linewidth = msp_pt_to_linewidth(FIG2H_RULE_PT))),
    list(msp_arrow_pt(centre, top + FIG2H_ARROWS$from * k, centre, top + FIG2H_ARROWS$to * k,
      FIG2H_ARROW_PT, FIG2H_HEAD_PT, colour = FIG2H_ARROW_GREY)),
    unlist(lapply(seq_len(nrow(lines)), function(i)
      fig2h_line_layers(runs[[i]], centre, top + lines$baseline[i] * k, FIG2H_TEXT_PT)),
      recursive = FALSE))
  msp_artboard_panel(layers, list(numbers = numbers,
    lines = lines[c("box", "slot", "label", "artwork_baseline", "baseline", "width")]), FIG2H_PAGE)
}

## ---- run --------------------------------------------------------------------

fig2h_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: human_liver_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/orphaned_panels"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  computed <- fig2h_numbers()
  numbers <- computed$frame
  panel <- fig2h_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "old_Figure2H"), panel$width, panel$height, panel$bg)
  message(sprintf("old_Figure2H  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height,
    FIG2H_PAGE[3L], FIG2H_PAGE[4L]))
  print(numbers)
  message("Matched orthologs in the runs the panel does not print: ",
    paste(sprintf("%s %s", names(computed$other_runs),
      formatC(computed$other_runs, format = "d", big.mark = ",")), collapse = ", "))
  invisible(panel)
}

if (sys.nframe() == 0L) fig2h_run()
