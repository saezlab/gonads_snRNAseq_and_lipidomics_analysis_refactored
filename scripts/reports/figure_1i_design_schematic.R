# Figure 1I: the mouse-liver-to-human-plasma matching schematic, drawn from the repository.
#
#   Rscript scripts/reports/figure_1i_design_schematic.R                 # to results/figure_panels/Figure1/
#   Rscript scripts/reports/figure_1i_design_schematic.R --output=DIR    # to a scratch directory
#
# 1I was the last hand-made panel of Figure 1. It is four boxes of text joined by three arrows, and
# every number in it comes from this repository, so the paper's hard rule applies to it like any other
# panel: derived from scripts and data here, written to results/figure_panels/, linked into Illustrator
# and never embedded. Nothing below is traced or copied from the artwork
# except geometry; the five numbers are recomputed on every run and asserted before they are drawn.
# This is why the panel is worth scripting: FCGL_Fig1.ai printed 14,831 donors until 24 December 2026,
# a number no file in this repository supports (see data/external/beyene_2020/PROVENANCE.md).
#
#   43 mice, 1,069 lipid features  the Four Core Genotypes liver lipidome, through
#                                  fcg_lipidome_reference(), which also checks it against Workflow 03
#   747 lipid species              Beyene et al. 2020 S1 Data, the AusDiab species of its Fig 1B-D
#                                  plus PC(28:0), which only the S5 Table carries
#   10,339 donors                  AusDiab, the sample of Beyene's sex-versus-lipid model (its Fig 1
#                                  and Fig 2 legends). Busselton was dropped on 27 December 2026
#   22 classes, 305 compositions   the released Table S3b, which Workflow 19 writes from the match
#
# GEOMETRY, measured from FCGL_Fig1.ai (24 December 2026). The artwork is a PDF whose page is the
# artboard, so the Illustrator positions are the page's own: boxes 90 pt wide on a centre line at
# x = 69.49, box tops at y = 591.86, 631.82, 673.99 and 705.45 from the top of the artboard, three
# 0.8 pt grey arrows on the centre line between them, and 0.2 pt rounded box rules. Every one of those
# measurements is kept below and placed in absolute points, as the hard rule for redrawing that
# artwork requires; hard-coded coordinates are correct here, not a smell.
#
# TYPE SIZE, and why the panel grows. The artwork sets all of 1I in 6 pt Arial. That is under the
# paper's own floor: MSP_TEXT_PT is c(7, 9) and msp_type_rules() clamps every panel's type into it, so
# a 6 pt layer would reach the page at 7 pt and overrun boxes drawn for 6 pt text ("2) after vs before
# menopause" is 78.4 pt wide at 6 pt and 91.4 pt at 7 pt, against a 90 pt box). The whole schematic is
# therefore drawn at FIG1I_SCALE = 7/6: every length, gap and radius keeps its proportion and the panel
# reads exactly as it was, one size larger. The page is 109 x 163 pt, and its placement, together with
# the panel letter above it, is set by the Figure 1 row of results/figure_panels/main_figure_layout.csv.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_require
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_arrow_pt
source("scripts/core/followup_pseudobulk.R")          # followup_cell_design, the FCG limma design
suppressPackageStartupMessages(source("scripts/core/fcg_lipidome_reference.R"))

FIG1I_SCALE <- 7 / 6            # the artwork is set in 6 pt; the paper's floor is 7 pt
FIG1I_TEXT_PT <- 7
FIG1I_RULE_PT <- .2             # box rule, measured in FCGL_Fig1.ai and the paper's line weight
FIG1I_ARROW_PT <- .4            # the paper's one connector weight (28 Dec 2026; was .8 in FCGL_Fig1.ai)
FIG1I_HEAD_PT <- 3.2            # arrowhead side = msp_page_arrow()'s head (was 2.8 in the artwork)
FIG1I_ARROW_GREY <- "#555555"   # the artwork's 33% grey
FIG1I_MARGIN_PT <- 2            # clear paper around the drawing, as in every other panel

# Where the drawing sits on the FCGL_Fig1.ai artboard: left, top, width and height in points, width
# and height whole because cairo cuts a page down to whole points. The left and top put the centre
# line back on x = 69.49 and the first box back on y = 591.86 once the 2 pt margin is added.
FIG1I_PAGE <- c(14.99, 589.8568, 86, 176)

## ---- the numbers, and what must still be true of them -----------------------

# The Four Core Genotypes liver lipidome behind every mouse number in Figure 1. fcg_lipidome_reference()
# is the same reader Workflow 19 uses for Figure 1J, and it already refuses to return anything
# whose effects disagree with the released Workflow 03 contrast, so a silent change upstream stops here.
fig1i_mouse <- function() {
  fcg <- fcg_lipidome_reference(fcg_lipidome_inputs())
  audit <- fcg$audit
  stopifnot(
    "Figure 1I is drawn for the 43 mice with both lipidomics and RNA" = audit$fcg_mice == 43L,
    "Figure 1I's mouse box counts measured features, which outnumber the matched species" =
      audit$fcg_features > audit$fcg_sum_compositions)
  list(mice = audit$fcg_mice, species = audit$fcg_features,
    sum_compositions = sort(fcg$fit$lipid))
}

# Beyene et al. 2020: the lipid species AusDiab measured. Since 27 December 2026 the comparison is
# AusDiab only, so this is no longer the 563 species of the S5 Table (those are the ones Busselton
# measured too) but the 746 species of the S1 Data sheets behind Beyene's Figure 1B-D, plus PC(28:0),
# which those sheets omit and the S5 Table's AusDiab columns carry. Read from the committed CSV
# conversions in data/external/, with the same header labels beyene_read_effects() guards on the
# workbook, so a re-exported table that moved a column fails here instead of printing a wrong count.
fig1i_human_species <- function(directory = "data/external/beyene_2020") {
  sheets <- file.path(directory, paste0("journal.pbio.3000870.s037__Fig_1", c("B", "C", "D"), ".csv"))
  species <- unlist(lapply(sheets, function(path) {
    raw <- utils::read.csv(path, header = FALSE, colClasses = "character", check.names = FALSE)
    stopifnot("A Beyene Figure 1 sheet still has its published column headings" =
      raw[[2L]][2L] == "Lipid species" && grepl("men relative to women", raw[[3L]][2L]))
    raw[[2L]][-(1:2)]
  }), use.names = FALSE)
  s5 <- utils::read.csv(file.path(directory, "journal.pbio.3000870.s024.csv"), header = FALSE,
    colClasses = "character", check.names = FALSE)
  stopifnot(
    "Beyene S5 Table still has its published column headings" =
      s5[[2L]][3L] == "Lipid species" && s5[[3L]][2L] == "AusDiab cohort" &&
      grepl("men relative to women", s5[[3L]][3L]))
  only_in_s5 <- setdiff(s5[[2L]][-(1:3)], species)
  stopifnot(
    "Beyene's Figure 1B-D sheets list 746 AusDiab lipid species" =
      length(species) == 746L && !anyNA(species) && !anyDuplicated(species),
    "PC(28:0) is the one S5 Table species those sheets leave out" =
      identical(only_in_s5, "PC(28:0)"))
  c(species, only_in_s5)
}

# Donors. The panel prints the sample of Beyene's sex-versus-lipid model, which is the only model the
# matched effects come from. Since 27 December 2026 that is AusDiab alone, so the panel prints 10,339
# rather than the 14,546 of the two cohorts together. AusDiab's model n is also its characterised n
# and is recomputed here from the S16 Table, so the printed count is not simply read off
# cohort_model_n.csv. Adding the characterised counts of both cohorts instead is how 14,831 reached
# the artwork.
fig1i_donors <- function(characteristics = "data/external/beyene_2020/journal.pbio.3000870.s035.csv",
                         cohorts = "data/external/beyene_2020/cohort_model_n.csv") {
  s16 <- utils::read.csv(characteristics, header = FALSE, colClasses = "character", check.names = FALSE)
  stopifnot(
    "Beyene S16 Table still has its published column headings" =
      s16[[2L]][2L] == "AusDiab cohort" && s16[[4L]][2L] == "Busselton cohort" &&
      s16[[3L]][3L] == "Women" && s16[[5L]][3L] == "Women" && s16[[1L]][4L] == "Sex, n")
  counted <- c(AusDiab = sum(as.integer(unlist(s16[4L, 2:3]))),
    Busselton = sum(as.integer(unlist(s16[4L, 4:5]))))
  d <- utils::read.csv(cohorts, stringsAsFactors = FALSE)
  msp_require(d, c("cohort", "participants_characterised", "participants_in_sex_model", "source"), "cohort")
  d <- d[d$cohort == "AusDiab", ]
  stopifnot(
    "Figure 1I is drawn for AusDiab" = identical(d$cohort, "AusDiab"),
    "The characterised count matches Beyene's S16 Table" =
      identical(as.integer(d$participants_characterised), as.integer(counted[["AusDiab"]])),
    "AusDiab's model sample is not larger than the participants it characterised" =
      all(d$participants_in_sex_model <= d$participants_characterised),
    "AusDiab's sex model uses every characterised participant" =
      d$participants_in_sex_model == counted[["AusDiab"]])
  list(total = sum(d$participants_in_sex_model), cohorts = d)
}

# The match itself, as released in Table S3b by Workflow 19. The drawn counts are the table's own rows
# and classes, and the table is tied back to the lipidome read above, so a Table S3b from another run
# of the pipeline cannot be drawn beside this mouse lipidome without the mismatch stopping the panel.
fig1i_match <- function(mouse, species,
                        path = analysis_current(paste0("01_gonadal_sex_and_hepatic_lipid_homeostasis/",
                          "supplementary_tables/TableS3b_human_plasma_lipidome_comparison.csv"))) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  msp_require(d, c("lipid", "class", "n_fcg_features", "beyene_names"), "lipid")
  beyene <- trimws(unlist(strsplit(d$beyene_names, ";", fixed = TRUE)))
  stopifnot(
    # Ether classes are counted apart ("LPC O-" is not "LPC"), which is why the class is the head of
    # the composition rather than its first word, and why the panel can say 22 and Figure 1D say 14.
    "Table S3b's classes are the head of each species name" = all(startsWith(d$lipid, d$class)),
    "Every matched composition is in the mouse lipidome this panel counts" =
      all(d$lipid %in% mouse$sum_compositions),
    "Every matched composition uses species from the Beyene table this panel counts" =
      all(beyene %in% species),
    "The matched compositions do not use more mouse features than were measured" =
      sum(d$n_fcg_features) <= mouse$species)
  list(compositions = nrow(d), classes = length(unique(d$class)))
}

fig1i_numbers <- function() {
  mouse <- fig1i_mouse()
  species <- fig1i_human_species()
  donors <- fig1i_donors()
  match <- fig1i_match(mouse, species)
  data.frame(mouse_mice = mouse$mice, mouse_lipid_species = mouse$species,
    human_donors = donors$total, human_lipid_species = length(species),
    matched_classes = match$classes, matched_sum_compositions = match$compositions)
}

## ---- the drawing ------------------------------------------------------------

# A rounded rectangle as Illustrator draws one: straight sides and quarter-ellipse corners, given by
# the left, top, width and height of the box and the two corner radii. The artwork's corners are
# elliptical (2.836 pt across, 1.57-1.91 pt down), because the rectangles were scaled after rounding.
fig1i_round_rect <- function(left, top, width, height, rx, ry) {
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

# 31 December 2026: narrower boxes, equal gaps and longer arrows, and a line more in boxes 3 and 4; the rest is the artwork's.
# Everything below is in artwork points at 6 pt, measured from the left edge of the boxes and the top
# of the first box in FCGL_Fig1.ai; fig1i_panel() scales them to the 7 pt floor and places them on the
# page. Keeping the measurements in the artwork's own units is what lets each be compared with the .ai.
FIG1I_BOX_WIDTH <- 70
FIG1I_CENTRE <- 35                                      # half the box width; 90 pt wide boxes until 31 December 2026
FIG1I_BOXES <- data.frame(top = c(0, 40.7, 83.035, 115.194),
  height = c(29.2, 30.835, 20.659, 22.672 + 5.202 + 4), ry = c(1.574, 1.852, 1.913, 1.614), rx = 2.836)
FIG1I_ARROWS <- data.frame(from = c(29.2, 71.535, 103.694) + 1.886, to = c(40.7, 83.035, 115.194) - 1.886)

# label is filled in from the recomputed numbers; face and box are the artwork's. The baselines are
# NOT taken one by one from the artwork any more: the text within each box of 1I and old 2H is spaced
# the same way, where the artwork left the third box with bigger gaps between lines. The artwork
# sets box 3 on a 7.2 pt line and box 2 on 5.5123 and 5.6597,
# against 5.202 everywhere else, so the same two-line run reads looser in one box than another. One
# rule now sets every gap: 5.892 pt below a bold heading, 5.202 pt between any other two lines, both
# the dominant measured values in FCGL_Fig1.ai. Each box's block is then re-centred on the midpoint
# the artwork gave it (FIG1I_BOXES$centre), so the boxes keep their position, height and balance and
# the page does not change size. Boxes 1 and 4 already followed the rule and come out unmoved; the
# last line of box 2 rises 0.768 pt and box 3's two lines close up by 2.0 pt around their midpoint.
FIG1I_GAP_HEAD <- 5.892                                      # bold heading to the line below it
FIG1I_GAP_LINE <- 5.202                                      # any other line to the line below it
FIG1I_GAP_SEX <- 7.4                                         # above and below the line with the two sex symbols
FIG1I_LINES <- data.frame(
  box = c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 4L),
  face = c("bold", rep("plain", 3L), "bold", rep("plain", 3L), rep("plain", 2L), "bold", rep("plain", 3L)),
  slot = c("mouse_head", "mouse_cohort", "mouse_mice", "mouse_species", "human_head", "human_source",
    "human_donors", "human_species", "match_first", "match_second", "contrast_head",
    "contrast_sex", "contrast_menopause", "contrast_menopause_2"), stringsAsFactors = FALSE)

# The midpoint between a box's first and last baseline in FCGL_Fig1.ai, which the regularised block
# keeps: box 1 (7.7985, 24.0945), box 2 (48.7633, 65.8273), box 3 (91.3375, 98.5375), box 4
# (120.8468, 131.9408). This is the only thing the per-line artwork baselines are still used for.
FIG1I_BOXES$centre <- c(15.9465, 57.2953 + .7351, 94.9375 + .9059, 126.3938 + 1.6 + 2.601 + 2)

# The baselines, in artwork points, from the one spacing rule above.
fig1i_baselines <- function(lines = FIG1I_LINES, boxes = FIG1I_BOXES) {
  gap <- ifelse(lines$face == "bold", FIG1I_GAP_HEAD, FIG1I_GAP_LINE)
  sexes <- which(lines$slot == "contrast_sex"); gap[c(sexes - 1L, sexes)] <- FIG1I_GAP_SEX
  unlist(lapply(split(seq_len(nrow(lines)), lines$box), function(i) {
    # The gap belongs to the line above, so the first line of a box starts the run at zero.
    offset <- cumsum(c(0, gap[i][-length(i)]))
    boxes$centre[lines$box[i[1L]]] - max(offset) / 2 + offset
  }), use.names = FALSE)
}

fig1i_labels <- function(numbers) {
  count <- function(x) formatC(x, format = "d", big.mark = ",")
  c(mouse_head = "Mouse liver", mouse_cohort = "Four Core Genotypes",
    mouse_mice = paste(count(numbers$mouse_mice), "mice"),
    mouse_species = paste(count(numbers$mouse_lipid_species), "lipid features"),
    human_head = "Human plasma", human_source = "Beyene et al. 2020",
    human_donors = paste(count(numbers$human_donors), "donors"),
    human_species = paste(count(numbers$human_lipid_species), "lipid species"),
    # The two lines of box 3 break between the clauses, not inside the second count: "match on 22
    # classes and" / "305 lipid species", so neither number is separated from the noun it counts.
    match_first = sprintf("match on %s classes", count(numbers$matched_classes)),
    match_second = sprintf("and %s lipid species", count(numbers$matched_sum_compositions)),
    contrast_head = "Two comparisons",
    # Singular, as Figure 1J's column headings write the same two contrasts.
    contrast_sex = "1) \u2642 vs \u2640", contrast_menopause = "2) after vs before", contrast_menopause_2 = "menopause")
}

fig1i_panel <- function(numbers) {
  k <- FIG1I_SCALE
  left <- FIG1I_PAGE[1L] + FIG1I_MARGIN_PT
  top <- FIG1I_PAGE[2L] + FIG1I_MARGIN_PT
  width <- FIG1I_BOX_WIDTH * k
  centre <- left + FIG1I_CENTRE * k

  lines <- FIG1I_LINES
  lines$baseline <- fig1i_baselines(lines)
  lines$label <- unname(fig1i_labels(numbers)[lines$slot])
  lines$width <- vapply(seq_len(nrow(lines)), function(i)
    msp_width_pt(lines$label[i], FIG1I_TEXT_PT, lines$face[i]), numeric(1L))
  # The drawing has to hold the numbers it is given, not the ones it was measured with. A longer count
  # or a renamed cohort fails here instead of running over a box rule in the artwork.
  stopifnot(
    "Every line of Figure 1I fits its box with a point and a half of clearance on each side" =
      all(lines$width + 3 <= width),
    "Figure 1I's drawing fits its page" =
      max(FIG1I_BOXES$top + FIG1I_BOXES$height) * k + 2 * FIG1I_MARGIN_PT <= FIG1I_PAGE[4L] &&
      width + 2 * FIG1I_MARGIN_PT <= FIG1I_PAGE[3L],
    # Stronger than it was: each line has to sit inside the box it belongs to, with room for the cap
    # height above the first baseline, so a regularised block that outgrew its box stops here.
    "Figure 1I's text stays inside its own box" =
      all(lines$baseline - 4.3 > FIG1I_BOXES$top[lines$box] &
        lines$baseline < (FIG1I_BOXES$top + FIG1I_BOXES$height)[lines$box]),
    "Figure 1I's lines are spaced by the panel's three gaps and nothing else" =
      all(round(diff(lines$baseline)[diff(lines$box) == 0L], 4L) %in%
        round(c(FIG1I_GAP_HEAD, FIG1I_GAP_LINE, FIG1I_GAP_SEX), 4L)))

  boxes <- do.call(rbind, lapply(seq_len(nrow(FIG1I_BOXES)), function(i) {
    box <- FIG1I_BOXES[i, ]
    corners <- fig1i_round_rect(left, top + box$top * k, width, box$height * k, box$rx * k, box$ry * k)
    cbind(corners, box = i)
  }))
  figure_left <- fig1_layout_at("Fig1I")[["left_pt"]]   # the arrows stand on the page grid of Figure 1
  arrow_x <- fig1_snap(centre - FIG1I_PAGE[1L] + figure_left) - figure_left + FIG1I_PAGE[1L]
  sexes <- lines$slot == "contrast_sex"
  layers <- list(
    ggplot2::geom_polygon(data = boxes, ggplot2::aes(x, y, group = box), fill = "white", colour = "black",
      linewidth = msp_pt_to_linewidth(FIG1I_RULE_PT)),
    msp_arrow_pt(arrow_x, top + FIG1I_ARROWS$from * k, arrow_x, top + FIG1I_ARROWS$to * k,
      FIG1I_ARROW_PT, FIG1I_HEAD_PT, colour = FIG1I_ARROW_GREY),
    msp_text_pt(centre, top + lines$baseline[!sexes] * k, lines$label[!sexes], FIG1I_TEXT_PT, fontface = lines$face[!sexes]))
  layers <- c(layers, fig1_plain_sex_line(lines$label[sexes], centre, top + lines$baseline[sexes] * k, FIG1I_TEXT_PT))
  msp_artboard_panel(layers, list(numbers = numbers, lines = lines[c("slot", "label", "width")]), FIG1I_PAGE)
}

## ---- run --------------------------------------------------------------------

fig1i_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_1i_design_schematic.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure1"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  numbers <- fig1i_numbers()
  panel <- fig1i_panel(numbers)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure1I"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure1I  %.2f x %.2f mm (%g x %g pt)", panel$width, panel$height,
    FIG1I_PAGE[3L], FIG1I_PAGE[4L]))
  print(numbers)
  invisible(panel)
}

if (sys.nframe() == 0L) fig1i_run()
