# Figure 2G, 2H and old 3G: the enzyme-knockdown read-outs, one row per depleted gene across all three.
#
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R                 # to results/figure_panels/Figure2/
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. A row is one knocked-down gene and reads left to right as one sentence: the gene,
# named at the far left; its transcript was depleted (page E, Figure 2G); the sphingolipids of its own N-acyl lengths
# moved away from the control (page F, Figure 2H); and its own lipid set moved and the comparison set did
# not (page G, old Figure 3G, which left the figure and is kept in orphaned_panels/).
# The gene is named in the color of its gonadal bias in hepatocytes, at the left of E, and that color marks its knockdown in all three panels. Gray is the control in E and the comparison set in G.
#
# THE ROW ORDER IS THE BIAS. Cers6 and Sgms1 are female-biased in hepatocytes, Elovl1 and Scd1
# male-biased, and the rows run in that order (James, 27 December 2026). E, F and G share FKA_ARMS,
# so the three panels can only move together.
#
# ONE SET OF ROWS. Each panel is its own page, drawn in absolute page points. The four rows take
# their heights from FKA_ROW_TOP and FKA_ROW_HEIGHT, which 2G and 2H share, so a row is level across
# them by construction; old 3G keeps the rows it had. Every plot has its own axes; the tick labels of the x
# axes, which are the same in all four rows, are printed under the last one.
#
# THE PLOT TOPS CARRY THE LETTERS. The top of the first row stands FKA_ROW_TOP[1] below the page top,
# and the layout sets the letters H and I on that line. The p values of E stand in the clear
# band above each row.
#
# E IS BALANCED ON ITS INK. The turned knockdown names, siCers6 to siScd1, stand at the
# far left on the figure's own margin. The plot stands to their right with the same white space either
# side of it as the ink of Figure 2H leaves on its own side - FKA_PLOT_CLEAR_PT, measured ink to ink -
# so the panel is not read as a plot shoved against its labels. The names never move; only the plot does.
#
# F IS A CONTRAST, NOT AN ABUNDANCE. Each point is one well read against the control well of its own
# replicate block: the difference of mean log2 TIC-normalized abundance over the sphingolipid species
# of one N-acyl length. Zero is the control, the bar is the mean of the four wells, and the axis is the
# same in every row. The well-level abundances are written to FKA_SOURCE_DATA, and fkb_abundance()
# asserts that the mean of the four differences is the mean logFC of the same species in Table S15.
#
# G IS THE TEST, AND ONLY THE TEST. Each row draws the two groups of its own named rank-sum
# test - the gene's expected lipids and the comparison lipids that test was run against - and prints
# that one p value. The comparison group differs by row, so each row says which it was.
#
# G PUTS ITS WORDS BESIDE THE PLOT, NOT OVER IT. The x axis is a third of the width it had, and the
# room that frees carries the text: three lines a row, left-aligned on one edge in the column right
# of the axis, centred on the row they belong to. Nothing is printed above a row or under the foot,
# so a row reads straight across from its own cloud to its own words. The survey of all eighteen
# classes, arm by arm, is drawn by scripts/reports/enzyme_knockdown_class_survey.R.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/saved_panels_networks.R")   # msp_artboard_panel, msp_text_pt, msp_line_pt
source("scripts/reports/cohort_panel_io.R")
source("scripts/reports/cohort_panels_assay_reference.R")
source("scripts/reports/cohort_panels_assay_transcripts.R")
source("scripts/reports/knockdown_block_common.R")

# The four genes the figure follows: female-biased in hepatocytes first, then male-biased.
FKA_ARMS <- c("Cers6", "Sgms1", "Elovl1", "Scd1")

# The one named set each row is about, and the short name its column carries. The C16:0 set is
# a target of two arms - Cers6 makes those species and Sgms1 was expected to leave them alone -
# so the row's set is named here rather than taken as "whichever own cell the table holds".
FKA_OWN_SET <- c(Cers6 = "C16:0 N-acyl sphingolipid", Sgms1 = "Sphingomyelin",
                 Elovl1 = "C24+ N-acyl sphingolipid", Scd1 = "Glycerolipid with 16:1 or 18:1")
FKA_SET_LABEL <- c(Cers6 = "C16:0 N-acyl", Sgms1 = "SM", Elovl1 = "C24+ N-acyl",
                   Scd1 = "16:1/18:1")
# What each test compared its set with, named as the test itself names it.
FKA_REFERENCE_LABEL <- c("Other N-acyl", "All other lipids", "Other glycerolipid", "Other N-acyl")
names(FKA_REFERENCE_LABEL) <- FKB_TEST

FKA_TINT_RULE <- NULL           # the tint rule of Figure 2H, filled in by fka_tints() and written by fka_run()
FKA_SOURCE_DATA <- file.path(FKB_KD, "source_data/Figure2H_points.csv")
FKA_YLIM <- 25            # G draws a species beyond +/- this t on the limit
FKA_CHANGE <- c(-1.6, 1.6)       # F's y axis, knockdown minus control in log2
FKA_SEED <- 11L

## ---- the pages, in points ----------------------------------------------------

FKA_ROW_HEIGHT <- 38.5
# 14 -> 28 pt on 29 December 2026 (James: "increase the distance between each of the four rows in D-F so
# its easier to appreciate that each one is a different RNAi condition").
FKA_ROW_GAP <- 6
FKA_ROW_TOP <- 12 + (seq_along(FKA_ARMS) - 1L) * (FKA_ROW_HEIGHT + FKA_ROW_GAP)
FKA_BLOCK <- c(FKA_ROW_TOP[1L], max(FKA_ROW_TOP) + FKA_ROW_HEIGHT)
FKA_HEIGHT_PT <- 209
# F came down from 173 to 145 pt on 28 December 2026, when the four bars per chain length were
# dropped (James: "i dont like the bar plots as they use alot of space to show four points side by
# side"). A cell no longer has to be wide enough to read a bar across, only wide enough for the four
# wells and their mean tick, so the nine lengths pack into a 113.5 pt axis instead of a 141.5 pt one.
FKA_WIDTH_PT <- c(E = 82, F = 230, G = 126)
FKA_RIGHT_X <- FKA_WIDTH_PT - c(3, 18.5, 3)          # the right end of each x axis
FKA_NAME_X <- 11.5                                # baseline of the turned gene names, on E

# The white space Figure 2's second row leaves between the ink of one panel and the ink of the next
# (main_figure_layout.csv: 25.31 pt). Until 28 December 2026 panel E set its plot that same distance
# from its own turned gene names, so that the plot had equal white either side of it. James read the
# result as a fault rather than as symmetry - "bring plots closer to left row titles (Cers6 KD etc)
# as theres a large white gap" - so the names' clearance is now its own number and the 13.31 pt it
# gives back goes into E's x axis rather than into the margin.
FKA_PLOT_CLEAR_PT <- 25.31
FKA_NAME_CLEAR_PT <- 5

FKA_TITLE_X <- c(E = NA, F = 8.5, G = 8.5)        # baseline of the turned y axis titles
FKA_AXIS_X <- c(E = NA, F = 28.5, G = 28.5)       # the y axis line of each page

# G's x axis is a fraction of the width it had, and the room that frees carries its text (James,
# 27 December 2026: "3f: make the x axis 3x narrower; move all the text to the right of the x axis,
# still aligned with the four rows"; then 28 December: "fig3f: make the x axis narrower"). The axis
# it is a fraction of is the one the panel drew before, which ran from FKA_AXIS_X["G"] to 3 pt
# inside a 263 pt page.
#
# The share is not a round number because it is not a free choice: G is the panel the second row
# takes its slack from. That row now holds four panels, not three - the design schematic joined it
# when the arm-expression panel took the end of the top row - and with 25 pt between neighbouring
# ink and the figure's own 21.315 pt margins, 147.92 pt of ink is what is left for G. The text
# block and the page's right edge both ride on FKA_RIGHT_X, so narrowing the axis by one point
# narrows the panel's ink by one point and nothing else moves.
FKA_TITLE_PT <- 8
FKA_TEXT_PT <- 7
FKA_AXIS_PT <- MSP_AXIS_PT
FKA_TICK <- .8 * 72 / 25.4                        # msp_theme's tick length
FKA_CAP <- .716                                   # Arial's capital height
FKA_DESCENDER <- .212                             # and its descender, below the baseline
FKA_ABOVE <- 2.8                                  # a label in the clear band stands this far above a row

# The axis is not chosen, it is what is left: the panel's ink runs from the cap of its turned y axis
# title to the right edge of its widest line of text, and both ends ride on FKA_RIGHT_X, so the axis
# width is solved from the ink the row leaves. The widest line is measured in Arial rather than
# guessed; the p values are not known until the tests are read, and fka_sets() asserts that none of
# them is wider than the lines measured here.
FKA_G_AXIS_WAS <- 263 - 3 - 28.5                  # the axis the 27 December pass cut to a third
FKA_G_INK_PT <- 117                               # the room the second row leaves this panel
FKA_G_TEXT_GAP <- 9                               # from the end of the axis to the text block
FKA_G_LEADING <- 9                                # between the three lines of that block
FKA_G_TEXT_WIDEST <- max(vapply(c(unname(FKA_SET_LABEL), paste("vs", unname(FKA_REFERENCE_LABEL))),
  msp_width_pt, 0, size = FKA_TEXT_PT))
FKA_G_AXIS_PT <- FKA_G_INK_PT + (FKA_TITLE_X[["G"]] - FKA_CAP * FKA_TITLE_PT) - FKA_AXIS_X[["G"]]
FKA_RIGHT_X[["G"]] <- FKA_AXIS_X[["G"]] + FKA_G_AXIS_PT
FKA_G_TEXT_X <- FKA_RIGHT_X[["G"]] + FKA_G_TEXT_GAP
stopifnot("old Figure 3G's narrowed x axis is less than half the one it replaced" =
  FKA_G_AXIS_PT > FKA_G_AXIS_WAS / 6)

## The two columns of E are named by sign: the control well and the knockdown well of the row.
FKA_E_GROUPS <- c("\u2212", "+")
FKA_CONTROL <- "grey55"
FKA_ZERO <- "grey70"
FKA_REFERENCE <- "grey45"                         # the comparison group of F

# E's plot, placed rather than chosen. The turned gene names end at FKA_NAME_RIGHT; the plot's own
# leftmost ink is the cap of its turned y axis title, and it is set FKA_NAME_CLEAR_PT to the right of
# the names. The distance from that title to the axis line is the one the panel has always used.
FKA_NAME_RIGHT <- FKA_NAME_X + FKA_DESCENDER * FKA_TITLE_PT
FKA_TITLE_TO_AXIS <- 13
FKA_TITLE_X[["E"]] <- FKA_NAME_RIGHT + FKA_NAME_CLEAR_PT + FKA_CAP * FKA_TITLE_PT
FKA_AXIS_X[["E"]] <- FKA_TITLE_X[["E"]] + FKA_TITLE_TO_AXIS

# The panel's p values are set as the Results text sets them - italic p, mantissa, U+00D7, 10 and a
# raised exponent with a U+2212 minus - which msp_p_markdown() builds and msp_richtext_pt() draws;
# Figure 6's brackets already set theirs that way. fka_p() strips the markup for the console line,
# so the log and the page carry the same value.
fka_p <- function(p) sub("^p = ", "",
  gsub("<[^>]*>|[*]", "", msp_p_markdown(p, bare_mantissa = TRUE)))

fka_dots <- function(d, size) ggplot2::geom_point(data = d, ggplot2::aes(px, py, colour = ink),
  shape = 16, size = size, stroke = 0)
WELL_PT <- 2.9; BOX_PT <- 13.02
fka_box <- function(d, value, limits) {
  key <- paste(d$gene, d$px_mid)
  b <- do.call(rbind, lapply(split(d, key), function(x) {
    v <- x[[value]]; stopifnot(length(v) == FKB_WELLS)
    q <- unname(stats::quantile(v, c(.25, .5, .75), type = 7L)); keep <- v[v >= q[1L] - 1.5 * (q[3L] - q[1L]) & v <= q[3L] + 1.5 * (q[3L] - q[1L])]
    data.frame(gene = x$gene[1L], px = x$px_mid[1L], ink = x$ink[1L], ymin = min(keep, q[1L]), lower = q[1L], middle = q[2L], upper = q[3L], ymax = max(keep, q[3L]), beyond = 4L - length(keep))
  }))
  for (k in c("ymin", "lower", "middle", "upper", "ymax")) b[[paste0("y_", k)]] <- fka_y(b[[k]], b$gene, limits)
  line <- list(linewidth = .2, colour = "grey20")
  cat(value, ": boxes", nrow(b), "| boxes with a well beyond the whiskers", sum(b$beyond > 0), "| box height in pt, median", stats::median(b$y_lower - b$y_upper), "\n")
  list(data = b, layers = list(
    do.call(ggplot2::geom_segment, c(list(data = b, mapping = ggplot2::aes(x = px, xend = px, y = y_ymin, yend = y_lower)), line)),
    do.call(ggplot2::geom_segment, c(list(data = b, mapping = ggplot2::aes(x = px, xend = px, y = y_upper, yend = y_ymax)), line)),
    do.call(ggplot2::geom_rect, c(list(data = b, mapping = ggplot2::aes(xmin = px - BOX_PT / 2, xmax = px + BOX_PT / 2, ymin = y_upper, ymax = y_lower, fill = ink)), line)),
    do.call(ggplot2::geom_segment, c(list(data = b, mapping = ggplot2::aes(x = px - BOX_PT / 2, xend = px + BOX_PT / 2, y = y_middle, yend = y_middle)), line)),
    ggplot2::geom_point(data = d, ggplot2::aes(px, py), shape = 16, size = 1, colour = "black")))
}
fka_bars <- function(d, pt, ...) ggplot2::geom_segment(data = d, ggplot2::aes(x = px - half,
  xend = px + half, y = py, yend = py, colour = ink), linewidth = msp_pt_to_linewidth(pt), ...)

# The page height of a value in the row of a gene.
fka_y <- function(value, gene, limits)
  FKA_ROW_TOP[match(gene, FKA_ARMS)] +
    (limits[2L] - value) / diff(limits) * FKA_ROW_HEIGHT

# The axes of the four rows of a page: x ticks at page positions, y ticks at values.
# y_minor are tick marks without a label, drawn at the same length as the labelled ones.
fka_axes <- function(panel, x_at, y_at, limits, y_labels = msp_minus(y_at),
                     y_minor = numeric(0)) {
  left <- FKA_AXIS_X[[panel]]
  right <- FKA_RIGHT_X[[panel]]
  unlist(lapply(seq_along(FKA_ARMS), function(i) {
    top <- FKA_ROW_TOP[i]
    foot <- top + FKA_ROW_HEIGHT
    y <- fka_y(y_at, FKA_ARMS[i], limits)
    c(list(msp_line_pt(left, top, left, foot, FKA_AXIS_PT, lineend = "square"),
           msp_line_pt(left, foot, right, foot, FKA_AXIS_PT, lineend = "square"),
           msp_line_pt(left - FKA_TICK, y, left, y, FKA_AXIS_PT),
           msp_line_pt(x_at, foot, x_at, foot + FKA_TICK, FKA_AXIS_PT),
           msp_text_pt(left - FKA_TICK - 1.4, y + FKA_CAP * FKA_TEXT_PT / 2, y_labels, FKA_TEXT_PT,
                       hjust = 1)),
      if (length(y_minor)) {
        minor <- fka_y(y_minor, FKA_ARMS[i], limits)
        list(msp_line_pt(left - FKA_TICK, minor, left, minor, FKA_AXIS_PT))
      })
  }), recursive = FALSE)
}

# A one-line y axis title, turned and centred on the four rows.
# PLAIN, not bold, since 28 December 2026. James's rule for a bold keyword in an axis title is that
# it belongs "only ... for plots like 2G and old 2D which show two similar measures [where] bolding one
# word helps to distinguish them". These three panels each carry a single measure against a single
# axis, so there is nothing for a bold word to tell apart and the bold came off all three. The
# title is now one string drawn in one piece; there is no markdown renderer left on it to leave a
# stray ** on the page.
fka_title <- function(panel, title) {
  width <- msp_width_pt(title, FKA_TITLE_PT)
  stopifnot("a y axis title is longer than the rows it stands beside" = width <= diff(FKA_BLOCK))
  list(msp_text_pt(FKA_TITLE_X[[panel]], mean(FKA_BLOCK) + width / 2, title, FKA_TITLE_PT,
                   hjust = 0, angle = 90))
}

fka_page <- function(panel, layers, data)
  msp_artboard_panel(unname(layers), data, c(0, 0, FKA_WIDTH_PT[[panel]], FKA_HEIGHT_PT),
                     bg = "transparent")

## ---- E: the gene was depleted -------------------------------------------------

fka_depletion <- function(colour_of) {
  eff <- fkb_efficiency()
  eff <- eff[eff$reported %in% FKA_ARMS, ]
  eff$gene <- as.character(eff$reported)
  p <- vapply(FKA_ARMS, function(a)
    stats::wilcox.test(scaled ~ group, data = eff[eff$gene == a, ], exact = FALSE)$p.value, 0)
  stopifnot("a depletion test is not the Wilcoxon the legend reports" = all(abs(p - .0294) < .01),
            "an arm of Figure 2G is not four wells of each kind" =
              all(table(eff$gene, eff$group) == FKB_WELLS))
  limits <- c(0, 1.08)
  left <- FKA_AXIS_X[["E"]]
  pitch <- (FKA_RIGHT_X[["E"]] - left) / 2
  centre <- left + pitch * (seq_len(2L) - .5)
  eff$ink <- ifelse(eff$group == "Ctrl", FKA_CONTROL, colour_of[eff$gene])
  ## four wells side by side, so that none hides another
  eff <- eff[order(eff$gene, eff$group), ]
  eff$px <- centre[as.integer(eff$group)] +
    rep((seq_len(FKB_WELLS) - (FKB_WELLS + 1) / 2) * WELL_PT, length.out = nrow(eff))
  eff$py <- fka_y(eff$scaled, eff$gene, limits)
  ## A BOX, AS assay_scaled_box() DRAWS ONE, with every well on top of it. James, 28 December 2026: "make
  ## the plots format-wise like 4J" (the protein panel, Figure 3E now): a box of the quartiles with the
  ## median ruled across it, every point overlaid, a max-normalised axis and one p value per
  ## comparison printed above. That helper is a ggplot panel and this page is drawn in absolute
  ## page points on a grid of four rows shared with F and G, so its geometry cannot be called here;
  ## what is copied is its treatment, element for element, listed above.
  ## With four wells a hinge is a quartile and the whiskers are the range, which is what
  ## geom_boxplot draws at n = 4 as well.
  eff$px_mid <- centre[as.integer(eff$group)]; boxed <- fka_box(eff, "scaled", limits)
  box <- do.call(rbind, lapply(split(eff, list(eff$gene, eff$group), drop = TRUE), function(d) {
    q <- unname(stats::quantile(d$scaled, c(0, .25, .5, .75, 1), type = 7L))
    data.frame(gene = d$gene[1L], group = d$group[1L], ink = d$ink[1L],
               lower = q[1L], q1 = q[2L], mid = q[3L], q3 = q[4L], upper = q[5L],
               stringsAsFactors = FALSE)
  }))
  box$px <- centre[as.integer(box$group)]
  box$half <- .30 * pitch
  for (k in c("lower", "q1", "mid", "q3", "upper"))
    box[[paste0("y_", k)]] <- fka_y(box[[k]], box$gene, limits)
  med <- data.frame(px = box$px, half = box$half, py = box$y_mid, ink = box$ink,
                    stringsAsFactors = FALSE)
  ## One p value a row, over the pair of boxes it tests, in the clear band above the row - which is
  ## where that panel printed its own. The band is FKA_ROW_GAP tall, so the label stands clear of the row
  ## above as well as of its own.
  p_rows <- match(FKA_ARMS, FKA_ARMS)
  ## James, 30 December 2026: stars over the knockdown column rather than a printed p value.
  fka_stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**",
                           ifelse(p < .05, "*", "n.s.")))
  ## James, 30 December 2026: the star stands just above the knockdown column's own points, inside
  ## the row, and is drawn bold.
  star_top <- vapply(FKA_ARMS, function(g)
    min(eff$py[eff$gene == g & as.integer(eff$group) == 2L]), 0)
  p_text <- data.frame(x = centre[2L],
                       baseline = pmax(unname(star_top) - FKA_ABOVE,
                                       FKA_ROW_TOP[p_rows] + FKA_CAP * FKA_TEXT_PT),
                       label = unname(fka_stars(p[FKA_ARMS])),
                       p = unname(p[FKA_ARMS]),
                       stringsAsFactors = FALSE)
  p_text$width <- vapply(p_text$label, msp_width_pt, 0, size = FKA_TEXT_PT)
  stopifnot("a star of Figure 2G is wider than the plot it stands over" =
              all(p_text$width <= FKA_RIGHT_X[["E"]] - left),
            "a star of Figure 2G stands outside the row it belongs to" =
              all(p_text$baseline - FKA_CAP * FKA_TEXT_PT >= FKA_ROW_TOP) &&
              all(p_text$baseline + FKA_DESCENDER * FKA_TEXT_PT <=
                    FKA_ROW_TOP + FKA_ROW_HEIGHT))
  feet <- max(FKA_ROW_TOP) + FKA_ROW_HEIGHT + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT
  ## The knockdown is named si<Gene>, upright, turned and in the gene's color, centred on its row; the two
  ## groups of each row are siCtrl and that name (James, 30 December 2026).
  kd <- stats::setNames(paste0("si", FKA_ARMS), FKA_ARMS)
  names_wide <- vapply(kd, msp_width_pt, 0, size = FKA_TEXT_PT, face = "bold")
  stopifnot("a gene name is longer than its row is tall" = all(names_wide < FKA_ROW_HEIGHT),
            "Figure 2G's plot no longer stands FKA_NAME_CLEAR_PT from its gene names" =
              abs((FKA_TITLE_X[["E"]] - FKA_CAP * FKA_TITLE_PT - FKA_NAME_RIGHT) -
                  FKA_NAME_CLEAR_PT) < 1e-9,
            "Figure 2G's gene names run into its plot" =
              FKA_NAME_RIGHT < FKA_TITLE_X[["E"]] - FKA_CAP * FKA_TITLE_PT,
            "a tick label of Figure 2G is wider than the room left of its axis" =
              max(vapply(c("0", "1"), msp_width_pt, 0, size = FKA_TEXT_PT)) <
              FKA_AXIS_X[["E"]] - FKA_TICK - 1.4 - (FKA_TITLE_X[["E"]] + FKA_DESCENDER * FKA_TITLE_PT),
            "a group label of Figure 2G is wider than its column" =
              max(vapply(FKA_E_GROUPS, msp_width_pt, 0, size = FKA_TEXT_PT)) < pitch)
  cat(sprintf("2G: depletion p %s\n", paste(sprintf("%s %.3f", FKA_ARMS, p), collapse = ", ")))
  cat(sprintf("2G: names end at %.2f pt, plot ink starts at %.2f pt, plot ends at %.2f pt\n",
              FKA_NAME_RIGHT, FKA_TITLE_X[["E"]] - FKA_CAP * FKA_TITLE_PT, FKA_RIGHT_X[["E"]]))
  fka_page("E", c(
    lapply(seq_along(FKA_ARMS), function(i)
      msp_text_pt(FKA_NAME_X, FKA_ROW_TOP[i] + FKA_ROW_HEIGHT / 2, kd[[i]], FKA_TEXT_PT,
                  angle = 90, colour = colour_of[[FKA_ARMS[i]]], fontface = "bold")),
    fka_title("E", "Target expression (max-normalized)"),
    fka_axes("E", centre, c(0, 1), limits, y_minor = c(.25, .5, .75)),
    ## The box: whisker, hinges and median, then the four wells on top of it.
    boxed$layers, list(
         msp_text_pt(p_text$x, p_text$baseline, p_text$label, FKA_TEXT_PT, fontface = "bold"),
         msp_text_pt(rep(centre, each = length(feet)), rep(feet, times = 2L),
                     rep(FKA_E_GROUPS, each = length(feet)), FKA_TEXT_PT))),
    list(points = eff, boxes = boxed$data, tests = p_text))
}

## ---- F: the change from control along the chain axis ---------------------------

# One point per well: that well's sphingolipids of one N-acyl length against the control well of the
# SAME replicate block, so the block is differenced out rather than averaged over. The bar is the mean
# of the four, which is the quantity Table S15 fits, and fkb_abundance() asserts it against that fit.
# THE TINT RULE. A length is tinted in a row when it is one the depleted enzyme is expected to make -
# C14 to C16 for the ceramide synthase Cers6, C24 and longer for the elongase Elovl1; Sgms1 and Scd1
# set no N-acyl length - and it falls in the knockdown: two-sided paired t test over the four replicate
# blocks, BH q < 0.05 over the nine lengths of the row. The color is the sixteenth of a hundred steps
# from white to the color of the row, as in Figure 1J.
FKA_EXPECTED <- list(Cers6 = c(14L, 16L), Sgms1 = integer(0), Elovl1 = 24:26, Scd1 = integer(0))
fka_tints <- function(d, shift, centre, pitch, colour_of) {
  lengths <- FKB_CHAIN_LENGTHS
  rule <- do.call(rbind, lapply(FKA_ARMS, function(g) {
    e <- d[d$gene == g, ]
    p <- vapply(lengths, function(k) stats::t.test(e$delta[e$n_acyl_carbons == k])$p.value, 0)
    data.frame(gene = g, carbons = lengths, change = unname(shift[g, ]), p = p,
               q = stats::p.adjust(p, "BH"), expected = lengths %in% FKA_EXPECTED[[g]])
  }))
  liver <- utils::read.csv(analysis_current(paste0('01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/',
    'TableS3b_human_plasma_lipidome_comparison.csv')), stringsAsFactors = FALSE)
  liver <- liver[liver$class %in% c('Cer', 'SM', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'GM3'), ]      # plasma_sphingolipid_panel(), Figure 1K
  liver$carbons <- as.integer(sub('^[A-Za-z0-9-]+ ([0-9]+):.*$', '\\1', liver$lipid)) - 18L
  stopifnot('Figure 1K no longer draws 70 sphingolipids' = nrow(liver) == 70L)
  rule$liver_log2FC <- unname(tapply(liver$fcg_log2FC, liver$carbons, mean)[as.character(rule$carbons)])
  rule$liver_species <- as.integer(table(liver$carbons)[as.character(rule$carbons)])
  gene_sex <- ifelse(unname(colour_of[rule$gene]) == GONADAL_COLORS[['Testes']], 1, -1)
  # a knockdown shows the reverse of what the gene does, so change * gene sex has the opposite sign of the liver difference
  rule$fits_1K <- abs(rule$liver_log2FC) >= .5 & sign(rule$change) * gene_sex == -sign(rule$liver_log2FC)
  rule$tinted <- rule$q < .01 & rule$fits_1K
  FKA_TINT_RULE <<- rule    # fka_run() writes it beside the well table; every column of the rule is kept
  print(rule, digits = 2, row.names = FALSE)
  tints <- rule[rule$tinted, ]
  stopifnot("no length of Figure 2H passes the tint rule" = nrow(tints) > 0L)
  tints$x0 <- centre[match(tints$carbons, lengths)] - pitch / 2
  tints$x1 <- tints$x0 + pitch
  tints$y0 <- FKA_ROW_TOP[match(tints$gene, FKA_ARMS)]
  tints$y1 <- tints$y0 + FKA_ROW_HEIGHT
  tints$fill <- vapply(unname(colour_of[tints$gene]), function(k)
    grDevices::colorRampPalette(c("white", k))(100L)[16L], "")
  tints
}

fka_change <- function(colour_of) {
  wells <- fkb_abundance(FKB_ARMS[FKB_ARMS %in% FKA_ARMS])
  control <- wells[wells$depleted_gene == "none", ]
  stopifnot("Figure 2H has no control well for a replicate block and length" =
              !anyDuplicated(control[c("replicate_block", "n_acyl_carbons")]))
  d <- wells[wells$depleted_gene %in% FKA_ARMS, ]
  d$gene <- d$depleted_gene
  d$delta <- d$mean_log2_abundance - control$mean_log2_abundance[
    match(paste(d$replicate_block, d$n_acyl_carbons),
          paste(control$replicate_block, control$n_acyl_carbons))]
  stopifnot("a knockdown well of Figure 2H has no control well of its own replicate block" =
              !anyNA(d$delta),
            "Figure 2H does not draw four wells per length and gene" =
              all(table(d$gene, d$n_acyl_carbons) == FKB_WELLS),
            "a change of Figure 2H runs past its axis" =
              all(d$delta > FKA_CHANGE[1L] & d$delta < FKA_CHANGE[2L]))

  ## The nine lengths stand at an even pitch, as the approved mock draws them: 22 to 26 run one by one
  ## and 14 to 20 two by two, so a chain axis to scale would leave the left half empty.
  left <- FKA_AXIS_X[["F"]]
  lengths <- FKB_CHAIN_LENGTHS
  pitch <- (FKA_RIGHT_X[["F"]] - left) / length(lengths)
  centre <- left + pitch * (seq_along(lengths) - .5)
  x_of <- function(k) centre[match(k, lengths)]

  d <- d[order(d$gene, d$n_acyl_carbons, d$replicate_block), ]
  d$ink <- unname(colour_of[d$gene])
  d$px <- x_of(d$n_acyl_carbons) +
    rep((seq_len(FKB_WELLS) - (FKB_WELLS + 1) / 2) * WELL_PT, length.out = nrow(d))   # the wells stand WELL_PT apart
  d$py <- fka_y(d$delta, d$gene, FKA_CHANGE)

  d$px_mid <- x_of(d$n_acyl_carbons); boxed <- fka_box(d, "delta", FKA_CHANGE)
  mean_of <- stats::aggregate(delta ~ gene + n_acyl_carbons, d, mean)
  mean_of$ink <- unname(colour_of[mean_of$gene])
  mean_of$px <- x_of(mean_of$n_acyl_carbons)
  ## THE BARS ARE GONE. James, 28 December 2026: "i dont like the bar plots as they use alot of
  ## space to show four points side by side". A bar from zero to the mean needed a cell wide enough
  ## to read a rectangle across, and all it added to the four wells already drawn inside it was
  ## their mean. What is left is the four wells and a short tick at their mean, which the standing
  ## "no bars without points" rule was protecting in the first place; the cell is narrower for it,
  ## and the panel came down from 173 to 145 pt. The nine chain lengths keep their own positions -
  ## C14 is still its own column, which is the whole point of the panel.
  mean_of$half <- 9
  mean_of$py <- fka_y(mean_of$delta, mean_of$gene, FKA_CHANGE)

  zero <- fka_y(0, FKA_ARMS, FKA_CHANGE)
  foot <- FKA_BLOCK[2L]
  label_y <- foot + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT
  title <- "N-acyl chain length (carbons)"
  stopifnot("Figure 2H's x title is wider than its axis" =
              all(vapply(title, msp_width_pt, 0, size = FKA_TITLE_PT) <
                    FKA_RIGHT_X[["F"]] - left),
            "a length label of Figure 2H is wider than its column" =
              max(vapply(as.character(lengths), msp_width_pt, 0, size = FKA_TEXT_PT)) < pitch)
  shift <- xtabs(delta ~ gene + n_acyl_carbons, mean_of)[FKA_ARMS, ]
  cat("2H: knockdown minus control, mean log2 abundance\n")
  print(round(shift, 2))
  tints <- fka_tints(d, shift, centre, pitch, colour_of)
  stopifnot("a tint of Figure 2H runs off its axis" =
              all(tints$x0 >= left - 1e-6 & tints$x1 <= FKA_RIGHT_X[["F"]] + 1e-6))
  panel <- fka_page("F", c(
    list(ggplot2::geom_rect(data = tints, ggplot2::aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1,
      fill = fill))),
    fka_title("F", "Sphingolipid log2FC"),
    fka_axes("F", centre, c(-1, 0, 1), FKA_CHANGE, y_minor = c(-1.5, -.5, .5, 1.5)),
    list(msp_line_pt(left, zero, FKA_RIGHT_X[["F"]], zero, .3, colour = "grey35")), boxed$layers,
    # which way the comparison runs: d$delta is knockdown minus control, so up is higher after the knockdown
    list(msp_text_pt(FKA_RIGHT_X[["F"]] + 3, FKA_ROW_TOP + FKA_CAP * FKA_TEXT_PT, "KD", FKA_TEXT_PT, hjust = 0),
         msp_text_pt(FKA_RIGHT_X[["F"]] + 3, FKA_ROW_TOP + FKA_ROW_HEIGHT, "Ctrl", FKA_TEXT_PT, hjust = 0)),
    list(lapply(max(FKA_ROW_TOP) + FKA_ROW_HEIGHT + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT,
                function(y) msp_text_pt(centre, y, lengths, FKA_TEXT_PT)),
         msp_text_pt((left + FKA_RIGHT_X[["F"]]) / 2, label_y + 10.2, title,
                     FKA_TITLE_PT))),
    list(points = d, means = mean_of, boxes = boxed$data))
  c(panel, list(source = wells))
}

## ---- G: the two groups of the row's own test, and its p value ---------------------

# Two columns in a row and one p value: the gene's expected lipids and the lipids its named
# rank-sum test compared them with. The membership of both groups is rebuilt from the predicates the
# test was written over and checked against the size, median and p the saved table records, so a
# column can never be a different group from the one the printed p belongs to.
#
# The two columns divide the narrowed axis between them, and every word the panel says stands in the
# column to the RIGHT of that axis, three lines to a row, on that row's own band: the set the row's
# gene is expected to set, in the row's colour; what the test compared it with, in grey; and the one
# p value. Nothing is printed over the plot or under it.
FKA_COLUMN_X <- FKA_AXIS_X[["G"]] + FKA_G_AXIS_PT * c(set = .75, reference = .25)
FKA_JITTER <- .36 * FKA_G_AXIS_PT / 2           # the half-width a column's cloud spreads over
FKA_BAR_HALF <- .40 * FKA_G_AXIS_PT / 2         # and the half-width of its median bar

# old 3G is drawn on the rows it had in the figure it left, which are lower and further apart than those of 2G and 2H.
fka_old_rows <- function() {
  FKA_ROW_HEIGHT <<- 42
  FKA_ROW_GAP <<- 34
  FKA_ROW_TOP <<- 30 + (seq_along(FKA_ARMS) - 1L) * (FKA_ROW_HEIGHT + FKA_ROW_GAP)
  FKA_BLOCK <<- c(FKA_ROW_TOP[1L], max(FKA_ROW_TOP) + FKA_ROW_HEIGHT)
  FKA_HEIGHT_PT <<- 340
}

fka_sets <- function(colour_of) {
  fka_old_rows()
  pre <- fkb_tests()
  members <- fkb_memberships()
  pre$gene <- as.character(pre$reported)
  members$gene <- as.character(members$reported)
  own <- pre[pre$gene %in% FKA_ARMS & pre$set == FKA_OWN_SET[pre$gene], ]
  own <- own[match(FKA_ARMS, own$gene), ]
  stopifnot("a row of old Figure 3G has no named test of its own gene's lipids" =
              nrow(own) == length(FKA_ARMS) && !anyNA(own$gene),
            "a row of old Figure 3G draws a test whose target is not that row's gene" = all(own$own),
            "old Figure 3G still carries the Sgms1 C16:0 cell the panel dropped" =
              !any(own$gene == "Sgms1" & own$set == "C16:0 N-acyl sphingolipid"))
  own$set_label <- unname(FKA_SET_LABEL[own$gene])
  own$reference_label <- paste("vs", unname(FKA_REFERENCE_LABEL[own$test]))
  own$label <- msp_p_markdown(own$p_ranksum, bare_mantissa = TRUE)
  own$colour <- unname(colour_of[own$gene])

  d <- do.call(rbind, lapply(seq_len(nrow(own)), function(i) {
    rows <- members[members$gene == own$gene[i] & members$test == own$test[i], ]
    stopifnot("a row of old Figure 3G has no rebuilt membership for its own test" = nrow(rows) > 0L)
    rows
  }))
  stopifnot("old Figure 3G does not draw every species of both groups of every row" =
              nrow(d) == sum(own$n_set + own$n_reference))

  limits <- c(-FKA_YLIM, FKA_YLIM)
  left <- FKA_AXIS_X[["G"]]
  centre <- unname(FKA_COLUMN_X)
  d$ink <- ifelse(d$role == "set", unname(colour_of[d$gene]), FKB_BG)
  d$px <- FKA_COLUMN_X[d$role] +
    withr::with_seed(FKA_SEED, stats::runif(nrow(d), -1, 1)) * FKA_JITTER
  d$py <- fka_y(pmax(pmin(d$t, FKA_YLIM), -FKA_YLIM), d$gene, limits)
  squished <- sum(abs(d$t) > FKA_YLIM)
  stopifnot("too much of old Figure 3G is held at its axis limit to draw it this way" =
              squished / nrow(d) < .01,
            "a cloud of old Figure 3G runs past its axis" =
              all(d$px > left & d$px < FKA_RIGHT_X[["G"]]),
            "a median bar of old Figure 3G runs past its axis" =
              min(centre) - FKA_BAR_HALF > left &&
              max(centre) + FKA_BAR_HALF < FKA_RIGHT_X[["G"]],
            "the two columns of a row of old Figure 3G run into each other" =
              abs(diff(centre)) > 2 * FKA_BAR_HALF && abs(diff(centre)) > 2 * FKA_JITTER)

  bars <- data.frame(
    px = rep(centre, each = nrow(own)), half = FKA_BAR_HALF,
    py = c(fka_y(own$median_t_set, own$gene, limits),
           fka_y(own$median_t_reference, own$gene, limits)),
    ink = c(own$colour, rep(FKA_REFERENCE, nrow(own))), stringsAsFactors = FALSE)

  ## The text block of each row, in the column right of the axis: three lines, left-aligned on one
  ## edge and centred on the row they belong to, so a row reads straight across from its own plot.
  rows <- match(own$gene, FKA_ARMS)
  above <- FKA_ROW_TOP[rows] - FKA_ABOVE
  ## One line a row, centred over the plot (James, 30 December 2026): the row's own set in its
  ## colour, then what the test compared it with, in grey. The p value stands under that line, over
  ## the coloured column, which is now the right-hand one.
  mid_x <- (FKA_AXIS_X[["G"]] + FKA_RIGHT_X[["G"]]) / 2
  set_w <- vapply(own$set_label, msp_width_pt, 0, size = FKA_TEXT_PT)
  ref_w <- vapply(own$reference_label, msp_width_pt, 0, size = FKA_TEXT_PT)
  space_w <- msp_width_pt(" ", FKA_TEXT_PT)
  line_w <- set_w + space_w + ref_w
  start_x <- mid_x - line_w / 2
  text <- data.frame(
    x = c(start_x + set_w / 2, start_x + set_w + space_w + ref_w / 2),
    baseline = rep(above - FKA_G_LEADING, 2L),
    label = c(own$set_label, own$reference_label),
    colour = c(own$colour, rep(FKA_REFERENCE, nrow(own))),
    stringsAsFactors = FALSE)
  text$width <- vapply(text$label, msp_width_pt, 0, size = FKA_TEXT_PT)
  ## Measured with the markup stripped: a raised exponent is narrower than the digits it is
  ## measured as, so the width the page is checked against is never an under-estimate.
  ## James, 30 December 2026: the p value stands just above the cloud it belongs to, not at the top
  ## of the row. The cloud's top is the smallest drawn y of the coloured column of that row.
  cloud_top <- vapply(own$gene, function(g) min(d$py[d$role == "set" & d$gene == g]), 0)
  p_text <- data.frame(baseline = pmax(cloud_top - FKA_ABOVE,
                                       FKA_ROW_TOP[rows] + FKA_CAP * FKA_TEXT_PT),
                       label = own$label, colour = own$colour, stringsAsFactors = FALSE)
  p_text$width <- vapply(gsub("<[^>]*>|[*]", "", p_text$label), msp_width_pt, 0, size = FKA_TEXT_PT)
  p_text$x <- pmin(pmax(unname(FKA_COLUMN_X[["set"]]), left + p_text$width / 2),
                   FKA_RIGHT_X[["G"]] - p_text$width / 2)
  stopifnot("a line of old Figure 3G's text runs past its page" =
              all(start_x >= 3) && all(start_x + line_w <= FKA_WIDTH_PT[["G"]] - 3),
            "a line of old Figure 3G's text does not clear the row above it" =
              all(text$baseline - FKA_CAP * FKA_TEXT_PT >=
                    FKA_ROW_TOP[rows] - FKA_ROW_GAP),
            "a p value of old Figure 3G stands outside the row it names" =
              all(p_text$baseline - FKA_CAP * FKA_TEXT_PT >= FKA_ROW_TOP[rows]) &&
              all(p_text$baseline + FKA_DESCENDER * FKA_TEXT_PT <=
                    FKA_ROW_TOP[rows] + FKA_ROW_HEIGHT),
            "a p value of old Figure 3G runs past its plot" =
              all(p_text$x + p_text$width / 2 <= FKA_RIGHT_X[["G"]]),
            "old Figure 3G is not the width the second row leaves it" =
              abs((FKA_RIGHT_X[["G"]] - (FKA_TITLE_X[["G"]] -
                     FKA_CAP * FKA_TITLE_PT)) - FKA_G_INK_PT) < 1e-6)

  zero <- fka_y(0, FKA_ARMS, limits)
  cat(sprintf("old 3G: %d of %d drawn species sit outside +/- %g t and are drawn on the limit\n",
              squished, nrow(d), FKA_YLIM))
  cat(sprintf("old 3G rows: %s\n", paste(sprintf("%s %s (n = %d, median %.2f) %s (n = %d, %.2f), p = %s",
    own$gene, own$set_label, own$n_set, own$median_t_set, own$reference_label, own$n_reference,
    own$median_t_reference, fka_p(own$p_ranksum)), collapse = "; ")))
  cat(sprintf("old 3G: axis %.2f to %.2f pt (%.2f wide); widest line %.2f pt of a %g pt page\n",
              left, FKA_RIGHT_X[["G"]], FKA_G_AXIS_PT, max(line_w), FKA_WIDTH_PT[["G"]]))
  fka_page("G", c(
    fka_title("G", "Knockdown effect (t-statistic, siGene \u2212 siCtrl)"),
    list(msp_line_pt(left, zero, FKA_RIGHT_X[["G"]], zero, .3, colour = FKA_ZERO)),
    fka_axes("G", centre, c(-20, 0, 20), limits),
    list(fka_dots(d[order(d$role == "set"), ], 1.05), fka_bars(bars, 1),
         msp_text_pt(text$x, text$baseline, text$label, FKA_TEXT_PT, colour = text$colour),
         msp_richtext_pt(p_text$x, p_text$baseline, p_text$label, FKA_TEXT_PT, hjust = .5,
                         colour = p_text$colour))), list(points = d, tests = own, text = text))
}

## ---- run --------------------------------------------------------------------

fka_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args, "results/figure_panels/Figure2")
  arms <- fkb_arms()
  arms <- arms[match(FKA_ARMS, as.character(arms$reported)), ]
  stopifnot("a gene of the knockdown rows has no hepatocyte gonadal bias" = all(arms$sex_biased))
  colour_of <- stats::setNames(arms$colour, FKA_ARMS)
  panels <- list(E = fka_depletion(colour_of), F = fka_change(colour_of), G = fka_sets(colour_of))
  ## E and F are Figure 2G and 2H; G left the figure and is drawn into the folder of such panels.
  orphaned <- if (length(args)) output else "results/figure_panels/orphaned_panels"
  stems <- c(E = file.path(output, "Figure2G"), F = file.path(output, "Figure2H"),
             G = file.path(orphaned, "old_Figure3G"))
  for (letter in names(panels)) {
    panel <- panels[[letter]]
    manuscript_panel_graphics(panel$plot, stems[[letter]], panel$width, panel$height, panel$bg)
    message(sprintf("%s  %.0f x %.0f pt", basename(stems[[letter]]), panel$width * 72 / 25.4,
                    panel$height * 72 / 25.4))
  }
  ## The well-level abundances F draws go beside the knockdown tables, or into the scratch
  ## directory of a trial run. They hang off panel F, which read them - not off E.
  source_data <- if (length(args)) file.path(output, basename(FKA_SOURCE_DATA)) else FKA_SOURCE_DATA
  stopifnot("Figure 2H's source data is empty" = NROW(panels$F$source) > 0L)
  utils::write.csv(panels$F$source, source_data, row.names = FALSE)
  # The tint rule of Figure 2H, every length of every arm with its test, its Figure 1K difference and whether it is tinted.
  utils::write.csv(FKA_TINT_RULE, sub("_points\\.csv$", "_tint_tests.csv", source_data), row.names = FALSE)
  invisible(panels)
}

if (sys.nframe() == 0L) fka_run()
