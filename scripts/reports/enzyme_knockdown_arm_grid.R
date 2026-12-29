# Figure 3D, 3E and 3F: the enzyme-knockdown read-outs, one row per depleted gene across all three.
#
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. A row is one knocked-down gene and reads left to right as one sentence: the gene,
# named at the far left; its transcript was depleted (D); the sphingolipids of its own N-acyl lengths
# moved away from the control (E); and its own lipid set moved and the comparison set did not (F).
# The gene is named in the color of its gonadal bias in hepatocytes, at the left of D and above its
# row of E and F, and that color marks its knockdown in all three panels. Gray is the control in D and the comparison set in F.
#
# THE ROW ORDER IS THE BIAS. Cers6 and Sgms1 are female-biased in hepatocytes, Elovl1 and Scd1
# male-biased, and the rows run in that order (James, 27 December 2026). D, E and F share FKA_ARMS,
# so the three panels can only move together.
#
# THREE PAGES, ONE SET OF ROWS. Each panel is its own page, drawn in absolute page points. The four
# rows take their heights from FKA_ROW_TOP and FKA_ROW_HEIGHT, which all three pages share, so a row
# is level across the panels by construction. Every plot has its own axes; the tick labels of the x
# axes, which are the same in all four rows, are printed under the last one.
#
# THE PLOT TOPS CARRY THE LETTERS. The top of the first row stands FKA_ROW_TOP[1] below the page top,
# and the layout sets the letters D, E and F on that line. The p values of D and the knockdown names of
# E and F stand in the clear band above each row.
#
# D IS BALANCED ON ITS INK. The turned gene names, each with "KD" under it in the same color, stand at the
# far left on the figure's own margin. The plot stands to their right with the same white space either
# side of it as the ink of Figure 3E leaves on its own side - FKA_PLOT_CLEAR_PT, measured ink to ink -
# so the panel is not read as a plot shoved against its labels. The names never move; only the plot does.
#
# E IS A CONTRAST, NOT AN ABUNDANCE. Each point is one well read against the control well of its own
# replicate block: the difference of mean log2 TIC-normalized abundance over the sphingolipid species
# of one N-acyl length. Zero is the control, the bar is the mean of the four wells, and the axis is the
# same in every row. The well-level abundances are written to FKA_SOURCE_DATA, and fkb_abundance()
# asserts that the mean of the four differences is the mean logFC of the same species in Table S15.
#
# F IS THE TEST, AND ONLY THE TEST. Each row draws the two groups of its own named rank-sum
# test - the gene's expected lipids and the comparison lipids that test was run against - and prints
# that one p value. The comparison group differs by row, so each row says which it was.
#
# F PUTS ITS WORDS BESIDE THE PLOT, NOT OVER IT. The x axis is a third of the width it had, and the
# room that frees carries the text: three lines a row, left-aligned on one edge in the column right
# of the axis, centred on the row they belong to. Only the row's knockdown is named above it,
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
source("scripts/reports/figure3_knockdown_block_common.R")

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

FKA_SOURCE_DATA <- file.path(FKB_KD, "source_data/Figure3E_points.csv")
FKA_YLIM <- 25            # F draws a species beyond +/- this t on the limit
FKA_CHANGE <- c(-1.6, 1.6)       # E's y axis, knockdown minus control in log2
FKA_SEED <- 11L

## ---- the pages, in points ----------------------------------------------------

FKA_ROW_HEIGHT <- 33
# 14 -> 28 pt on 29 December 2026 (James: "increase the distance between each of the four rows in D-F so
# its easier to appreciate that each one is a different RNAi condition"). E and F also name their row's
# knockdown in the band this opens above it (fka_row_names), so the condition is read at the plot.
FKA_ROW_GAP <- 28
FKA_ROW_TOP <- 10 + (seq_along(FKA_ARMS) - 1L) * (FKA_ROW_HEIGHT + FKA_ROW_GAP)
FKA_BLOCK <- c(FKA_ROW_TOP[1L], max(FKA_ROW_TOP) + FKA_ROW_HEIGHT)
FKA_HEIGHT_PT <- 274
# E came down from 173 to 145 pt on 28 December 2026, when the four bars per chain length were
# dropped (James: "i dont like the bar plots as they use alot of space to show four points side by
# side"). A cell no longer has to be wide enough to read a bar across, only wide enough for the four
# wells and their mean tick, so the nine lengths pack into a 113.5 pt axis instead of a 141.5 pt one.
FKA_WIDTH_PT <- c(D = 101, E = 145, F = 155)
FKA_RIGHT_X <- FKA_WIDTH_PT - c(3, 3, 3)          # the right end of each x axis
FKA_NAME_X <- 11.5                                # baseline of the turned gene names, on D
FKA_NAME_LEAD <- 8.6                              # from the gene name's baseline to the "KD" under it

# The white space Figure 3's second row leaves between the ink of one panel and the ink of the next
# (main_figure_layout.csv: 25.31 pt). Until 28 December 2026 panel D set its plot that same distance
# from its own turned gene names, so that the plot had equal white either side of it. James read the
# result as a fault rather than as symmetry - "bring plots closer to left row titles (Cers6 KD etc)
# as theres a large white gap" - so the names' clearance is now its own number and the 13.31 pt it
# gives back goes into D's x axis rather than into the margin.
FKA_PLOT_CLEAR_PT <- 25.31
FKA_NAME_CLEAR_PT <- 12

FKA_TITLE_X <- c(D = NA, E = 8.5, F = 8.5)        # baseline of the turned y axis titles
FKA_AXIS_X <- c(D = NA, E = 28.5, F = 28.5)       # the y axis line of each page

# F's x axis is a fraction of the width it had, and the room that frees carries its text (James,
# 27 December 2026: "3f: make the x axis 3x narrower; move all the text to the right of the x axis,
# still aligned with the four rows"; then 28 December: "fig3f: make the x axis narrower"). The axis
# it is a fraction of is the one the panel drew before, which ran from FKA_AXIS_X["F"] to 3 pt
# inside a 263 pt page.
#
# The share is not a round number because it is not a free choice: F is the panel the second row
# takes its slack from. That row now holds four panels, not three - the design schematic joined it
# when the arm-expression panel took the end of the top row - and with 25 pt between neighbouring
# ink and the figure's own 21.315 pt margins, 147.92 pt of ink is what is left for F. The text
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
FKA_F_AXIS_WAS <- 263 - 3 - 28.5                  # the axis the 27 December pass cut to a third
FKA_F_INK_PT <- 147.92                            # the room the second row leaves this panel
FKA_F_TEXT_GAP <- 9                               # from the end of the axis to the text block
FKA_F_LEADING <- 9                                # between the three lines of that block
FKA_F_TEXT_WIDEST <- max(vapply(c(unname(FKA_SET_LABEL), paste("vs", unname(FKA_REFERENCE_LABEL))),
  msp_width_pt, 0, size = FKA_TEXT_PT))
FKA_F_AXIS_PT <- FKA_F_INK_PT + (FKA_TITLE_X[["F"]] - FKA_CAP * FKA_TITLE_PT) -
  FKA_AXIS_X[["F"]] - FKA_F_TEXT_GAP - FKA_F_TEXT_WIDEST
FKA_RIGHT_X[["F"]] <- FKA_AXIS_X[["F"]] + FKA_F_AXIS_PT
FKA_F_TEXT_X <- FKA_RIGHT_X[["F"]] + FKA_F_TEXT_GAP
stopifnot("Figure 3F's narrowed x axis is less than half the one it replaced" =
  FKA_F_AXIS_PT > FKA_F_AXIS_WAS / 6)

FKA_CONTROL <- "grey55"
FKA_ZERO <- "grey70"
FKA_REFERENCE <- "grey45"                         # the comparison group of E

# D's plot, placed rather than chosen. The turned gene names end at FKA_NAME_RIGHT; the plot's own
# leftmost ink is the cap of its turned y axis title, and it is set FKA_NAME_CLEAR_PT to the right of
# the names. The distance from that title to the axis line is the one the panel has always used.
FKA_NAME_RIGHT <- FKA_NAME_X + FKA_NAME_LEAD + FKA_DESCENDER * FKA_TITLE_PT
FKA_TITLE_TO_AXIS <- 13
FKA_TITLE_X[["D"]] <- FKA_NAME_RIGHT + FKA_NAME_CLEAR_PT + FKA_CAP * FKA_TITLE_PT
FKA_AXIS_X[["D"]] <- FKA_TITLE_X[["D"]] + FKA_TITLE_TO_AXIS

# The panel's p values are set as the Results text sets them - italic p, mantissa, U+00D7, 10 and a
# raised exponent with a U+2212 minus - which msp_p_markdown() builds and msp_richtext_pt() draws;
# Figure 7's brackets already set theirs that way. fka_p() strips the markup for the console line,
# so the log and the page carry the same value.
fka_p <- function(p) sub("^p = ", "",
  gsub("<[^>]*>|[*]", "", msp_p_markdown(p, bare_mantissa = TRUE)))

fka_dots <- function(d, size) ggplot2::geom_point(data = d, ggplot2::aes(px, py, colour = ink),
  shape = 16, size = size, stroke = 0)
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
# it belongs "only ... for plots like 3B and 2D which show two similar measures [where] bolding one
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

# The knockdown of each row, named over the head of its own y axis in the gene's color: the clear band
# above a row, on the baseline D sets its p values on.
fka_row_names <- function(panel, colour_of) {
  x <- FKA_AXIS_X[[panel]] + 2
  baseline <- FKA_ROW_TOP - FKA_ABOVE
  gene_wide <- vapply(FKA_ARMS, msp_width_pt, 0, size = FKA_TEXT_PT, face = "bold.italic")
  kd_x <- x + gene_wide + msp_width_pt(" ", FKA_TEXT_PT)
  ink <- unname(colour_of[FKA_ARMS])
  stopifnot("a knockdown name does not clear the row above it" =
              FKA_ABOVE + FKA_CAP * FKA_TEXT_PT <= FKA_ROW_GAP - FKA_TICK,
            "a knockdown name is wider than the plot it stands over" =
              all(kd_x + msp_width_pt("KD", FKA_TEXT_PT) <= FKA_RIGHT_X[[panel]]))
  list(msp_text_pt(rep(x, length(FKA_ARMS)), baseline, FKA_ARMS, FKA_TEXT_PT, hjust = 0,
                   colour = ink, fontface = "bold.italic"),
       msp_text_pt(kd_x, baseline, rep("KD", length(FKA_ARMS)), FKA_TEXT_PT, hjust = 0, colour = ink))
}

fka_page <- function(panel, layers, data)
  msp_artboard_panel(unname(layers), data, c(0, 0, FKA_WIDTH_PT[[panel]], FKA_HEIGHT_PT),
                     bg = "transparent")

## ---- D: the gene was depleted -------------------------------------------------

fka_depletion <- function(colour_of) {
  eff <- fkb_efficiency()
  eff <- eff[eff$reported %in% FKA_ARMS, ]
  eff$gene <- as.character(eff$reported)
  p <- vapply(FKA_ARMS, function(a)
    stats::wilcox.test(scaled ~ group, data = eff[eff$gene == a, ], exact = FALSE)$p.value, 0)
  stopifnot("a depletion test is not the Wilcoxon the legend reports" = all(abs(p - .0294) < .01),
            "an arm of Figure 3D is not four wells of each kind" =
              all(table(eff$gene, eff$group) == FKB_WELLS))
  limits <- c(0, 1.08)
  left <- FKA_AXIS_X[["D"]]
  pitch <- (FKA_RIGHT_X[["D"]] - left) / 2
  centre <- left + pitch * (seq_len(2L) - .5)
  eff$ink <- ifelse(eff$group == "Ctrl", FKA_CONTROL, colour_of[eff$gene])
  ## four wells side by side, so that none hides another
  eff <- eff[order(eff$gene, eff$group), ]
  eff$px <- centre[as.integer(eff$group)] +
    rep((seq_len(FKB_WELLS) - (FKB_WELLS + 1) / 2) * .15, length.out = nrow(eff)) * pitch
  eff$py <- fka_y(eff$scaled, eff$gene, limits)
  ## A BOX, AS FIGURE 4J DRAWS ONE, with every well on top of it. James, 28 December 2026: "make
  ## the plots format-wise like 4J". 4J is assay_scaled_box(): a box of the quartiles with the
  ## median ruled across it, every point overlaid, a max-normalised axis and one p value per
  ## comparison printed above. That helper is a ggplot panel and this page is drawn in absolute
  ## page points on a grid of four rows shared with E and F, so its geometry cannot be called here;
  ## what is copied is its treatment, element for element, listed above.
  ## With four wells a hinge is a quartile and the whiskers are the range, which is what
  ## geom_boxplot draws at n = 4 as well.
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
  ## where 4J prints its own. The band is FKA_ROW_GAP tall, so the label stands clear of the row
  ## above as well as of its own.
  p_rows <- match(FKA_ARMS, FKA_ARMS)
  p_text <- data.frame(x = mean(centre),
                       baseline = FKA_ROW_TOP[p_rows] - FKA_ABOVE,
                       label = msp_p_markdown(p[FKA_ARMS], bare_mantissa = TRUE),
                       stringsAsFactors = FALSE)
  p_text$width <- vapply(gsub("<[^>]*>|[*]", "", p_text$label), msp_width_pt, 0,
                         size = FKA_TEXT_PT)
  stopifnot("a p value of Figure 3D is wider than the plot it stands over" =
              all(p_text$width <= FKA_RIGHT_X[["D"]] - left),
            "a p value of Figure 3D does not clear the row above it" =
              all(p_text$baseline - FKA_CAP * FKA_TEXT_PT >= FKA_ROW_TOP - FKA_ROW_GAP))
  foot <- FKA_BLOCK[2L]
  ## The gene name and "KD" under it, both turned and in the gene's color, centred together on the row.
  kd <- "KD"
  names_wide <- vapply(FKA_ARMS, msp_width_pt, 0, size = FKA_TITLE_PT, face = "bold.italic")
  stopifnot("a gene name is longer than its row is tall" = all(names_wide < FKA_ROW_HEIGHT),
            "the KD label of Figure 3D is longer than its row is tall" =
              msp_width_pt(kd, FKA_TITLE_PT) < FKA_ROW_HEIGHT,
            "Figure 3D's plot no longer stands FKA_NAME_CLEAR_PT from its gene names" =
              abs((FKA_TITLE_X[["D"]] - FKA_CAP * FKA_TITLE_PT - FKA_NAME_RIGHT) -
                  FKA_NAME_CLEAR_PT) < 1e-9,
            "Figure 3D's gene names run into its plot" =
              FKA_NAME_RIGHT < FKA_TITLE_X[["D"]] - FKA_CAP * FKA_TITLE_PT,
            "a tick label of Figure 3D is wider than the room left of its axis" =
              max(vapply(c("0", "1"), msp_width_pt, 0, size = FKA_TEXT_PT)) <
              FKA_AXIS_X[["D"]] - FKA_TICK - 1.4 - (FKA_TITLE_X[["D"]] + FKA_DESCENDER * FKA_TITLE_PT),
            "a group label of Figure 3D is wider than its column" =
              max(vapply(c("Ctrl", kd), msp_width_pt, 0, size = FKA_TEXT_PT)) < pitch)
  cat(sprintf("3D: depletion p %s\n", paste(sprintf("%s %.3f", FKA_ARMS, p), collapse = ", ")))
  cat(sprintf("3D: names end at %.2f pt, plot ink starts at %.2f pt, plot ends at %.2f pt\n",
              FKA_NAME_RIGHT, FKA_TITLE_X[["D"]] - FKA_CAP * FKA_TITLE_PT, FKA_RIGHT_X[["D"]]))
  fka_page("D", c(
    lapply(seq_along(FKA_ARMS), function(i)
      msp_text_pt(FKA_NAME_X, FKA_ROW_TOP[i] + FKA_ROW_HEIGHT / 2, FKA_ARMS[i], FKA_TITLE_PT,
                  angle = 90, colour = colour_of[[FKA_ARMS[i]]], fontface = "bold.italic")),
    lapply(seq_along(FKA_ARMS), function(i)
      msp_text_pt(FKA_NAME_X + FKA_NAME_LEAD, FKA_ROW_TOP[i] + FKA_ROW_HEIGHT / 2, kd,
                  FKA_TITLE_PT, angle = 90, colour = colour_of[[FKA_ARMS[i]]])),
    fka_title("D", "Target expression (max-normalised)"),
    fka_axes("D", centre, c(0, 1), limits, y_minor = c(.25, .5, .75)),
    ## The box: whisker, hinges and median, then the four wells on top of it.
    list(ggplot2::geom_segment(data = box, ggplot2::aes(x = px, xend = px, y = y_lower,
           yend = y_upper, colour = ink), linewidth = msp_pt_to_linewidth(FKA_AXIS_PT)),
         ggplot2::geom_rect(data = box, ggplot2::aes(xmin = px - half, xmax = px + half,
           ymin = y_q3, ymax = y_q1, colour = ink), fill = NA,
           linewidth = msp_pt_to_linewidth(FKA_AXIS_PT)),
         fka_bars(med, .9), fka_dots(eff, 1.2),
         msp_richtext_pt(p_text$x, p_text$baseline, p_text$label, FKA_TEXT_PT, hjust = .5),
         msp_text_pt(centre, foot + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT, c("Ctrl", kd),
                     FKA_TEXT_PT))), list(points = eff, boxes = box, tests = p_text))
}

## ---- E: the change from control along the chain axis ---------------------------

# One point per well: that well's sphingolipids of one N-acyl length against the control well of the
# SAME replicate block, so the block is differenced out rather than averaged over. The bar is the mean
# of the four, which is the quantity Table S15 fits, and fkb_abundance() asserts it against that fit.
fka_change <- function(colour_of) {
  wells <- fkb_abundance(FKB_ARMS[FKB_ARMS %in% FKA_ARMS])
  control <- wells[wells$depleted_gene == "none", ]
  stopifnot("Figure 3E has no control well for a replicate block and length" =
              !anyDuplicated(control[c("replicate_block", "n_acyl_carbons")]))
  d <- wells[wells$depleted_gene %in% FKA_ARMS, ]
  d$gene <- d$depleted_gene
  d$delta <- d$mean_log2_abundance - control$mean_log2_abundance[
    match(paste(d$replicate_block, d$n_acyl_carbons),
          paste(control$replicate_block, control$n_acyl_carbons))]
  stopifnot("a knockdown well of Figure 3E has no control well of its own replicate block" =
              !anyNA(d$delta),
            "Figure 3E does not draw four wells per length and gene" =
              all(table(d$gene, d$n_acyl_carbons) == FKB_WELLS),
            "a change of Figure 3E runs past its axis" =
              all(d$delta > FKA_CHANGE[1L] & d$delta < FKA_CHANGE[2L]))

  ## The nine lengths stand at an even pitch, as the approved mock draws them: 22 to 26 run one by one
  ## and 14 to 20 two by two, so a chain axis to scale would leave the left half empty.
  left <- FKA_AXIS_X[["E"]]
  lengths <- FKB_CHAIN_LENGTHS
  pitch <- (FKA_RIGHT_X[["E"]] - left) / length(lengths)
  centre <- left + pitch * (seq_along(lengths) - .5)
  x_of <- function(k) centre[match(k, lengths)]

  d <- d[order(d$gene, d$n_acyl_carbons, d$replicate_block), ]
  d$ink <- unname(colour_of[d$gene])
  d$px <- x_of(d$n_acyl_carbons) +
    rep((seq_len(FKB_WELLS) - (FKB_WELLS + 1) / 2) * .17, length.out = nrow(d)) * pitch
  d$py <- fka_y(d$delta, d$gene, FKA_CHANGE)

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
  mean_of$half <- .30 * pitch
  mean_of$py <- fka_y(mean_of$delta, mean_of$gene, FKA_CHANGE)

  zero <- fka_y(0, FKA_ARMS, FKA_CHANGE)
  foot <- FKA_BLOCK[2L]
  label_y <- foot + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT
  title <- "N-acyl chain length (carbons)"
  stopifnot("Figure 3E's x title is wider than its axis" =
              msp_width_pt(title, FKA_TITLE_PT) < FKA_RIGHT_X[["E"]] - left,
            "a length label of Figure 3E is wider than its column" =
              max(vapply(as.character(lengths), msp_width_pt, 0, size = FKA_TEXT_PT)) < pitch)
  shift <- xtabs(delta ~ gene + n_acyl_carbons, mean_of)[FKA_ARMS, ]
  cat("3E: knockdown minus control, mean log2 abundance\n")
  print(round(shift, 2))
  panel <- fka_page("E", c(
    fka_title("E", "Sphingolipid change (log2, KD \u2212 Ctrl)"),
    fka_row_names("E", colour_of),
    fka_axes("E", centre, c(-1, 0, 1), FKA_CHANGE, y_minor = c(-1.5, -.5, .5, 1.5)),
    list(msp_line_pt(left, zero, FKA_RIGHT_X[["E"]], zero, .3, colour = "grey35"),
         fka_dots(d, 1), fka_bars(mean_of, .9),
         msp_text_pt(centre, label_y, lengths, FKA_TEXT_PT),
         msp_text_pt((left + FKA_RIGHT_X[["E"]]) / 2, label_y + 10.2, title, FKA_TITLE_PT))),
    list(points = d, means = mean_of))
  c(panel, list(source = wells))
}

## ---- F: the two groups of the row's own test, and its p value ---------------------

# Two columns in a row and one p value: the gene's expected lipids and the lipids its named
# rank-sum test compared them with. The membership of both groups is rebuilt from the predicates the
# test was written over and checked against the size, median and p the saved table records, so a
# column can never be a different group from the one the printed p belongs to.
#
# The two columns divide the narrowed axis between them, and every word the panel says stands in the
# column to the RIGHT of that axis, three lines to a row, on that row's own band: the set the row's
# gene is expected to set, in the row's colour; what the test compared it with, in grey; and the one
# p value. Nothing is printed over the plot or under it.
FKA_COLUMN_X <- FKA_AXIS_X[["F"]] + FKA_F_AXIS_PT * c(set = .25, reference = .75)
FKA_JITTER <- .36 * FKA_F_AXIS_PT / 2           # the half-width a column's cloud spreads over
FKA_BAR_HALF <- .40 * FKA_F_AXIS_PT / 2         # and the half-width of its median bar

fka_sets <- function(colour_of) {
  pre <- fkb_tests()
  members <- fkb_memberships()
  pre$gene <- as.character(pre$reported)
  members$gene <- as.character(members$reported)
  own <- pre[pre$gene %in% FKA_ARMS & pre$set == FKA_OWN_SET[pre$gene], ]
  own <- own[match(FKA_ARMS, own$gene), ]
  stopifnot("a row of Figure 3F has no named test of its own gene's lipids" =
              nrow(own) == length(FKA_ARMS) && !anyNA(own$gene),
            "a row of Figure 3F draws a test whose target is not that row's gene" = all(own$own),
            "Figure 3F still carries the Sgms1 C16:0 cell the panel dropped" =
              !any(own$gene == "Sgms1" & own$set == "C16:0 N-acyl sphingolipid"))
  own$set_label <- unname(FKA_SET_LABEL[own$gene])
  own$reference_label <- paste("vs", unname(FKA_REFERENCE_LABEL[own$test]))
  own$label <- msp_p_markdown(own$p_ranksum, bare_mantissa = TRUE)
  own$colour <- unname(colour_of[own$gene])

  d <- do.call(rbind, lapply(seq_len(nrow(own)), function(i) {
    rows <- members[members$gene == own$gene[i] & members$test == own$test[i], ]
    stopifnot("a row of Figure 3F has no rebuilt membership for its own test" = nrow(rows) > 0L)
    rows
  }))
  stopifnot("Figure 3F does not draw every species of both groups of every row" =
              nrow(d) == sum(own$n_set + own$n_reference))

  limits <- c(-FKA_YLIM, FKA_YLIM)
  left <- FKA_AXIS_X[["F"]]
  centre <- unname(FKA_COLUMN_X)
  d$ink <- ifelse(d$role == "set", unname(colour_of[d$gene]), FKB_BG)
  d$px <- FKA_COLUMN_X[d$role] +
    withr::with_seed(FKA_SEED, stats::runif(nrow(d), -1, 1)) * FKA_JITTER
  d$py <- fka_y(pmax(pmin(d$t, FKA_YLIM), -FKA_YLIM), d$gene, limits)
  squished <- sum(abs(d$t) > FKA_YLIM)
  stopifnot("too much of Figure 3F is held at its axis limit to draw it this way" =
              squished / nrow(d) < .01,
            "a cloud of Figure 3F runs past its axis" =
              all(d$px > left & d$px < FKA_RIGHT_X[["F"]]),
            "a median bar of Figure 3F runs past its axis" =
              min(centre) - FKA_BAR_HALF > left &&
              max(centre) + FKA_BAR_HALF < FKA_RIGHT_X[["F"]],
            "the two columns of a row of Figure 3F run into each other" =
              diff(centre) > 2 * FKA_BAR_HALF && diff(centre) > 2 * FKA_JITTER)

  bars <- data.frame(
    px = rep(centre, each = nrow(own)), half = FKA_BAR_HALF,
    py = c(fka_y(own$median_t_set, own$gene, limits),
           fka_y(own$median_t_reference, own$gene, limits)),
    ink = c(own$colour, rep(FKA_REFERENCE, nrow(own))), stringsAsFactors = FALSE)

  ## The text block of each row, in the column right of the axis: three lines, left-aligned on one
  ## edge and centred on the row they belong to, so a row reads straight across from its own plot.
  rows <- match(own$gene, FKA_ARMS)
  middle <- FKA_ROW_TOP[rows] + FKA_ROW_HEIGHT / 2 + FKA_CAP * FKA_TEXT_PT / 2
  text <- data.frame(
    x = FKA_F_TEXT_X,
    baseline = c(middle - FKA_F_LEADING, middle, middle + FKA_F_LEADING),
    label = c(own$set_label, own$reference_label, own$label),
    colour = c(own$colour, rep(FKA_REFERENCE, nrow(own)), own$colour),
    stringsAsFactors = FALSE)
  ## Measured with the markup stripped: a raised exponent is narrower than the digits it is
  ## measured as, so the width the page is checked against is never an under-estimate.
  text$width <- vapply(gsub("<[^>]*>|[*]", "", text$label), msp_width_pt, 0, size = FKA_TEXT_PT)
  stopifnot("a line of Figure 3F's text runs past its page" =
              all(text$x + text$width <= FKA_WIDTH_PT[["F"]] - 3),
            "Figure 3F's text does not clear the axis it stands beside" =
              FKA_F_TEXT_X > FKA_RIGHT_X[["F"]],
            "a text block of Figure 3F runs past the row it belongs to" =
              all(text$baseline - FKA_CAP * FKA_TEXT_PT >= FKA_ROW_TOP[rows]) &&
              all(text$baseline + FKA_DESCENDER * FKA_TEXT_PT <=
                    FKA_ROW_TOP[rows] + FKA_ROW_HEIGHT),
            "a p value of Figure 3F is wider than the text block the axis was solved against" =
              max(text$width) <= FKA_F_TEXT_WIDEST,
            "Figure 3F is not the width the second row leaves it" =
              abs((max(text$x + text$width) - (FKA_TITLE_X[["F"]] -
                     FKA_CAP * FKA_TITLE_PT)) - FKA_F_INK_PT) < 1e-6)

  zero <- fka_y(0, FKA_ARMS, limits)
  cat(sprintf("3F: %d of %d drawn species sit outside +/- %g t and are drawn on the limit\n",
              squished, nrow(d), FKA_YLIM))
  cat(sprintf("3F rows: %s\n", paste(sprintf("%s %s (n = %d, median %.2f) %s (n = %d, %.2f), p = %s",
    own$gene, own$set_label, own$n_set, own$median_t_set, own$reference_label, own$n_reference,
    own$median_t_reference, fka_p(own$p_ranksum)), collapse = "; ")))
  cat(sprintf("3F: ink %.4f against the %.4f the row leaves; widest drawn line %.4f against %.4f\n",
    max(text$x + text$width) - (FKA_TITLE_X[["F"]] - FKA_CAP * FKA_TITLE_PT), FKA_F_INK_PT,
    max(text$width), FKA_F_TEXT_WIDEST))
  cat(sprintf("3F: axis %.2f to %.2f pt (%.2f wide), text from %.2f to %.2f pt of a %g pt page\n",
              left, FKA_RIGHT_X[["F"]], FKA_F_AXIS_PT, FKA_F_TEXT_X, max(text$x + text$width),
              FKA_WIDTH_PT[["F"]]))
  fka_page("F", c(
    fka_title("F", "Knockdown effect (t-statistic, KD \u2212 Ctrl)"),
    fka_row_names("F", colour_of),
    list(msp_line_pt(left, zero, FKA_RIGHT_X[["F"]], zero, .3, colour = FKA_ZERO)),
    fka_axes("F", centre, c(-20, 0, 20), limits),
    list(fka_dots(d[order(d$role == "set"), ], 1.05), fka_bars(bars, 1),
         msp_richtext_pt(text$x, text$baseline, text$label, FKA_TEXT_PT, hjust = 0,
                         colour = text$colour))), list(points = d, tests = own, text = text))
}

## ---- run --------------------------------------------------------------------

fka_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args, "results/figure_panels/Figure3")
  arms <- fkb_arms()
  arms <- arms[match(FKA_ARMS, as.character(arms$reported)), ]
  stopifnot("a gene of the knockdown rows has no hepatocyte gonadal bias" = all(arms$sex_biased))
  colour_of <- stats::setNames(arms$colour, FKA_ARMS)
  panels <- list(D = fka_depletion(colour_of), E = fka_change(colour_of), F = fka_sets(colour_of))
  for (letter in names(panels)) {
    panel <- panels[[letter]]
    manuscript_panel_graphics(panel$plot, file.path(output, paste0("Figure3", letter)), panel$width,
                              panel$height, panel$bg)
    message(sprintf("Figure3%s  %g x %g pt", letter, FKA_WIDTH_PT[[letter]], FKA_HEIGHT_PT))
  }
  ## The well-level abundances E draws go beside the knockdown tables, or into the scratch
  ## directory of a trial run. They hang off panel E, which read them - not off D.
  source_data <- if (length(args)) file.path(output, basename(FKA_SOURCE_DATA)) else FKA_SOURCE_DATA
  stopifnot("Figure 3E's source data is empty" = NROW(panels$E$source) > 0L)
  utils::write.csv(panels$E$source, source_data, row.names = FALSE)
  invisible(panels)
}

if (sys.nframe() == 0L) fka_run()
