# Figure 3D, 3E and 3F: the enzyme-knockdown read-outs, one row per depleted gene across all three.
#
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. A row is one knocked-down gene and reads left to right as one sentence: the gene,
# named at the far left; its transcript was depleted (D); the sphingolipids of its own N-acyl lengths
# changed in abundance (E); and its own lipid set moved and the others did not (F). The gene is
# named once, in the color of its gonadal bias in hepatocytes, and that color marks its knockdown in
# all three panels. Gray is the control in D and E, and every lipid outside the gene's own set in F.
#
# THREE PAGES, ONE SET OF ROWS. Each panel is its own page, drawn in absolute page points. The four
# rows take their heights from FKA_ROW_TOP and FKA_ROW_HEIGHT, which all three pages share, so a row
# is level across the panels by construction. Every plot has its own axes; the tick labels of the x
# axes, which are the same in all four rows, are printed under the last one.
#
# THE PLOT TOPS CARRY THE LETTERS. The top of the first row stands FKA_ROW_TOP[1] below the page top,
# and the layout sets the letters D, E and F on that line. The p values of F and the key of E stand in
# the clear band above each row.
#
# E IS ABUNDANCE, NOT A CONTRAST. Each point is one well: the mean log2 TIC-normalised abundance of the
# sphingolipid species of one N-acyl length. The control wells are the same four in every row. The
# values drawn are written to FKA_SOURCE_DATA, and fkb_abundance() asserts that the differences
# between the lines are the mean logFC of the same species in Table S15.
#
# F POOLS THE LIPID CLASSES. The survey of all eighteen classes, arm by arm, is drawn by
# scripts/reports/enzyme_knockdown_class_survey.R.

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

FKA_ARMS <- c("Cers6", "Elovl1", "Sgms1", "Scd1")   # the four genes the figure follows
FKA_SETS <- c("C16:0 N-acyl sphingolipid", "C24+ N-acyl sphingolipid", "Sphingomyelin",
              "Glycerolipid with 16:1 or 18:1", FKB_POOLED)
FKA_SET_LABEL <- c("C16:0 N-acyl", "C24+ N-acyl", "SM", "16:1/18:1", "Other")
FKA_SOURCE_DATA <- file.path(FKB_KD, "source_data/Figure3E_points.csv")
FKA_YLIM <- 25            # F draws a species beyond +/- this t on the limit
FKA_ABUNDANCE <- c(-15.8, -10)   # E's y axis
FKA_SEED <- 11L

## ---- the pages, in points ----------------------------------------------------

FKA_ROW_HEIGHT <- 33
FKA_ROW_GAP <- 14
FKA_ROW_TOP <- 10 + (seq_along(FKA_ARMS) - 1L) * (FKA_ROW_HEIGHT + FKA_ROW_GAP)
FKA_BLOCK <- c(FKA_ROW_TOP[1L], max(FKA_ROW_TOP) + FKA_ROW_HEIGHT)
FKA_HEIGHT_PT <- 232
FKA_WIDTH_PT <- c(D = 101, E = 173, F = 263)
FKA_AXIS_X <- c(D = 40, E = 28.5, F = 28.5)      # the y axis line of each page
FKA_RIGHT_X <- FKA_WIDTH_PT - c(3, 3, 3)          # the right end of each x axis
FKA_NAME_X <- 11.5                                # baseline of the turned gene names, on D
FKA_TITLE_X <- c(D = 27, E = 8.5, F = 8.5)        # baseline of the turned y axis titles

FKA_TITLE_PT <- 8
FKA_TEXT_PT <- 7
FKA_AXIS_PT <- MSP_AXIS_PT
FKA_TICK <- .8 * 72 / 25.4                        # msp_theme's tick length
FKA_CAP <- .716                                   # Arial's capital height
FKA_ABOVE <- 2.8                                  # a label in the clear band stands this far above a row

FKA_CONTROL <- "grey55"
FKA_ZERO <- "grey70"

fka_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))

fka_dots <- function(d, size) ggplot2::geom_point(data = d, ggplot2::aes(px, py, colour = ink),
  shape = 16, size = size, stroke = 0)
fka_bars <- function(d, pt, ...) ggplot2::geom_segment(data = d, ggplot2::aes(x = px - half,
  xend = px + half, y = py, yend = py, colour = ink), linewidth = msp_pt_to_linewidth(pt), ...)

# The page height of a value in the row of a gene.
fka_y <- function(value, gene, limits)
  FKA_ROW_TOP[match(gene, FKA_ARMS)] +
    (limits[2L] - value) / diff(limits) * FKA_ROW_HEIGHT

# The axes of the four rows of a page: x ticks at page positions, y ticks at values.
fka_axes <- function(panel, x_at, y_at, limits, y_labels = msp_minus(y_at)) {
  left <- FKA_AXIS_X[[panel]]
  right <- FKA_RIGHT_X[[panel]]
  unlist(lapply(seq_along(FKA_ARMS), function(i) {
    top <- FKA_ROW_TOP[i]
    foot <- top + FKA_ROW_HEIGHT
    y <- fka_y(y_at, FKA_ARMS[i], limits)
    list(msp_line_pt(left, top, left, foot, FKA_AXIS_PT, lineend = "square"),
         msp_line_pt(left, foot, right, foot, FKA_AXIS_PT, lineend = "square"),
         msp_line_pt(left - FKA_TICK, y, left, y, FKA_AXIS_PT),
         msp_line_pt(x_at, foot, x_at, foot + FKA_TICK, FKA_AXIS_PT),
         msp_text_pt(left - FKA_TICK - 1.4, y + FKA_CAP * FKA_TEXT_PT / 2, y_labels, FKA_TEXT_PT,
                     hjust = 1))
  }), recursive = FALSE)
}

# A one-line y axis title, turned and centered on the four rows, with its first word in bold.
fka_title <- function(panel, bold, rest) {
  rest <- paste0(" ", rest)
  width <- c(msp_width_pt(bold, FKA_TITLE_PT, "bold"), msp_width_pt(rest, FKA_TITLE_PT))
  stopifnot("a y axis title is longer than the rows it stands beside" =
              sum(width) <= diff(FKA_BLOCK))
  start <- mean(FKA_BLOCK) + sum(width) / 2
  x <- FKA_TITLE_X[[panel]]
  list(msp_text_pt(x, start, bold, FKA_TITLE_PT, hjust = 0, angle = 90, fontface = "bold"),
       msp_text_pt(x, start - width[1L], rest, FKA_TITLE_PT, hjust = 0, angle = 90))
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
  med <- stats::aggregate(scaled ~ gene + group + ink, eff, stats::median)
  med$px <- centre[as.integer(med$group)]
  med$py <- fka_y(med$scaled, med$gene, limits)
  med$half <- .33 * pitch
  foot <- FKA_BLOCK[2L]
  names_wide <- vapply(FKA_ARMS, msp_width_pt, 0, size = FKA_TITLE_PT, face = "bold.italic")
  stopifnot("a gene name is longer than its row is tall" = all(names_wide < FKA_ROW_HEIGHT))
  cat(sprintf("3D: depletion p %s\n", paste(sprintf("%s %.3f", FKA_ARMS, p), collapse = ", ")))
  fka_page("D", c(
    lapply(seq_along(FKA_ARMS), function(i)
      msp_text_pt(FKA_NAME_X, FKA_ROW_TOP[i] + FKA_ROW_HEIGHT / 2, FKA_ARMS[i], FKA_TITLE_PT,
                  angle = 90, colour = colour_of[[FKA_ARMS[i]]], fontface = "bold.italic")),
    fka_title("D", "Target", "expression (max-normalised)"),
    fka_axes("D", centre, c(0, 1), limits),
    list(fka_bars(med, 1.1), fka_dots(eff, 1.2),
         msp_text_pt(centre, foot + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT, c("Ctrl", "KD"),
                     FKA_TEXT_PT))), list(points = eff, medians = med))
}

## ---- E: sphingolipid abundance along the chain axis ----------------------------

fka_chain <- function(colour_of) {
  wells <- fkb_abundance(FKB_ARMS[FKB_ARMS %in% FKA_ARMS])
  stopifnot("an abundance of Figure 3E runs past its axis" =
              all(wells$mean_log2_abundance > FKA_ABUNDANCE[1L] &
                  wells$mean_log2_abundance < FKA_ABUNDANCE[2L]))
  left <- FKA_AXIS_X[["E"]]
  chain_range <- c(13.2, 26.6)
  x_of <- function(k) left + (k - chain_range[1L]) / diff(chain_range) * (FKA_RIGHT_X[["E"]] - left)
  ## the control wells are drawn in every row, beside the knockdown of that row
  d <- do.call(rbind, lapply(FKA_ARMS, function(a) {
    rows <- wells[wells$depleted_gene %in% c("none", a), ]
    rows$gene <- a
    rows$group <- ifelse(rows$depleted_gene == "none", "Ctrl", "KD")
    rows
  }))
  stopifnot("Figure 3E does not draw four control and four knockdown wells per length and gene" =
              all(table(d$gene, d$group, d$n_acyl_carbons) == FKB_WELLS))
  d$ink <- ifelse(d$group == "Ctrl", FKA_CONTROL, colour_of[d$gene])
  d$px <- x_of(d$n_acyl_carbons + ifelse(d$group == "Ctrl", -.13, .13))
  d$py <- fka_y(d$mean_log2_abundance, d$gene, FKA_ABUNDANCE)
  lines <- stats::aggregate(cbind(mean_log2_abundance, px, py) ~ n_acyl_carbons + gene + group + ink,
                            d, mean)
  lines <- lines[order(lines$group, lines$gene, lines$n_acyl_carbons), ]
  d <- d[order(d$group), ]
  foot <- FKA_BLOCK[2L]
  ticks <- seq(14, 26, 2)
  label_y <- foot + FKA_TICK + 1.6 + FKA_CAP * FKA_TEXT_PT
  title <- "N-acyl chain length (carbons)"
  stopifnot("Figure 3E's x title is wider than its axis" =
              msp_width_pt(title, FKA_TITLE_PT) < FKA_RIGHT_X[["E"]] - left)
  shift <- with(lines, tapply(mean_log2_abundance, list(gene, n_acyl_carbons, group), mean))
  shift <- shift[FKA_ARMS, , "KD"] - shift[FKA_ARMS, , "Ctrl"]
  cat("3E: knockdown minus control, mean log2 abundance\n")
  print(round(shift, 2))
  key <- c("Ctrl", "KD")
  panel <- fka_page("E", c(
    fka_title("E", "Sphingolipid", "abundance (mean log2)"),
    fka_axes("E", x_of(ticks), c(-15, -10), FKA_ABUNDANCE),
    list(ggplot2::geom_line(data = lines, ggplot2::aes(px, py, colour = ink,
           group = paste(group, gene)), linewidth = msp_pt_to_linewidth(.8)),
         fka_dots(d, 1),
         msp_text_pt(x_of(seq(14, 26, 4)), label_y, seq(14, 26, 4), FKA_TEXT_PT),
         msp_text_pt((left + FKA_RIGHT_X[["E"]]) / 2, label_y + 10.2, title, FKA_TITLE_PT),
         msp_text_pt(FKA_RIGHT_X[["E"]] - c(msp_width_pt("KD", FKA_TEXT_PT) + 7, 0),
                     FKA_ROW_TOP[1L] - FKA_ABOVE, key, FKA_TEXT_PT, hjust = 1,
                     colour = c(FKA_CONTROL, colour_of[[FKA_ARMS[1L]]])))),
    list(points = d, lines = lines))
  c(panel, list(source = wells))
}

## ---- F: its own lipid set and not the others ------------------------------------

fka_sets <- function(colour_of) {
  effects <- fkb_effects()
  pre <- fkb_tests()
  d <- fkb_set_long(effects, FKA_SETS)
  d <- d[d$reported %in% FKA_ARMS, ]
  d$gene <- as.character(d$reported)
  pre <- pre[pre$reported %in% FKA_ARMS, ]
  pre$gene <- as.character(pre$reported)
  own <- pre[pre$own, ]
  is_own <- function(x) paste(x$gene, x$set) %in% paste(own$gene, own$set)
  med <- pre[!duplicated(pre[c("gene", "set")]), ]
  pooled <- stats::aggregate(t ~ gene + set, d[d$set == FKB_POOLED, ], stats::median)

  limits <- c(-FKA_YLIM, FKA_YLIM)
  left <- FKA_AXIS_X[["F"]]
  pitch <- (FKA_RIGHT_X[["F"]] - left) / length(FKA_SETS)
  centre <- left + pitch * (seq_along(FKA_SETS) - .5)
  x_of <- function(set) centre[match(as.character(set), FKA_SETS)]
  half <- .36 * pitch

  d$ink <- ifelse(is_own(d), colour_of[d$gene], FKB_BG)
  d$px <- x_of(d$set) + withr::with_seed(FKA_SEED, stats::runif(nrow(d), -.30, .30)) * pitch
  d$py <- fka_y(pmax(pmin(d$t, FKA_YLIM), -FKA_YLIM), d$gene, limits)
  squished <- sum(abs(d$t) > FKA_YLIM)
  stopifnot("too much of Figure 3F is held at its axis limit to draw it this way" =
              squished / nrow(d) < .01)
  set_bar <- data.frame(px = x_of(med$set), py = fka_y(med$median_t_set, med$gene, limits), half,
    ink = ifelse(is_own(med), colour_of[med$gene], "grey45"))
  reference_bar <- data.frame(px = x_of(med$set),
    py = fka_y(med$median_t_reference, med$gene, limits), half, ink = "grey30")
  pooled_bar <- data.frame(px = x_of(pooled$set), py = fka_y(pooled$t, pooled$gene, limits), half,
    ink = "grey45")
  own$label <- sprintf("p = %s%s", fka_p(own$p_ranksum), ifelse(own$prespecified, "", "*"))
  stopifnot("a p value of Figure 3F is wider than its column" =
              max(vapply(own$label, msp_width_pt, 0, size = FKA_TEXT_PT)) < pitch)

  zero <- fka_y(0, FKA_ARMS, limits)
  foot <- FKA_BLOCK[2L]
  label_top <- foot + FKA_TICK + 1.6
  stopifnot("a turned set name of Figure 3F runs past the foot of its page" =
              label_top + max(vapply(FKA_SET_LABEL, msp_width_pt, 0, size = FKA_TEXT_PT)) <
              FKA_HEIGHT_PT)
  cat(sprintf("3F: %d of %d drawn species sit outside +/- %g t and are drawn on the limit\n",
              squished, nrow(d), FKA_YLIM))
  cat(sprintf("3F own cells: %s\n", paste(sprintf("%s/%s median %.2f vs reference %.2f, p = %s%s",
    own$gene, own$set, own$median_t_set, own$median_t_reference, fka_p(own$p_ranksum),
    ifelse(own$prespecified, "", " (post hoc)")), collapse = "; ")))
  fka_page("F", c(
    fka_title("F", "Knockdown", "effect (t, KD \u2212 Ctrl)"),
    list(msp_line_pt(left, zero, FKA_RIGHT_X[["F"]], zero, .3, colour = FKA_ZERO)),
    fka_axes("F", centre, c(-20, 0, 20), limits),
    list(fka_dots(d[order(d$ink != FKB_BG), ], .8),
         fka_bars(reference_bar, .4, linetype = "22"), fka_bars(set_bar, 1), fka_bars(pooled_bar, 1),
         msp_text_pt(x_of(own$set), FKA_ROW_TOP[match(own$gene, FKA_ARMS)] - FKA_ABOVE, own$label,
                     FKA_TEXT_PT, colour = colour_of[own$gene]),
         msp_text_pt(centre + FKA_CAP * FKA_TEXT_PT / 2, label_top, FKA_SET_LABEL, FKA_TEXT_PT,
                     hjust = 1, angle = 90))), list(points = d, tests = own))
}

## ---- run --------------------------------------------------------------------

fka_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args, "results/figure_panels/Figure3")
  arms <- fkb_arms()
  arms <- arms[match(FKA_ARMS, as.character(arms$reported)), ]
  stopifnot("a gene of the knockdown rows has no hepatocyte gonadal bias" = all(arms$sex_biased))
  colour_of <- stats::setNames(arms$colour, FKA_ARMS)
  panels <- list(D = fka_depletion(colour_of), E = fka_chain(colour_of), F = fka_sets(colour_of))
  for (letter in names(panels)) {
    panel <- panels[[letter]]
    manuscript_panel_graphics(panel$plot, file.path(output, paste0("Figure3", letter)), panel$width,
                              panel$height, panel$bg)
    message(sprintf("Figure3%s  %g x %g pt", letter, FKA_WIDTH_PT[[letter]], FKA_HEIGHT_PT))
  }
  ## The values E draws go beside the knockdown tables, or into the scratch directory of a trial run.
  source_data <- if (length(args)) file.path(output, basename(FKA_SOURCE_DATA)) else FKA_SOURCE_DATA
  utils::write.csv(panels$E$source, source_data, row.names = FALSE)
  invisible(panels)
}

if (sys.nframe() == 0L) fka_run()
