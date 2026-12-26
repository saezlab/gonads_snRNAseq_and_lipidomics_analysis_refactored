# Figure 3 knockdown block, candidate "armrows": one row per siRNA arm, three read-outs across.
#
#   Rscript scripts/reports/figure3_knockdown_block_armrows.R                 # to _candidates/
#   Rscript scripts/reports/figure3_knockdown_block_armrows.R --output=DIR    # to a scratch directory
#
# WHAT IT SHOWS. Panels E, F and G as one grid. A row is an arm and reads left to right as one
# sentence: the target was depleted, the knockdown moved one end of the N-acyl chain axis, and it
# moved its own prespecified lipid set and not the others. The arm is named once, as a coloured
# word at the right of its row, and that colour carries through the row.
#
# WHY IT IS OFFERED. E, F and G already share their rows - the same four arms, in the same order,
# in three separate panels, each repeating the arm names and two of them repeating the axis. Put on
# one grid the repetition goes and the chain-length read-out becomes per arm, which is what the
# double dissociation in the text is about: Figure 3F draws one arm in colour and the rest in grey,
# so the reader is asked to take the second half of that claim on trust.
#
# WHAT IT GIVES UP. The same breadth the "sets" candidate gives up: the eighteen lipid classes are
# pooled into one column, so the page no longer says class by class that the other lipids did not
# move. It also makes each read-out smaller than it is now - the chain-length curve is drawn at a
# fifth of Figure 3F's height - so a reader looking for the shape of one curve is worse served, and
# the in vivo sex-effect curve Figure 3F draws above its own has no place in the grid and would
# have to stay as a separate panel or move to the supplement.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/reports/cohort_panels_assay_reference.R")
source("scripts/reports/cohort_panels_assay_transcripts.R")
source("scripts/reports/figure3_knockdown_block_common.R")

FKA_ARMS <- c("Cers6", "Elovl1", "Sgms1", "Scd1")   # the four arms the figure follows
FKA_SETS <- c("C16:0 N-acyl sphingolipid", "C24+ N-acyl sphingolipid", "Sphingomyelin",
              "Glycerolipid with 16:1 or 18:1", FKB_POOLED)
## Set names at 45 degrees, the idiom Figure 3G already uses for its class axis: upright they would
## need a 45 pt column pitch, which the grid cannot give the right-hand read-out and leave the
## chain-length axis wide enough to label.
FKA_SET_LABEL <- c("C16:0 N-acyl sphingolipid", "C24+ N-acyl sphingolipid", "Sphingomyelin",
                   "Glycerolipid with 16:1 or 18:1", "All other lipids")
FKA_YLIM <- 25
FKA_SEED <- 11L
FKA_JITTER <- .30
FKA_DOT <- .8

fka_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))

# A row's theme: the row divisions are the facet strips, the x axis is drawn once at the bottom.
fka_rows <- function(strip = FALSE) {
  ggplot2::theme(strip.background = ggplot2::element_blank(),
    strip.text.y = if (strip)
      ggtext::element_markdown(size = 7, angle = 0, hjust = 0, halign = 0, lineheight = 1.15,
                               margin = ggplot2::margin(0, 0, 0, 1.4, "mm")) else
      ggplot2::element_blank(),
    panel.spacing.y = grid::unit(1.4, "mm"),
    plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
}

fka_panel <- function(width_pt = 452, height_pt = 296) {
  arms <- fkb_arms()
  arms <- arms[arms$reported %in% FKA_ARMS, ]
  arms$reported <- factor(as.character(arms$reported), levels = FKA_ARMS)
  colour_of <- stats::setNames(arms$colour, as.character(arms$reported))

  ## ---- left: the target was depleted ----------------------------------------
  eff <- fkb_efficiency()
  eff <- eff[eff$reported %in% FKA_ARMS, ]
  eff$reported <- factor(as.character(eff$reported), levels = FKA_ARMS)
  eff_med <- stats::aggregate(scaled ~ reported + group, eff, stats::median)
  eff_p <- do.call(rbind, lapply(FKA_ARMS, function(a) {
    d <- eff[eff$reported == a, ]
    data.frame(reported = factor(a, levels = FKA_ARMS),
               p_value = stats::wilcox.test(scaled ~ group, data = d, exact = FALSE)$p.value)
  }))
  stopifnot("an efficiency test is not the Wilcoxon the live panel reports" =
              all(abs(eff_p$p_value - 0.0294) < .01))
  eff$x <- as.integer(eff$group) +
    withr::with_seed(FKA_SEED, stats::runif(nrow(eff), -.13, .13))
  eff_med$x <- as.integer(eff_med$group)
  left <- ggplot2::ggplot(eff, ggplot2::aes(x, scaled)) +
    ggplot2::geom_segment(data = eff_med, inherit.aes = FALSE,
      ggplot2::aes(x = x - .34, xend = x + .34, y = scaled, yend = scaled,
                   colour = colour_of[as.character(reported)]),
      linewidth = msp_pt_to_linewidth(1.1)) +
    ggplot2::geom_point(shape = 16, size = .9, colour = "grey25") +
    ggplot2::facet_grid(reported ~ .) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(breaks = c(1, 2), labels = c("Ctrl", "KD"),
                                expand = ggplot2::expansion(add = .52)) +
    ggplot2::scale_y_continuous(limits = c(0, 1.08), breaks = c(0, 1),
                                expand = ggplot2::expansion(mult = .04)) +
    ggplot2::labs(x = NULL, y = "**Target** expression<br>(max-normalised)") +
    msp_theme(8) + msp_markdown_titles("y") + fka_rows()

  ## ---- middle: one end of the chain axis ------------------------------------
  chain <- fkb_chain()
  chain <- chain[chain$reported %in% FKA_ARMS, ]
  chain$reported <- factor(as.character(chain$reported), levels = FKA_ARMS)
  ## every arm's curve in pale grey behind each row, so a row is read against the others
  backdrop <- do.call(rbind, lapply(FKA_ARMS, function(a) {
    d <- chain
    d$row <- factor(a, levels = FKA_ARMS)
    d$series <- paste(a, d$reported)
    d
  }))
  chain$row <- chain$reported
  middle <- ggplot2::ggplot(chain, ggplot2::aes(C, median_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(.3), colour = "grey70") +
    ggplot2::geom_line(data = backdrop, ggplot2::aes(group = series), linewidth = .25,
                       colour = "grey85") +
    ggplot2::geom_line(ggplot2::aes(colour = colour_of[as.character(reported)]), linewidth = .45) +
    ggplot2::geom_point(ggplot2::aes(colour = colour_of[as.character(reported)]), shape = 16,
                        size = 1.1) +
    ggplot2::facet_grid(row ~ .) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(breaks = seq(14, 26, 4)) +
    ggplot2::scale_y_continuous(breaks = seq(-10, 10, 10), labels = msp_minus,
                                expand = ggplot2::expansion(mult = .10)) +
    ggplot2::labs(x = "N-acyl chain length (carbons)", y = "**Knockdown** effect<br>(median t)") +
    msp_theme(8) + msp_markdown_titles("y") + fka_rows()

  ## ---- right: its own set and not the others --------------------------------
  effects <- fkb_effects()
  pre <- fkb_tests()
  d <- fkb_set_long(effects, FKA_SETS)
  d <- d[d$reported %in% FKA_ARMS, ]
  d$reported <- factor(as.character(d$reported), levels = FKA_ARMS)
  own <- pre[pre$own & pre$reported %in% FKA_ARMS, ]
  own$reported <- factor(as.character(own$reported), levels = FKA_ARMS)
  own$set <- factor(own$set, levels = FKA_SETS)
  d$own <- paste(d$reported, d$set) %in% paste(own$reported, own$set)
  d$ink <- ifelse(d$own, colour_of[as.character(d$reported)], FKB_BG)

  med <- pre[pre$reported %in% FKA_ARMS, ]
  med$reported <- factor(as.character(med$reported), levels = FKA_ARMS)
  med$set <- factor(med$set, levels = FKA_SETS)
  med <- med[!duplicated(med[c("reported", "set")]), ]
  med$ink <- ifelse(paste(med$reported, med$set) %in% paste(own$reported, own$set),
                    colour_of[as.character(med$reported)], "grey45")
  pooled <- stats::aggregate(t ~ reported + set, d[d$set == FKB_POOLED, ], stats::median)
  pooled$ink <- "grey45"

  x_of <- stats::setNames(seq_along(FKA_SETS), FKA_SETS)
  d$x <- x_of[as.character(d$set)] +
    withr::with_seed(FKA_SEED, stats::runif(nrow(d), -FKA_JITTER, FKA_JITTER))
  med$x <- x_of[as.character(med$set)]
  pooled$x <- x_of[as.character(pooled$set)]
  own$x <- x_of[as.character(own$set)]
  own$label <- sprintf("p = %s%s", fka_p(own$p_ranksum), ifelse(own$prespecified, "", "*"))

  squished <- sum(abs(d$t) > FKA_YLIM)
  stopifnot("too much of the grid is held at its axis limit to draw it this way" =
              squished / nrow(d) < .01)

  strips <- stats::setNames(sprintf("<span style='color:%s'>*%s*</span><br>siRNA",
    colour_of[FKA_ARMS], FKA_ARMS), FKA_ARMS)
  right <- ggplot2::ggplot(d, ggplot2::aes(x, t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(.3), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(colour = ink), shape = 16, size = FKA_DOT, stroke = 0) +
    ggplot2::geom_segment(data = med, inherit.aes = FALSE, linetype = "22",
      ggplot2::aes(x = x - .36, xend = x + .36, y = median_t_reference,
                   yend = median_t_reference), colour = "grey30",
      linewidth = msp_pt_to_linewidth(.4)) +
    ggplot2::geom_segment(data = med, inherit.aes = FALSE,
      ggplot2::aes(x = x - .36, xend = x + .36, y = median_t_set, yend = median_t_set,
                   colour = ink), linewidth = msp_pt_to_linewidth(1)) +
    ggplot2::geom_segment(data = pooled, inherit.aes = FALSE,
      ggplot2::aes(x = x - .36, xend = x + .36, y = t, yend = t, colour = ink),
      linewidth = msp_pt_to_linewidth(1)) +
    ggplot2::geom_text(data = own, inherit.aes = FALSE,
      ggplot2::aes(x = x, y = Inf, label = label, colour = colour_of[as.character(reported)]),
      family = manuscript_panel_font, size = 7, size.unit = "pt", vjust = 1.2, hjust = .5) +
    ggplot2::facet_grid(reported ~ ., labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(breaks = x_of, labels = FKA_SET_LABEL,
                                expand = ggplot2::expansion(add = .56)) +
    ggplot2::scale_y_continuous(limits = c(-FKA_YLIM, FKA_YLIM), oob = scales::squish,
                                breaks = seq(-20, 20, 20), labels = msp_minus,
                                expand = ggplot2::expansion(mult = .06)) +
    ggplot2::labs(x = NULL, y = "**Knockdown** effect (t, siRNA \u2212 Neg2)") +
    msp_theme(8) + msp_markdown_titles("y") + fka_rows(strip = TRUE) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
                   axis.ticks.length.x = grid::unit(1.2, "pt"))

  plot <- left + middle + right + patchwork::plot_layout(widths = c(.80, 1.25, 3.3))

  cat(sprintf("armrows: %d arms; efficiency p %s\n", length(FKA_ARMS),
              paste(sprintf("%s %.3f", eff_p$reported, eff_p$p_value), collapse = ", ")))
  cat(sprintf("armrows: %d of %d drawn species sit outside +/- %g t and are drawn on the limit\n",
              squished, nrow(d), FKA_YLIM))
  cat(sprintf("armrows own cells: %s\n", paste(sprintf("%s/%s median %.2f vs reference %.2f, p = %s%s",
    own$reported, own$set, own$median_t_set, own$median_t_reference, fka_p(own$p_ranksum),
    ifelse(own$prespecified, "", " (post hoc)")), collapse = "; ")))
  list(plot = plot, width = width_pt, height = height_pt)
}

## ---- run --------------------------------------------------------------------

fka_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args)
  panel <- fka_panel()
  fkb_save(panel$plot, output, "fig3dg_armrows", panel$width, panel$height)

  ## The block this candidate proposes: the design schematic and one grid, in one row.
  source("scripts/reports/enzyme_knockdown_design_schematic.R")
  block_h <- 10 + panel$height
  items <- list(
    list(plot = fkb_design_panel(), letter = "D", x = 0, y = 10 + (panel$height - 212) / 2,
         w = 118, h = 212),
    list(plot = panel$plot, letter = "E", x = 124, y = 10, w = panel$width, h = panel$height))
  fkb_block(items, file.path(output, "fig3dg_armrows_block.pdf"), 576, block_h)
  message(sprintf("fig3dg_armrows_block  576 x %.0f pt", block_h))
  invisible(panel)
}

if (sys.nframe() == 0L) fka_run()
