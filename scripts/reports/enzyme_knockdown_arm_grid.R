# Figure 3D, 3E and 3F: the enzyme-knockdown read-outs, a row per siRNA arm across all three.
#
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/enzyme_knockdown_arm_grid.R --output=DIR    # to a scratch directory
#
# WHAT IT SAYS. A row is one siRNA arm and reads left to right across the three panels as one
# sentence: the target was depleted (D), the knockdown moved one end of the N-acyl chain axis (E),
# and it moved its own prespecified lipid set and not the others (F). The arm is named once, as a
# coloured word at the right of its row in F, in the gonadal colour of the gene it depletes, and
# that colour carries back across the row.
#
# THREE PAGES, ONE GRID. The three read-outs were one 468 x 380 pt page while they shared the
# second row with the design schematic. The schematic is now in the top row, so the three read-outs
# have the whole text width and each is its own lettered panel, drawn at its own page size rather
# than cut out of a shared one. The row is wider than the old page and a good deal shorter than it:
# the foot of the artboard is held clear for a third row, and the figure read top-heavy while the
# row was 340 pt tall. The three pages are re-emitted at the new height rather than scaled down to
# it, so the type is unchanged and the loss falls on the plotting area. The four rows still line up
# across the three pages,
# because the arm is named once: FKA_WIDTH_PT and FKA_HEIGHT_PT set the pages, and fka_align() puts
# the four facet rows of all three on the same page lines by giving each page the top and bottom
# margin its own axis furniture does not use. That alignment is asserted, not eyeballed.
#
# WHAT THE GRID REPLACED. Three panels that carried these read-outs over the same four arms in the
# same order, each repeating the arm names and two of them repeating the chain axis. Two things
# those panels could not say are said here. The chain-length panel drew one arm in colour and the
# rest in grey, so the double dissociation the text claims - Cers6 takes the short end of the
# N-acyl axis and Elovl1 the long end, and neither takes the other's - had to be taken on trust;
# every arm now has its own curve in its own row. And the lipid-set panel drew its point cloud from
# the saved FigureS13B_points.csv, which holds four arms and not the Elovl3-ordered one, so the arm
# the other two were built on was absent from the lipid read-out; F reads Table S15, which fits all
# five.
#
# WHAT IT GIVES UP. The eighteen lipid classes are pooled into one column of F, so the figure no
# longer says class by class that the other lipids did not move. That survey is Figure S13B, drawn
# by scripts/reports/enzyme_knockdown_class_survey.R, and the Results sentence that leans on its
# breadth cites it. The in vivo sex-effect curve that the old chain-length panel drew above its own
# has no place here and is Figure S12C's companion in the supplement.
#
# THE SET COLUMNS ARE NAMED AT THE TOP, TURNED. The set names are long and were the tallest thing
# on the page when they ran along the bottom: they pushed the chain-length axis title away from its
# own axis. They are abbreviated and turned through 90 degrees on a top axis, the convention of
# Figure 6C (scripts/reports/saved_panels_zonation.R, axis.text.x.top at angle 90), and the full
# definitions are in the legend. Nothing is set below 7 pt; the space is bought by the abbreviation.
# The turned names are also what sets the headroom the other two pages are padded up to, so the
# three panel letters sit on one baseline with the grid itself.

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
## Abbreviated set names, turned through 90 degrees on a top axis. The legend carries the full
## definitions; FKA_LABEL_CEILING keeps the turned block from growing back into the headroom the
## abbreviation bought, which is what pushed the chain-length axis title down.
FKA_SET_LABEL <- c("C16:0 N-acyl", "C24+ N-acyl", "SM", "16:1/18:1", "Other")
FKA_LABEL_CEILING <- 44   # pt, the tallest a turned set name may print
FKA_YLIM <- 25
FKA_SEED <- 11L
FKA_JITTER <- .30
FKA_DOT <- .8

## The three pages of Figure 3's second row, in points. The row runs the full text width of the
## artboard (584.5 pt between 14.4108 and 598.9187) less two column gutters; the widths are shared
## out in the proportions the three read-outs had inside the old single page, with the two narrow
## ones given back the axis furniture they now have to carry on their own.
FKA_WIDTH_PT <- c(D = 101, E = 140, F = 304)
FKA_HEIGHT_PT <- 270
FKA_MARGIN_PT <- 72 / 25.4        # the 1 mm plot margin every page starts from

fka_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))

# A row's theme: the row divisions are the facet strips, the x axis is drawn once at the bottom.
fka_rows <- function(strip = FALSE) {
  ggplot2::theme(strip.background = ggplot2::element_blank(),
    strip.text.y = if (strip)
      ggtext::element_markdown(size = 7, angle = 0, hjust = 0, halign = 0, lineheight = 1.15,
                               margin = ggplot2::margin(0, 0, 0, 1.4, "mm")) else
      ggplot2::element_blank(),
    panel.spacing.y = grid::unit(1.4, "mm"),
    plot.margin = ggplot2::margin(FKA_MARGIN_PT, FKA_MARGIN_PT, FKA_MARGIN_PT, FKA_MARGIN_PT,
                                  "pt"))
}

## The page points above the first facet row and below the last, for a plot drawn at a given page
## size. ggplot gives every page its own axis furniture, so these differ between the three.
fka_block <- function(plot, width_pt, height_pt) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = width_pt / 72, height = height_pt / 72,
                       family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  grob <- ggplot2::ggplotGrob(plot)
  at <- grob$layout[grepl("^panel", grob$layout$name), ]
  stopifnot("a read-out of the knockdown grid has no facet rows" = nrow(at) >= 1L)
  heights <- grid::convertHeight(grob$heights, "pt", valueOnly = TRUE)
  c(top = sum(heights[seq_len(min(at$t) - 1L)]),
    bottom = sum(heights[seq(max(at$b) + 1L, length(heights))]))
}

## The four rows have to sit at the same page heights on all three pages, because the arm is named
## once, in F, and the reader carries that name back across the row. Each page is given the top and
## bottom margin it lacks against the tallest furniture of the three - F's turned set names above,
## E's chain-length axis title below - and the result is asserted rather than trusted.
fka_align <- function(plots, width_pt, height_pt) {
  blocks <- vapply(names(plots), function(k) fka_block(plots[[k]], width_pt[[k]], height_pt),
                   c(top = 0, bottom = 0))
  headroom <- max(blocks["top", ])
  footroom <- max(blocks["bottom", ])
  aligned <- stats::setNames(lapply(names(plots), function(k) plots[[k]] +
    ggplot2::theme(plot.margin = ggplot2::margin(
      t = FKA_MARGIN_PT + headroom - blocks["top", k], r = FKA_MARGIN_PT,
      b = FKA_MARGIN_PT + footroom - blocks["bottom", k], l = FKA_MARGIN_PT, unit = "pt"))),
    names(plots))
  got <- vapply(names(aligned), function(k) fka_block(aligned[[k]], width_pt[[k]], height_pt),
                c(top = 0, bottom = 0))
  stopifnot("the four arm rows do not stand at the same height on the three pages" =
              max(abs(got["top", ] - got["top", 1L])) < .01 &&
              max(abs(got["bottom", ] - got["bottom", 1L])) < .01)
  cat(sprintf("3D/3E/3F: facet block from %.2f to %.2f pt on every page (headroom was %s)\n",
              got["top", 1L], height_pt - got["bottom", 1L],
              paste(sprintf("%s %.2f", names(plots), blocks["top", ]), collapse = ", ")))
  aligned
}

# `pooled_spread` narrows the jitter of the reference column alone. The five columns are the same
# width, so the reference column looks the heaviest only because it carries every other lipid; a
# value below 1 draws that column as a tighter stripe without touching the four that are tested.
fka_panel <- function(width_pt = FKA_WIDTH_PT, height_pt = FKA_HEIGHT_PT, pooled_spread = 1) {
  arms <- fkb_arms()
  arms <- arms[arms$reported %in% FKA_ARMS, ]
  arms$reported <- factor(as.character(arms$reported), levels = FKA_ARMS)
  colour_of <- stats::setNames(arms$colour, as.character(arms$reported))

  ## ---- D: the target was depleted -------------------------------------------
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

  ## ---- E: one end of the chain axis -----------------------------------------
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

  ## ---- F: its own set and not the others ------------------------------------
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
    withr::with_seed(FKA_SEED, stats::runif(nrow(d), -FKA_JITTER, FKA_JITTER)) *
      ifelse(d$set == FKB_POOLED, pooled_spread, 1)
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
    ggplot2::scale_x_continuous(breaks = x_of, labels = FKA_SET_LABEL, position = "top",
                                expand = ggplot2::expansion(add = .56)) +
    ggplot2::scale_y_continuous(limits = c(-FKA_YLIM, FKA_YLIM), oob = scales::squish,
                                breaks = seq(-20, 20, 20), labels = msp_minus,
                                expand = ggplot2::expansion(mult = .06)) +
    ggplot2::labs(x = NULL, y = "**Knockdown** effect (t, siRNA \u2212 Neg2)") +
    msp_theme(8) + msp_markdown_titles("y") + fka_rows(strip = TRUE) +
    ## Turned up the page on a top axis, as Figure 6C turns its lipid classes, so that the bottom
    ## of the grid carries nothing but the chain-length axis title.
    ggplot2::theme(
      axis.text.x.top = ggplot2::element_text(size = 7, angle = 90, hjust = 0, vjust = .5),
      axis.line.x.top = ggplot2::element_blank(), axis.ticks.x.top = ggplot2::element_blank())

  ## The turned names must not grow back into the headroom their abbreviation bought.
  tallest <- max(vapply(FKA_SET_LABEL, msp_width_pt, 0, size = 7))
  stopifnot("a turned set name of the knockdown grid is taller than its headroom allows" =
              tallest <= FKA_LABEL_CEILING)

  plots <- fka_align(list(D = left, E = middle, F = right), width_pt, height_pt)

  cat(sprintf("3D/3E/3F: %d arms; efficiency p %s; turned set names up to %.1f pt tall\n",
              length(FKA_ARMS),
              paste(sprintf("%s %.3f", eff_p$reported, eff_p$p_value), collapse = ", "), tallest))
  cat(sprintf("3F: %d of %d drawn species sit outside +/- %g t and are drawn on the limit\n",
              squished, nrow(d), FKA_YLIM))
  cat(sprintf("3F own cells: %s\n", paste(sprintf("%s/%s median %.2f vs reference %.2f, p = %s%s",
    own$reported, own$set, own$median_t_set, own$median_t_reference, fka_p(own$p_ranksum),
    ifelse(own$prespecified, "", " (post hoc)")), collapse = "; ")))
  list(plots = plots, width = width_pt, height = height_pt)
}

## ---- run --------------------------------------------------------------------

fka_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args, "results/figure_panels/Figure3")
  panel <- fka_panel()
  for (letter in names(panel$plots))
    fkb_save(panel$plots[[letter]], output, paste0("Figure3", letter),
             panel$width[[letter]], panel$height)
  invisible(panel)
}

if (sys.nframe() == 0L) fka_run()
