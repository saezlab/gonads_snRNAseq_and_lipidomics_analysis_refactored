# Figure 3 knockdown block, candidate "sets": every arm against every prespecified lipid set.
#
#   Rscript scripts/reports/figure3_knockdown_block_sets.R                 # to _candidates/
#   Rscript scripts/reports/figure3_knockdown_block_sets.R --output=DIR    # to a scratch directory
#
# WHAT IT SHOWS. A five by five grid: one row per siRNA arm, one column per prespecified lipid set,
# and a fifth column holding every lipid in none of the sets. A cell carries the knockdown t of each
# species of that set in that arm, its median, and - dashed - the median of the reference group the
# set's rank-sum test was run against. The cell where an arm meets the set it targets is drawn in the
# gonadal colour of the gene it depletes and carries that test's p; every other cell is grey.
#
# WHY IT IS OFFERED. the class survey draws each set against the median of the lipid class it sits in, while
# the p it prints compares the set with a different reference: the other N-acyl-resolved
# sphingolipids, all other lipids, or the other chain-resolved glycerolipids. Here the comparison
# drawn is the comparison tested. The grid also carries all five arms and all four sets, where the survey
# carries three arms and three sets, so the off-target cells - the arms that do not move a set - are
# visible as a grid rather than absent.
#
# WHAT IT GIVES UP. The eighteen lipid classes are pooled into one column. The reader can still see
# that a knockdown moved its own set and nothing else that was tested, but not that it left fifteen
# named classes alone one by one; that breadth is the class survey's and is not reproduced here.
#
# GEOMETRY AND STYLE. One page, drawn at its own size and placed at 100%. House type throughout:
# 8 pt axis titles with the bold keyword, 7 pt everywhere else, 0.2 pt axes, no boxed strips, the
# arm named as a coloured word rather than in a legend box. The columns are equal width and carry
# their species count in the label, because the sets differ in size by a factor of twenty-five and
# proportional columns would leave the smallest too narrow to label.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/reports/cohort_panels_assay_reference.R")
source("scripts/reports/cohort_panels_assay_transcripts.R")
source("scripts/reports/figure3_knockdown_block_common.R")

FKS_OTHER <- FKB_POOLED
FKS_WRAP <- c("C16:0 N-acyl sphingolipid" = "C16:0 N-acyl\nsphingolipid",
              "C24+ N-acyl sphingolipid" = "C24+ N-acyl\nsphingolipid",
              "Sphingomyelin" = "Sphingo-\nmyelin",
              "Glycerolipid with 16:1 or 18:1" = "Glycerolipid\n16:1 or 18:1",
              "All other lipids" = "All other\nlipids")
FKS_ORDER <- c("C16:0 N-acyl sphingolipid", "C24+ N-acyl sphingolipid", "Sphingomyelin",
               "Glycerolipid with 16:1 or 18:1", FKS_OTHER)
FKS_SEED <- 7L
FKS_JITTER <- .33
FKS_DOT <- .85
FKS_YLIM <- 25

fks_panel <- function(width_pt = 576, height_pt = 206) {
  arms <- fkb_arms()
  effects <- fkb_effects()
  pre <- fkb_tests()
  d <- fkb_set_long(effects, FKS_ORDER)

  n_set <- tapply(d$lipid[d$reported == levels(d$reported)[1L]],
                  d$set[d$reported == levels(d$reported)[1L]], function(x) length(unique(x)))
  stopifnot("a prespecified set is drawn with no species" = all(n_set > 0),
            "the set columns do not cover every drawn species once over" =
              sum(n_set) >= attr(effects, "species"))
  labels <- sprintf("%s\nn = %d", sub("\n$", "", FKS_WRAP[levels(d$set)]), n_set[levels(d$set)])
  labels <- vapply(strsplit(labels, "\n"), function(p)
    paste(c(p[1L], if (length(p) == 3L) p[2L] else "", utils::tail(p, 1L)), collapse = "\n"), "")

  ## The colour of a cell: the arm's own gonadal colour where it is the set's target, grey elsewhere.
  own <- pre[pre$own, c("reported", "set", "p_ranksum", "prespecified", "median_t_set",
                        "median_t_reference")]
  own$set <- factor(own$set, levels = FKS_ORDER)
  d$key <- paste(d$reported, d$set)
  d$own <- d$key %in% paste(own$reported, own$set)
  colour_of <- stats::setNames(arms$colour, as.character(arms$reported))
  d$colour <- ifelse(d$own, colour_of[as.character(d$reported)], FKB_BG)

  ## Medians: the set's own, drawn solid, and the reference the test used, dashed. Both are read from
  ## the saved table for every arm and set, not recomputed here, so the bar and the p agree.
  med <- pre[c("reported", "set", "median_t_set", "median_t_reference", "p_ranksum", "own",
               "prespecified")]
  med$set <- factor(med$set, levels = FKS_ORDER)
  med <- med[!is.na(med$set), ]
  med$colour <- ifelse(med$own, colour_of[as.character(med$reported)], "grey45")
  ## The pooled column carries no test; its median is computed from the species drawn in it.
  pooled <- stats::aggregate(t ~ reported + set, d[d$set == FKS_OTHER, ], stats::median)
  stopifnot("the pooled column is missing an arm" = nrow(pooled) == nlevels(d$reported))

  ## A recomputed check that the saved medians are the medians of the species drawn.
  check <- stats::aggregate(t ~ reported + set, d[d$set != FKS_OTHER, ], stats::median)
  check <- merge(check, med[c("reported", "set", "median_t_set")], by = c("reported", "set"))
  drift <- abs(check$t - check$median_t_set)
  cat(sprintf("sets: largest drift between a drawn median and the saved one %.3f t\n", max(drift)))
  stopifnot("a drawn set's median is not the median the test table records" = max(drift) < .25)

  x_of <- stats::setNames(seq_along(FKS_ORDER), FKS_ORDER)
  d$x <- x_of[as.character(d$set)] +
    withr::with_seed(FKS_SEED, stats::runif(nrow(d), -FKS_JITTER, FKS_JITTER))
  med$x <- x_of[as.character(med$set)]
  pooled$x <- x_of[as.character(pooled$set)]

  ## The fitted t runs from -41.5 to +30.2, and letting those few species set the axis flattens
  ## every median on the page. The axis is held at +/- FKS_YLIM and the species outside it are drawn
  ## on the limit rather than dropped, so none leaves the panel silently; the count is printed and
  ## kept small by assertion.
  squished <- sum(abs(d$t) > FKS_YLIM)
  cat(sprintf("sets: %d of %d drawn species (%.2f%%) sit outside +/- %g t and are drawn on the limit\n",
              squished, nrow(d), 100 * squished / nrow(d), FKS_YLIM))
  stopifnot("too much of the panel is held at its axis limit to draw it this way" =
              squished / nrow(d) < .01,
            "a median the panel draws is outside its own axis" =
              max(abs(c(med$median_t_set, med$median_t_reference, pooled$t))) < FKS_YLIM)

  p_label <- own
  p_label$label <- sprintf("%s%s", g_sets_p(own$p_ranksum), ifelse(own$prespecified, "", "*"))
  p_label$x <- x_of[as.character(own$set)]
  p_label$y <- Inf

  strips <- stats::setNames(sprintf("<span style='color:%s'>*%s*</span><br>siRNA",
                                    arms$colour, arms$reported), as.character(arms$reported))

  plot <- ggplot2::ggplot(d, ggplot2::aes(x, t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(.3), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(colour = colour), shape = 16, size = FKS_DOT, stroke = 0) +
    ggplot2::geom_segment(data = med, inherit.aes = FALSE, linetype = "22",
      ggplot2::aes(x = x - .36, xend = x + .36, y = median_t_reference, yend = median_t_reference),
      colour = "grey30", linewidth = msp_pt_to_linewidth(.4)) +
    ggplot2::geom_segment(data = med, inherit.aes = FALSE,
      ggplot2::aes(x = x - .36, xend = x + .36, y = median_t_set, yend = median_t_set,
                   colour = colour), linewidth = msp_pt_to_linewidth(1.1)) +
    ggplot2::geom_segment(data = pooled, inherit.aes = FALSE,
      ggplot2::aes(x = x - .36, xend = x + .36, y = t, yend = t), colour = "grey45",
      linewidth = msp_pt_to_linewidth(1.1)) +
    ggplot2::geom_text(data = p_label, inherit.aes = FALSE,
      ggplot2::aes(x = x, y = y, label = label, colour = colour_of[as.character(reported)]),
      family = manuscript_panel_font, size = 7, size.unit = "pt", vjust = 1.25, hjust = .5,
      show.legend = FALSE) +
    ggplot2::facet_grid(reported ~ ., labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(breaks = x_of, labels = labels,
                                expand = ggplot2::expansion(add = .56)) +
    ggplot2::scale_y_continuous(limits = c(-FKS_YLIM, FKS_YLIM), oob = scales::squish,
                                breaks = seq(-20, 20, 20), labels = msp_minus,
                                expand = ggplot2::expansion(mult = .06)) +
    ggplot2::labs(x = NULL, y = "**Knockdown** effect (t, siRNA \u2212 Neg2)") +
    msp_theme(8) + msp_markdown_titles("y") +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text.y = ggtext::element_markdown(size = 7, angle = 0, hjust = 0, halign = 0,
        lineheight = 1.15, margin = ggplot2::margin(0, 0, 0, 1.4, "mm")),
      axis.text.x = ggplot2::element_text(size = 7, lineheight = .95, vjust = 1),
      axis.ticks.x = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(1.5, "mm"))

  cat(sprintf("sets: %d arms x %d columns; %s\n", nlevels(d$reported), nlevels(d$set),
    paste(sprintf("%s %d", levels(d$set), n_set[levels(d$set)]), collapse = "; ")))
  cat(sprintf("sets own cells: %s\n", paste(sprintf("%s/%s median %.2f vs reference %.2f, p = %s%s",
    own$reported, own$set, own$median_t_set, own$median_t_reference, sub("^p = ", "", g_sets_p(own$p_ranksum)),
    ifelse(own$prespecified, "", " (post hoc)")), collapse = "; ")))
  list(plot = plot, width = width_pt, height = height_pt, data = d, own = own)
}

g_sets_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "p = \\1", msp_p_plotmath(p))

## ---- run --------------------------------------------------------------------

fks_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args)
  panel <- fks_panel()
  fkb_save(panel$plot, output, "fig3dg_sets", panel$width, panel$height)

  ## The block this candidate proposes, over the area Figure 3 gives D to G: the design schematic
  ## and the two read-out panels as the figure already carries them, with this grid in place of 3F.
  ## E and F are rebuilt from the same tables rather than lifted from the live panels, so the
  ## preview is one script's output; their content is unchanged.
  source("scripts/reports/enzyme_knockdown_design_schematic.R")
  arms <- fkb_arms()
  four <- arms[arms$reported != "Elovl6", ]
  four$reported <- droplevels(four$reported)
  block_w <- 576
  block_h <- 10 + 220 + 18 + panel$height
  items <- list(
    list(plot = fkb_design_panel(), letter = "D", x = 0, y = 18, w = 118, h = 212),
    list(plot = fkb_efficiency_panel(four), letter = "E", x = 135, y = 34, w = 231, h = 190),
    list(plot = fkb_chain_panel(arms), letter = "F", x = 382, y = 10, w = 194, h = 220),
    list(plot = panel$plot, letter = "G", x = 0, y = 10 + 220 + 18,
         w = panel$width, h = panel$height))
  fkb_block(items, file.path(output, "fig3dg_sets_block.pdf"), block_w, block_h)
  message(sprintf("fig3dg_sets_block  %d x %.0f pt", block_w, block_h))
  invisible(panel)
}

if (sys.nframe() == 0L) fks_run()
