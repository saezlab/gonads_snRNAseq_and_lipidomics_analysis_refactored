# Figure 3 knockdown block, candidate "forest": the size of each knockdown's own effect, with
# its interval, against the same four sets scored in every arm.
#
#   Rscript scripts/reports/figure3_knockdown_block_forest.R                 # to _candidates/
#   Rscript scripts/reports/figure3_knockdown_block_forest.R --output=DIR    # to a scratch directory
#
# WHAT IT SHOWS. Four blocks, one per prespecified lipid set, each holding the five siRNA arms. A
# row is the Hodges-Lehmann shift of that arm's knockdown t for that set against the reference the
# set's rank-sum test used, with its 95% confidence interval: the location shift the test is a test
# of. The arm that targets the set is drawn in the gonadal colour of the gene it depletes and
# carries the test's p; the other four are grey and are the specificity control.
#
# WHY IT IS OFFERED. It is the most direct statement of what the Results say. Where the class survey asks
# the reader to see a shift in a cloud, this draws the shift, with the uncertainty on it, and puts
# the four arms that did not move the set on the same axis beside it. It is also the smallest of
# the candidates: at 236 x 212 pt it fits beside the design schematic in one row.
#
# WHAT IT GIVES UP. Everything below the summary. No species is drawn, no lipid class is named, and
# the eighteen classes the class survey shows unmoved are not on the page at all; a reader who wants to
# know whether a knockdown left phosphatidylcholine alone has to go to the supplement. Of the
# candidates this is the one that most clearly weakens the breadth of the specificity claim, and it
# should be read as a statement of the tests rather than as a replacement for the survey.
#
# THE INTERVAL. The shift and its interval are those of the same two-sided Wilcoxon rank-sum test
# the release table reports, recomputed here with conf.int = TRUE; the recomputed p is checked
# against the saved p before anything is drawn.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/cohort_panel_io.R")
source("scripts/reports/cohort_panels_assay_reference.R")
source("scripts/reports/cohort_panels_assay_transcripts.R")
source("scripts/reports/figure3_knockdown_block_common.R")

FKF_CONF <- .95
FKF_SET_WRAP <- c("C16:0 N-acyl sphingolipid" = "**C16:0** N-acyl sphingolipids",
                  "C24+ N-acyl sphingolipid" = "**C24+** N-acyl sphingolipids",
                  "Sphingomyelin" = "**Sphingomyelins**",
                  "Glycerolipid with 16:1 or 18:1" = "**16:1 or 18:1** glycerolipids")

fkf_p <- function(p) sub('^italic\\(p\\) == "(.*)"$', "\\1", msp_p_plotmath(p))

# The location shift of a set against its reference, with the interval of the same rank-sum test
# the release table reports. The recomputed p must match the saved one or the panel is not drawn.
fkf_shifts <- function() {
  members <- fkb_memberships()
  saved <- fkb_tests()
  key <- unique(members[c("sirna", "reported", "test", "set")])
  out <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
    k <- key[i, ]
    d <- members[members$sirna == k$sirna & members$test == k$test, ]
    fit <- stats::wilcox.test(d$t[d$role == "set"], d$t[d$role == "reference"],
                              conf.int = TRUE, conf.level = FKF_CONF)
    row <- saved[saved$sirna == k$sirna & saved$test == k$test, ][1L, ]
    stopifnot("the recomputed rank-sum p is not the one the release table saves" =
                abs(fit$p.value - row$p_ranksum) <
                  1e-6 * max(1, abs(row$p_ranksum)) + 1e-12)
    data.frame(k, shift = unname(fit$estimate), low = fit$conf.int[1L],
               high = fit$conf.int[2L], p_ranksum = row$p_ranksum,
               n_set = row$n_set, n_reference = row$n_reference, stringsAsFactors = FALSE)
  }))
  own <- unique(paste(saved$reported[saved$own], saved$set[saved$own]))
  out$own <- paste(out$reported, out$set) %in% own
  out$prespecified <- paste(out$reported, out$set) %in%
    unique(paste(saved$reported[saved$own & saved$prespecified],
                 saved$set[saved$own & saved$prespecified]))
  out
}

fkf_panel <- function(width_pt = 236, height_pt = 212) {
  arms <- fkb_arms()
  d <- fkf_shifts()
  d$reported <- factor(d$reported, levels = rev(unname(FKB_ARMS)))
  d$set <- factor(d$set, levels = names(FKF_SET_WRAP))
  colour_of <- stats::setNames(arms$colour, as.character(arms$reported))
  d$ink <- ifelse(d$own, colour_of[as.character(d$reported)], "grey55")
  d$label <- ifelse(d$own, sprintf("p = %s%s", fkf_p(d$p_ranksum),
                                   ifelse(d$prespecified, "", "*")), "")

  strips <- stats::setNames(sprintf("%s (n = %d)", FKF_SET_WRAP[levels(d$set)],
    d$n_set[match(levels(d$set), as.character(d$set))]), levels(d$set))
  ## The arm names on the y axis carry the arm's own gonadal colour, as every other panel of the
  ## figure writes them, so no legend box is needed.
  arm_labels <- stats::setNames(sprintf("<span style='color:%s'>*%s*</span>",
    colour_of[levels(d$reported)], levels(d$reported)), levels(d$reported))

  span <- range(c(d$low, d$high))
  stopifnot("a confidence interval would run off the panel" = span[1L] > -16 && span[2L] < 10)

  plot <- ggplot2::ggplot(d, ggplot2::aes(shift, reported)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "22", linewidth = msp_pt_to_linewidth(.3),
                        colour = "grey45") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = low, xmax = high, colour = ink),
                            linewidth = msp_pt_to_linewidth(.6)) +
    ggplot2::geom_point(ggplot2::aes(colour = ink), shape = 16, size = 1.5) +
    ggplot2::geom_text(ggplot2::aes(x = low, label = label, colour = ink), hjust = 1,
      nudge_x = -.6, family = manuscript_panel_font, size = 7, size.unit = "pt",
      show.legend = FALSE) +
    ggplot2::facet_wrap(ggplot2::vars(set), ncol = 1, scales = "free_y",
                        labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_y_discrete(labels = arm_labels) +
    ggplot2::scale_x_continuous(breaks = seq(-15, 5, 5), labels = msp_minus,
                                expand = ggplot2::expansion(mult = c(.30, .08))) +
    ggplot2::labs(x = "**Knockdown** effect on the set, over its reference<br>(location shift in t)",
                  y = NULL) +
    msp_theme(8) + msp_markdown_titles("x") +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggtext::element_markdown(size = 7, hjust = 0,
        margin = ggplot2::margin(0, 0, .6, 0, "mm")),
      axis.text.y = ggtext::element_markdown(size = 7),
      axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(2.2, "mm"))

  cat(sprintf("forest: %d rows over %d sets; widest interval %.1f t\n", nrow(d), nlevels(d$set),
              max(d$high - d$low)))
  cat(sprintf("forest own rows: %s\n", paste(sprintf("%s/%s shift %.2f [%.2f, %.2f], p = %s%s",
    d$reported[d$own], d$set[d$own], d$shift[d$own], d$low[d$own], d$high[d$own],
    fkf_p(d$p_ranksum[d$own]), ifelse(d$prespecified[d$own], "", " (post hoc)")),
    collapse = "; ")))
  list(plot = plot, width = width_pt, height = height_pt, data = d)
}

## ---- run --------------------------------------------------------------------

fkf_run <- function(args = commandArgs(TRUE)) {
  output <- fkb_output(args)
  panel <- fkf_panel()
  fkb_save(panel$plot, output, "fig3dg_forest", panel$width, panel$height)

  ## The block this candidate proposes: the whole knockdown story in two rows, the forest taking
  ## the class survey's argument into the space beside the design schematic.
  source("scripts/reports/enzyme_knockdown_design_schematic.R")
  arms <- fkb_arms()
  four <- arms[arms$reported != "Elovl6", ]
  four$reported <- droplevels(four$reported)
  block_h <- 10 + 220 + 18 + 190
  items <- list(
    list(plot = fkb_design_panel(), letter = "D", x = 0, y = 18, w = 118, h = 212),
    list(plot = fkb_chain_panel(arms), letter = "F", x = 140, y = 10, w = 194, h = 220),
    list(plot = panel$plot, letter = "G", x = 340, y = 10, w = panel$width, h = panel$height),
    list(plot = fkb_efficiency_panel(four), letter = "E", x = 0, y = 10 + 220 + 18,
         w = 231, h = 190))
  fkb_block(items, file.path(output, "fig3dg_forest_block.pdf"), 576, block_h)
  message(sprintf("fig3dg_forest_block  576 x %.0f pt", block_h))
  invisible(panel)
}

if (sys.nframe() == 0L) fkf_run()
