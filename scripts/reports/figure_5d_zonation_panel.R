# Figure 5D's plot: Aox3 zonation in each Xenium core, beside the two images of the same assay.
#
#   Rscript scripts/reports/figure_5d_zonation_panel.R                 # to results/figure_panels/Figure5/
#   Rscript scripts/reports/figure_5d_zonation_panel.R --output=DIR    # to a scratch directory
#
# James, 29 December 2026: "replace the Cyp2c38 Xenium image with a panel on Aox3 sex inversion...
# Xenium images (cropped more than current ones) & a plot of some kind". The images are the two tiles of
# Figure5D.pdf, drawn by scripts/core/xenium/xenium_image_panels.py; this is the plot beside them, and the
# two pages share the letter D.
#
# WHAT IT PLOTS, AND WHY THE CORES ARE THE REPLICATES. The published Xenium statistic is a within-sex
# Wilcoxon over cells (Portal vs Central: -1.729 in females, +0.651 in males, both adjusted p about 0), and
# a panel that printed those two numbers would show no spread at all. The microarray has ten cores, five a
# sex, so each core gives one pericentral and one periportal mean: ten paired observations, which is what
# this plot draws. scripts/core/xenium/aox3_panel_sources.py writes them, building the cells with Workflow
# 10's own code and asserting that the within-sex Wilcoxon logFC it recomputes is still the published pair.
#
# THE CLAIM IS AN INVERSION, NOT A SEX BIAS. Aox3 is higher in males in every zone; what inverts is its
# ZONATION. Portal minus Central is negative in all five female cores (-1.03 to -0.92) and positive in all
# five male cores (+0.36 to +0.49), with no overlap, so the sex x zone test below is on that difference.
# Of 20,123 genes in Table S10 only four are zonated |t| > 4 in both sexes with opposite signs, and Aox3's
# interaction statistic, 18.52, is more than twice the next gene's. Aox1 would be the negative control
# (pericentral in both sexes) but is not on the 100-gene Xenium panel, so it appears on the supplementary
# cross-cohort panel instead, not here.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

FIG5D_PLOT_SOURCE <- file.path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium",
  "aox3_zonation_by_core.csv")
# The page the plot occupies beside the images, in points. Figure 5D's region runs from the letter at
# 233.579 to the 399.57 pt where the Cyp2c38 images used to stop, and the images take its left 84 pt.
FIG5D_PLOT_PAGE_PT <- c(width = 81.5, height = 155.0)
FIG5D_ZONE_LABELS <- c(Central = "PC", Portal = "PP")

fig5d_zonation_values <- function(path = FIG5D_PLOT_SOURCE) {
  d <- utils::read.csv(path)
  msp_require(d, c("gene", "sex", "core", "zone", "cells", "mean_log_normalised", "portal_minus_central"))
  stopifnot(
    "Figure 5D's source is not ten cores in two zones" = nrow(d) == 20L && length(unique(d$core)) == 10L,
    "Figure 5D's source is not five cores a sex" =
      all(table(unique(d[, c("core", "sex")])$sex) == 5L),
    "Figure 5D's source is not Aox3" = all(d$gene == "Aox3"),
    "Figure 5D's zones are not Central and Portal" = setequal(d$zone, names(FIG5D_ZONE_LABELS)))
  d$sex <- factor(ifelse(d$sex == "female", "Ovaries", "Testes"), levels = c("Ovaries", "Testes"))
  d$zone <- factor(FIG5D_ZONE_LABELS[d$zone], levels = unname(FIG5D_ZONE_LABELS))
  d
}

# The sex x zone test: the two sexes' within-core zonation compared, which is the inversion itself.
fig5d_zonation_stats <- function(d) {
  per_core <- unique(d[, c("sex", "core", "portal_minus_central")])
  female <- per_core$portal_minus_central[per_core$sex == "Ovaries"]
  male <- per_core$portal_minus_central[per_core$sex == "Testes"]
  stopifnot("Figure 5D: Portal minus Central does not separate the sexes" = max(female) < 0 && min(male) > 0)
  test <- stats::t.test(female, male, var.equal = TRUE)
  data.frame(female_mean = mean(female), male_mean = mean(male),
    difference = mean(female) - mean(male), t = unname(test$statistic), p = test$p.value,
    exact_p = mean(vapply(utils::combn(10L, 5L, simplify = FALSE), function(i) {
      x <- c(female, male)
      abs(mean(x[i]) - mean(x[-i])) >= abs(mean(female) - mean(male)) - 1e-12
    }, logical(1L))))
}

fig5d_zonation_panel <- function(path = FIG5D_PLOT_SOURCE) {
  d <- fig5d_zonation_values(path)
  stats <- fig5d_zonation_stats(d)
  colours <- get_color_palette("gonadal")[c("Ovaries", "Testes")]
  span <- range(d$mean_log_normalised)
  limits <- c(floor(span[1L] * 2) / 2, ceiling(span[2L] * 2) / 2)
  head_room <- diff(limits) * .46                 # the test and the two sex words stand over the data
  stopifnot("Figure 5D's y axis does not hold every core" =
    limits[1L] <= span[1L] && span[2L] <= limits[2L])
  # The two sex words stand one above the other in the middle, which is the only way they fit side by side
  # on a panel 81.5 pt wide: at the two tick positions they ran into each other, and at the ends of the
  # axis they still did, because "Female" alone is more than half the plotting width.
  key <- data.frame(sex = factor(c("Ovaries", "Testes"), levels = levels(d$sex)),
    label = c("Female", "Male"), x = c(1.5, 1.5), y = limits[2L] + head_room * c(.28, .045))
  # The EXACT p is the one drawn. With five cores a sex the t test reads 4.5e-11, which no ten-point
  # design can support; the permutation over the 252 relabellings is what the cores actually show, and
  # 0.0079 is near its floor of 1/252. The cell-level Wilcoxon (adjusted p about 0) is in the legend.
  # One data unit is about 37 pt on this page, so 0.105 of the axis range is the ~9 pt of leading that
  # 7 pt lines need; vjust alone put the test and its heading 4.9 pt apart, which touched.
  line_gap <- diff(limits) * .125
  test <- data.frame(x = 1.5, y = limits[2L] + head_room * .50,
    label = sprintf('italic(p) == "%s"', formatC(stats$exact_p, digits = 2, format = "g")))
  text <- function(...) ggplot2::geom_text(..., inherit.aes = FALSE, size = 7, size.unit = "pt",
    family = manuscript_panel_font)
  plot <- ggplot2::ggplot(d, ggplot2::aes(zone, mean_log_normalised, colour = sex, group = core)) +
    ggplot2::geom_line(linewidth = msp_pt_to_linewidth(.3), alpha = .55) +
    ggplot2::geom_point(size = 1.1) +
    text(data = test, ggplot2::aes(x, y, label = label), parse = TRUE, vjust = 0) +
    text(data = test, ggplot2::aes(x, y + line_gap, label = "Sex \u00d7 zone"), vjust = 0) +
    text(data = key, ggplot2::aes(x, y, label = label), colour = unname(colours[as.character(key$sex)]),
      fontface = "bold", vjust = 0) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_y_continuous(breaks = seq(limits[1L], limits[2L], by = .5), labels = msp_minus) +
    ggplot2::coord_cartesian(ylim = c(limits[1L], limits[2L] + head_room), clip = "off") +
    ggplot2::labs(x = NULL, y = "***Aox3***<br>(log-normalised)") +
    msp_theme() + msp_markdown_titles("y") +
    ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
  list(plot = plot, data = list(zonation_by_core = d, zonation_stats = stats),
    width = FIG5D_PLOT_PAGE_PT[["width"]] / 72 * 25.4, height = FIG5D_PLOT_PAGE_PT[["height"]] / 72 * 25.4,
    bg = "transparent", stats = stats)
}

fig5d_plot_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_5d_zonation_panel.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure5"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- fig5d_zonation_panel()
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure5D_plot"), panel$width, panel$height, panel$bg)
  s <- panel$stats
  message(sprintf("Figure5D_plot  %g x %g pt; Portal - Central %.3f female, %.3f male; sex x zone t = %.2f, p = %.3g (exact %.3g)",
    FIG5D_PLOT_PAGE_PT[["width"]], FIG5D_PLOT_PAGE_PT[["height"]], s$female_mean, s$male_mean, s$t, s$p, s$exact_p))
  invisible(panel)
}

if (sys.nframe() == 0L) fig5d_plot_run()
