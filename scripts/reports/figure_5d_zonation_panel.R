# Figure 5D's plot: Aox3 zonation in each Xenium core, beside the two images of the same assay.
#
#   Rscript scripts/reports/figure_5d_zonation_panel.R                 # to results/figure_panels/Figure5/
#   Rscript scripts/reports/figure_5d_zonation_panel.R --output=DIR    # to a scratch directory
#
# The images are the two cores of Figure5D.pdf, drawn by scripts/core/xenium/xenium_image_panels.py; this is the plot
# under them, and the two pages share the letter E.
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
# The page the plot occupies under the images, in points, and the span of its x axis on it. The images' page has the
# same left edge and width, and the pair of images the same span (fig5d() in xenium_image_panels.py).
FIG5D_PLOT_PAGE_PT <- c(width = 180.0, height = 82.0)
FIG5D_AXIS_PT <- c(28, 150)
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
  # Horizontal, one row per zone of each sex and one line per core, because the images above take the height.
  d$y <- c(4, 3, 1.8, .8)[match(paste(d$sex, d$zone), c("Ovaries PC", "Ovaries PP", "Testes PC", "Testes PP"))]
  span <- range(d$mean_log_normalised)
  limits <- c(floor(span[1L] * 2) / 2, ceiling(span[2L] * 2) / 2)
  # The test stands above the male rows, right of the female ones.
  stopifnot("Figure 5D's female points reach the printed test" = max(d$mean_log_normalised[d$sex == "Ovaries"]) < 2.45)
  # The symbols of the two images above, in msp_sex_symbol()'s strokes, beside the middle of each pair of rows.
  y_limits <- c(.3, 4.5)
  sex_at <- function(y, up_mm) grid::unit((y - y_limits[1L]) / diff(y_limits), "npc") + grid::unit(up_mm * .72, "mm")
  symbols <- list(
    msp_sex_symbol("female", grid::unit(-19, "bigpts"), sex_at(3.5, .95), colours[["Ovaries"]], size = .72),
    msp_sex_symbol("male", grid::unit(-19, "bigpts") - grid::unit(.5 * .72, "mm"), sex_at(1.3, -.5), colours[["Testes"]],
      size = .72))
  # The row names are drawn rather than set as axis text, so that the axis spans FIG5D_AXIS_PT exactly.
  row_names <- lapply(1:4, function(i) ggplot2::annotation_custom(grid::textGrob(c("PC", "PP", "PC", "PP")[i],
    grid::unit(-4, "bigpts"), sex_at(c(4, 3, 1.8, .8)[i], 0), hjust = 1,
    gp = grid::gpar(fontsize = 7, fontfamily = manuscript_panel_font))))
  # The EXACT p is the one drawn. With five cores a sex the t test reads 4.5e-11, which no ten-point design can
  # support; the permutation over the 252 relabellings is what the cores show, and 0.0079 is its floor of 2/252.
  test <- data.frame(x = 3, y = c(3.85, 3.2),
    label = c("Sex \u00d7 zone", msp_p_markdown(stats$exact_p)))
  plot <- ggplot2::ggplot(d, ggplot2::aes(mean_log_normalised, y, colour = sex, group = core)) +
    ggplot2::geom_line(linewidth = msp_pt_to_linewidth(.3), alpha = .55, orientation = "y") +
    ggplot2::geom_point(size = 1.1) +
    ggtext::geom_richtext(data = test, ggplot2::aes(x, y, label = label), inherit.aes = FALSE, fill = NA,
      label.colour = NA, label.padding = grid::unit(rep(0, 4L), "pt"), size = 7 / ggplot2::.pt,
      family = manuscript_panel_font) +
    symbols + row_names +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_y_continuous(breaks = NULL) +
    ggplot2::scale_x_continuous(breaks = seq(limits[1L], limits[2L], by = .5), labels = msp_minus) +
    ggplot2::coord_cartesian(xlim = limits, ylim = y_limits, expand = FALSE, clip = "off") +
    ggplot2::labs(x = "***Aox3*** (log-normalised)", y = NULL) +
    msp_theme() + msp_markdown_titles("x") +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(4, 180 - FIG5D_AXIS_PT[2L], 1, FIG5D_AXIS_PT[1L], "pt"))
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
