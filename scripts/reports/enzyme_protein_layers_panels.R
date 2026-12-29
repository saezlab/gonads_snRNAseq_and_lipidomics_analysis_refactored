# Figure 3, panels G and H: the lipid-enzyme sex bias carried by PROTEIN, in two independent
# liver proteomes.
#
#   Rscript scripts/reports/enzyme_protein_layers_panels.R                 # to results/figure_panels/
#   Rscript scripts/reports/enzyme_protein_layers_panels.R --output=DIR    # to a scratch directory
#
# WHAT THE PANELS SAY.
#   Fig 3G  The enzyme panel's enrichment among sex-biased features, as an odds ratio with its
#           95% interval, for all three layers (hepatocyte RNA, the TMT proteome P3225, the
#           Astral proteome P4562's wild-type arm) on each of three universes: each arm's own,
#           the 6,008 genes detected in all three, and that universe matched on protein
#           abundance. The protein arms stand away from 1 and the RNA arm does not.
#   Fig 3H  The same panel enzymes gene by gene: the TMT moderated t against the Astral
#           moderated t, both male minus female, over the 209 enzymes both proteomes quantify.
#
# NOTHING HERE FITS A MODEL. Every value is read from the committed source tables written by
# scripts/workflows/53_enzyme_protein_second_proteome.R and asserted against them.
#
# THE GEOMETRY HELPERS ARE SHARED, NOT COPIED. panel_geometry(), place_labels(),
# label_overlaps(), label_layers(), dot_r() and msp_title_line_pt() are sourced from
# scripts/reports/sphingolipid_chain_length_panels.R, which draws Figures 3A, 3B and 3I. One
# copy of the measured-placement rules serves the whole figure, so a gene name in 3H is placed
# and asserted by exactly the machinery that places 3B's.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
suppressPackageStartupMessages(library(ggplot2))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/sphingolipid_chain_length_panels.R")   # the shared placement machinery

EPL_SRC <- paste0("results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/",
                  "source_data")
FEMALE <- unname(GONADAL_COLORS[["Ovaries"]])
MALE   <- unname(GONADAL_COLORS[["Testes"]])

## The four enzymes the knockdown read-outs follow, as Figures 3B and S7A name them. Cers6 and
## Sgms1 are NOT quantified in the TMT proteome, so 3H can only name the two that both
## proteomes measure; the legend says which two are missing and why, rather than letting a
## reader infer that they disagreed.
EPL_FOLLOWED <- c("Cers6", "Elovl1", "Sgms1", "Scd1")

epl_panels <- function(output) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  PT <- 25.4 / 72
  saved <- list()
  save_panel <- function(plot, reference, width_pt, height_pt) {
    manuscript_panel_graphics(plot, file.path(output, reference), width_pt * PT, height_pt * PT)
    saved[[reference]] <<- c(w = width_pt, h = height_pt)
    message(sprintf("%s  %.0f x %.0f pt", reference, width_pt, height_pt))
  }

  ## =====================================================================
  ## G - the enrichment, three layers x three universes
  ## =====================================================================
  g <- utils::read.csv(file.path(EPL_SRC, "Figure3G_enzyme_enrichment_three_layers_source.csv"))
  stopifnot("Figure 3G's source is no longer the nine three-layer enrichment rows" = nrow(g) == 9L,
            "Figure 3G's source has lost a layer or a universe" =
              setequal(g$layer, c("RNA", "Protein (TMT)", "Protein (Astral)")) &&
              setequal(g$universe_label, c("Own universe", "Shared universe", "Abundance-matched")),
            "an odds ratio of Figure 3G has no interval" =
              !anyNA(g$ci_low) && !anyNA(g$ci_high) && all(g$ci_low > 0))
  ## RNA at the top of each block, then the two proteomes, so the eye runs down the layers in
  ## the order the figure argues them. Reversed because a discrete y axis counts upwards.
  LAYERS <- c("RNA", "Protein (TMT)", "Protein (Astral)")
  UNIV <- c("Own universe", "Shared universe", "Abundance-matched")
  g$layer <- factor(g$layer, levels = rev(LAYERS))
  g$universe_label <- factor(g$universe_label, levels = UNIV)
  g <- g[order(g$universe_label, g$layer), ]
  ## The whisker is the Fisher (or Mantel-Haenszel) interval as the workflow computed it; the
  ## axis is logarithmic because an odds ratio is a ratio, so 0.5 and 2 must sit the same
  ## distance either side of 1.
  G_BREAKS <- c(0.5, 1, 2, 4)
  G_LIMITS <- c(min(g$ci_low) / 1.12, max(g$ci_high) * 1.12)
  stopifnot("an interval of Figure 3G runs outside the axis it is drawn on" =
              all(g$ci_low >= G_LIMITS[1L]) && all(g$ci_high <= G_LIMITS[2L]),
            "the Figure 3G axis no longer carries its reference at 1" =
              G_LIMITS[1L] < 1 && G_LIMITS[2L] > 1)
  ## The protein arms are set in the gonadal palette's weight-free greys rather than in red and
  ## blue: red and blue mean a SEX everywhere else in this figure, and nothing in 3G is one sex
  ## or the other. The two proteomes are told apart by marker shape, which is scale-free.
  G_X_TITLE <- "**Enzyme panel** enrichment among<br>sex-biased features (odds ratio)"
  pG <- ggplot2::ggplot(g, ggplot2::aes(or_conditional, layer)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "22", linewidth = msp_pt_to_linewidth(0.3),
                        colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                           width = 0, linewidth = msp_pt_to_linewidth(0.5), colour = "black") +
    ggplot2::geom_point(ggplot2::aes(shape = layer), size = 1.6, fill = "black", colour = "black") +
    ggplot2::scale_shape_manual(values = c("RNA" = 21, "Protein (TMT)" = 16,
                                           "Protein (Astral)" = 17), guide = "none") +
    ggplot2::scale_x_continuous(transform = "log10", breaks = G_BREAKS,
                                labels = c("0.5", "1", "2", "4"),
                                limits = G_LIMITS, expand = ggplot2::expansion(0)) +
    ggplot2::facet_wrap(~universe_label, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = G_X_TITLE, y = NULL) +
    msp_theme(8) + msp_markdown_titles("x") +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7, colour = "black", hjust = 0),
      axis.ticks.y = ggplot2::element_blank(),
      panel.spacing = grid::unit(2.2, "mm"))
  G_W <- 190; G_H <- 250
  ## Three facets, so the single-panel geometry helper does not apply: the width of the
  ## plotting area is taken by plotting_width_pt(), which answers for a faceted plot.
  g_plot_w <- plotting_width_pt(pG, G_W, G_H)
  stopifnot("a line of Figure 3G's x axis title is wider than the plotting area it sits under" =
              all(msp_title_line_pt(G_X_TITLE) <= g_plot_w))
  cat(sprintf("3G: %d rows, odds ratios %.2f-%.2f, axis %.2f-%.2f, plotting area %.1f pt wide\n",
              nrow(g), min(g$or_conditional), max(g$or_conditional), G_LIMITS[1L], G_LIMITS[2L],
              g_plot_w))
  save_panel(pG, "Figure3G", G_W, G_H)

  ## =====================================================================
  ## H - the two proteomes, enzyme by enzyme
  ## =====================================================================
  h <- utils::read.csv(file.path(EPL_SRC, "Figure3H_panel_enzyme_two_proteomes_source.csv"))
  stopifnot("Figure 3H draws fewer than twenty panel enzymes" = nrow(h) >= 20L,
            "a Figure 3H enzyme is listed twice" = !anyDuplicated(h$gene),
            "Figure 3H has lost one of its two moderated t columns" =
              !anyNA(h$tmt_t) && !anyNA(h$astral_t))
  ## Red and blue mean the same thing here as everywhere else in Figure 3: the sex the feature
  ## is biased towards. A gene the two proteomes disagree about has no such sex, so it is grey.
  h$direction <- ifelse(!h$same_direction, "discordant",
                        ifelse(h$tmt_t > 0, "male-biased", "female-biased"))
  h_colours <- c("female-biased" = FEMALE, "male-biased" = MALE, "discordant" = "grey68")
  h <- h[order(h$direction != "discordant"), ]   # the grey discordant genes go down first
  r <- stats::cor.test(h$tmt_t, h$astral_t, method = "pearson")
  concord <- sum(h$same_direction)
  ## The workflow's own verdict must still be the one the panel draws.
  stopifnot("Figure 3H no longer draws the positive agreement the workflow reports" =
              r$estimate > 0 && r$p.value < 0.05)
  cat(sprintf("3H: %d enzymes, Pearson r %+.4f (p = %.3g), %d of %d share sign\n",
              nrow(h), r$estimate, r$p.value, concord, nrow(h)))
  subtitle_H <- sprintf("Pearson r = %s, %s",
    sub("-", "\u2212", sprintf("%.2f", r$estimate), fixed = TRUE),
    msp_p_markdown(r$p.value, bare_mantissa = TRUE))
  H_POINT <- 1.3
  H_X_TITLE <- "**TMT proteome** sex bias<br>(t-statistic, male \u2212 female)"
  H_Y_TITLE <- "**Astral proteome** sex bias<br>(t-statistic, male \u2212 female)"
  pH_base <- ggplot2::ggplot(h, ggplot2::aes(tmt_t, astral_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .24, colour = "grey68") +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = H_POINT) +
    ## The fit is drawn AFTER the points, so the reference line stands above the data as it
    ## does everywhere else in this paper, and it is fitted on every point drawn.
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40",
                         linewidth = .35) +
    ggplot2::scale_colour_manual(values = h_colours, breaks = names(h_colours), guide = "none") +
    ggplot2::scale_x_continuous(n.breaks = 5, expand = ggplot2::expansion(mult = .17),
                                labels = msp_minus) +
    ggplot2::scale_y_continuous(n.breaks = 5, expand = ggplot2::expansion(mult = .17),
                                labels = msp_minus) +
    ggplot2::labs(x = H_X_TITLE, y = H_Y_TITLE, subtitle = subtitle_H) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ggplot2::theme(plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5))

  H_W <- 190; H_H <- 250
  H_LEADER <- 3
  H_DOT_R <- dot_r(H_POINT)
  geo_H <- panel_geometry(pH_base, H_W, H_H)
  stopifnot("a line of Figure 3H's x axis title is wider than the plotting area it sits under" =
              all(msp_title_line_pt(H_X_TITLE) <= geo_H$w),
            "a line of Figure 3H's y axis title is longer than the plotting area it stands beside" =
              all(msp_title_line_pt(H_Y_TITLE) <= geo_H$h))
  ## The genes of interest that BOTH proteomes quantify, named with unconditional leaders, as
  ## Figure 3B names its four. Cers6 and Sgms1 are absent from the TMT proteome and so cannot
  ## appear; the legend states that rather than leaving it to be inferred.
  named <- h[h$gene %in% EPL_FOLLOWED, ]
  stopifnot("neither gene of interest is quantified in both proteomes, so Figure 3H can name nothing" =
              nrow(named) >= 1L,
            "a gene has appeared in Figure 3H that Figure 3B does not follow" =
              all(named$gene %in% EPL_FOLLOWED))
  h_obs <- data.frame(x = h$tmt_t, y = h$astral_t, r = H_DOT_R)
  fit <- stats::lm(astral_t ~ tmt_t, data = h)
  h_line <- data.frame(tmt_t = seq(min(h$tmt_t), max(h$tmt_t), length.out = 200))
  h_line <- data.frame(x = h_line$tmt_t, y = unname(stats::predict(fit, h_line)), r = 0.8)
  h_named <- named
  h_named$x <- h_named$tmt_t; h_named$y <- h_named$astral_t; h_named$label <- h_named$gene
  h_named$face <- "bold.italic"
  h_named$own_r <- H_DOT_R
  h_named <- place_labels(geo_H, h_named, hard = h_obs, soft = h_line, min_leader = H_LEADER)
  stopifnot("a name in Figure 3H sits on a marker or another name" =
              all(label_overlaps(geo_H, h_named, h_obs) == 0L),
            "a name in Figure 3H carries no leader line" = all(h_named$leader))
  pH <- Reduce(`+`, label_layers(geo_H, h_named), pH_base)
  check_geometry(pH, geo_H, H_W, H_H, "placing Figure 3H's names moved its panel")
  cat(sprintf("3H names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt", h_named$label,
    h_named$cx - h_named$px, h_named$cy - h_named$py), collapse = "; ")))
  save_panel(pH, "Figure3H", H_W, H_H)

  invisible(saved)
}

epl_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: enzyme_protein_layers_panels.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  epl_panels(output)
}

if (sys.nframe() == 0L) epl_run()
