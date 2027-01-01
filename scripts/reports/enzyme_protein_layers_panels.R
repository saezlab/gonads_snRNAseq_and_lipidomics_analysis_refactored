# old Figure 2G and old Figure 3C: the lipid-enzyme sex bias carried by PROTEIN, in two independent
# liver proteomes.
#
#   Rscript scripts/reports/enzyme_protein_layers_panels.R                 # to results/figure_panels/
#   Rscript scripts/reports/enzyme_protein_layers_panels.R --output=DIR    # to a scratch directory
#
# WHAT THE PANELS SAY.
#   old Fig 2G  The enzyme panel's enrichment among sex-biased features, as an odds ratio with its
#           95% interval, for all three layers (hepatocyte RNA, the TMT proteome P3225, the
#           Astral proteome P4562's wild-type arm) on each of three universes: each arm's own,
#           the 6,008 genes detected in all three, and that universe matched on protein
#           abundance. The protein arms stand away from 1 and the RNA arm does not.
#   old Fig 3C  Left the figure and is kept in results/figure_panels/orphaned_panels/. The same panel enzymes gene by gene: the TMT moderated t against the Astral
#           moderated t, both male minus female, over the 209 enzymes both proteomes quantify.
#
# NOTHING HERE FITS A MODEL. Every value is read from the committed source tables written by
# scripts/workflows/53_enzyme_protein_second_proteome.R and asserted against them.
#
# THE GEOMETRY HELPERS ARE SHARED, NOT COPIED. panel_geometry(), place_labels(),
# label_overlaps(), label_layers(), dot_r() and msp_title_line_pt() are sourced from
# scripts/reports/sphingolipid_chain_length_panels.R, which draws Figures 1K and old 2E. One
# copy of the measured-placement rules serves the whole figure, so a gene name in old 3C is placed
# and asserted by exactly the machinery that places old 2E's.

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

## The four enzymes the knockdown read-outs follow, as Figures old 2E and S7A name them. Cers6 and
## Sgms1 are NOT quantified in the TMT proteome, so old 3C can only name the two that both
## proteomes measure; the legend says which two are missing and why, rather than letting a
## reader infer that they disagreed.
EPL_FOLLOWED <- c("Cers6", "Elovl1", "Sgms1", "Scd1")

epl_panels <- function(output, orphaned) {
  for (d in c(output, orphaned)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  PT <- 25.4 / 72
  saved <- list()
  save_panel <- function(plot, reference, width_pt, height_pt) {
    folder <- if (startsWith(reference, "old_")) orphaned else output
    manuscript_panel_graphics(plot, file.path(folder, reference), width_pt * PT, height_pt * PT)
    saved[[reference]] <<- c(w = width_pt, h = height_pt)
    message(sprintf("%s  %.0f x %.0f pt", reference, width_pt, height_pt))
  }

  ## =====================================================================
  ## B - the enrichment, three layers x three universes
  ## =====================================================================
  g <- utils::read.csv(file.path(EPL_SRC, "old_Figure2G_enzyme_enrichment_three_layers_source.csv"))
  stopifnot("old Figure 2G's source is no longer the nine three-layer enrichment rows" = nrow(g) == 9L,
            "old Figure 2G's source has lost a layer or a universe" =
              setequal(g$layer, c("RNA", "Protein (TMT)", "Protein (Astral)")) &&
              setequal(g$universe_label, c("Own universe", "Shared universe", "Abundance-matched")),
            "an odds ratio of old Figure 2G has no interval" =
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
  B_BREAKS <- c(0.5, 1, 2, 4)
  B_LIMITS <- c(min(g$ci_low) / 1.12, max(g$ci_high) * 1.12)
  stopifnot("an interval of old Figure 2G runs outside the axis it is drawn on" =
              all(g$ci_low >= B_LIMITS[1L]) && all(g$ci_high <= B_LIMITS[2L]),
            "the old Figure 2G axis no longer carries its reference at 1" =
              B_LIMITS[1L] < 1 && B_LIMITS[2L] > 1)
  ## The protein arms are set in the gonadal palette's weight-free greys rather than in red and
  ## blue: red and blue mean a SEX everywhere else in this figure, and nothing in old 2G is one sex
  ## or the other. The two proteomes are told apart by marker shape, which is scale-free.
  B_X_TITLE <- "**Sex-bias** enrichment<br>(odds ratio)"
  pB <- ggplot2::ggplot(g, ggplot2::aes(or_conditional, layer)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "22", linewidth = msp_pt_to_linewidth(0.3),
                        colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                           width = 0, linewidth = msp_pt_to_linewidth(0.5), colour = "black") +
    ggplot2::geom_point(ggplot2::aes(shape = layer), size = 1.6, fill = "black", colour = "black") +
    ggplot2::scale_shape_manual(values = c("RNA" = 21, "Protein (TMT)" = 16,
                                           "Protein (Astral)" = 17), guide = "none") +
    ggplot2::scale_x_continuous(transform = "log10", breaks = B_BREAKS,
                                labels = c("0.5", "1", "2", "4"),
                                limits = B_LIMITS, expand = ggplot2::expansion(0)) +
    ggplot2::facet_wrap(~universe_label, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = B_X_TITLE, y = NULL) +
    msp_theme(8) + msp_markdown_titles("x") +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7, colour = "black", hjust = 0),
      axis.ticks.y = ggplot2::element_blank(),
      panel.spacing = grid::unit(2.2, "mm"))
  B_W <- 136; B_H <- 196
  ## Three facets, so the single-panel geometry helper does not apply: the width of the
  ## plotting area is taken by plotting_width_pt(), which answers for a faceted plot.
  g_plot_w <- plotting_width_pt(pB, B_W, B_H)
  stopifnot("a line of old Figure 2G's x axis title is wider than the plotting area it sits under" =
              all(msp_title_line_pt(B_X_TITLE) <= g_plot_w))
  cat(sprintf("old 2G: %d rows, odds ratios %.2f-%.2f, axis %.2f-%.2f, plotting area %.1f pt wide\n",
              nrow(g), min(g$or_conditional), max(g$or_conditional), B_LIMITS[1L], B_LIMITS[2L],
              g_plot_w))
  ## Parked on 1 January 2027, when Figure 2 was rebuilt: the enrichment ignores direction, and the two
  ## directions cancel in the class means the new Figure 2F draws. save_panel() sends an old_ reference
  ## to the orphaned-panel folder.
  save_panel(pB, "old_Figure2G", B_W, B_H)

  ## =====================================================================
  ## C - the two proteomes, enzyme by enzyme
  ## =====================================================================
  h <- utils::read.csv(file.path(EPL_SRC, "old_Figure3C_panel_enzyme_two_proteomes_source.csv"))
  stopifnot("old Figure 3C draws fewer than twenty panel enzymes" = nrow(h) >= 20L,
            "a old Figure 3C enzyme is listed twice" = !anyDuplicated(h$gene),
            "old Figure 3C has lost one of its two moderated t columns" =
              !anyNA(h$tmt_t) && !anyNA(h$astral_t))
  ## Red and blue mean the same thing here as everywhere else in Figure 2: the sex the feature
  ## is biased towards. A gene the two proteomes disagree about has no such sex, so it is grey.
  h$direction <- ifelse(!h$same_direction, "discordant",
                        ifelse(h$tmt_t > 0, "male-biased", "female-biased"))
  h_colours <- c("female-biased" = FEMALE, "male-biased" = MALE, "discordant" = "grey68")
  h <- h[order(h$direction != "discordant"), ]   # the grey discordant genes go down first
  r <- stats::cor.test(h$tmt_t, h$astral_t, method = "pearson")
  concord <- sum(h$same_direction)
  ## The workflow's own verdict must still be the one the panel draws.
  stopifnot("old Figure 3C no longer draws the positive agreement the workflow reports" =
              r$estimate > 0 && r$p.value < 0.05)
  cat(sprintf("old 3C: %d enzymes, Pearson r %+.4f (p = %.3g), %d of %d share sign\n",
              nrow(h), r$estimate, r$p.value, concord, nrow(h)))
  ## James, 30 December 2026: the correlation keeps its r; the p value and the grey zero lines go.
  subtitle_C <- sprintf("Pearson r = %s",
    sub("-", "\u2212", sprintf("%.2f", r$estimate), fixed = TRUE))
  C_POINT <- 1.3
  ## The axes stop at +/-C_LIM, so that the packed middle of the cloud can be read (James, 29 December
  ## 2026: "cropped x and y axes to better show off the packed cloud in the middle"). An enzyme beyond
  ## a limit is drawn on it, as old Figure 3G draws a species beyond its own; r and the line are fitted on
  ## the values themselves.
  C_LIM <- 10
  h$x <- pmax(pmin(h$tmt_t, C_LIM), -C_LIM)
  h$y <- pmax(pmin(h$astral_t, C_LIM), -C_LIM)
  held <- sum(abs(h$tmt_t) > C_LIM | abs(h$astral_t) > C_LIM)
  stopifnot("too many enzymes of old Figure 3C are held at its axis limit" = held / nrow(h) < .05)
  cat(sprintf("old 3C: %d of %d enzymes lie beyond +/-%g t and are drawn on the limit\n", held, nrow(h), C_LIM))
  fit <- stats::lm(astral_t ~ tmt_t, data = h)
  h_line <- data.frame(tmt_t = seq(-C_LIM, C_LIM, length.out = 400))
  h_line$astral_t <- unname(stats::predict(fit, h_line))
  h_line <- h_line[abs(h_line$astral_t) <= C_LIM, ]
  C_X_TITLE <- "**TMT proteome** sex bias<br>(t-statistic, \u2642 \u2212 \u2640)"
  C_Y_TITLE <- "**Astral proteome** sex bias<br>(t-statistic, \u2642 \u2212 \u2640)"
  ## The symbols are set as in Figure 3K's axis titles: 9.5 pt, in the colour of the sex.
  symbols <- function(title) sub("\u2640", sprintf("<b style='color:%s;font-size:9.5pt'>\u2640</b>", FEMALE),
    sub("\u2642", sprintf("<b style='color:%s;font-size:9.5pt'>\u2642</b>", MALE), title))
  pC_base <- ggplot2::ggplot(h, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = direction), size = C_POINT) +
    ## The fit is drawn AFTER the points, so the reference line stands above the data as it
    ## does everywhere else in this paper, and it is fitted on every point drawn.
    ggplot2::geom_line(data = h_line, ggplot2::aes(tmt_t, astral_t), colour = "grey40",
                       linewidth = .35) +
    ggplot2::scale_colour_manual(values = h_colours, breaks = names(h_colours), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(-C_LIM, C_LIM, 5), limits = c(-C_LIM, C_LIM),
                                expand = ggplot2::expansion(mult = .04), labels = msp_minus) +
    ggplot2::scale_y_continuous(breaks = seq(-C_LIM, C_LIM, 5), limits = c(-C_LIM, C_LIM),
                                expand = ggplot2::expansion(mult = .04), labels = msp_minus) +
    ggplot2::labs(x = symbols(C_X_TITLE), y = symbols(C_Y_TITLE), subtitle = subtitle_C) +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ggplot2::theme(plot.subtitle = ggtext::element_markdown(size = 7, hjust = .5))

  C_W <- 166; C_H <- 212
  C_LEADER <- 3
  C_DOT_R <- dot_r(C_POINT)
  geo_C <- panel_geometry(pC_base, C_W, C_H)
  stopifnot("a line of old Figure 3C's x axis title is wider than the plotting area it sits under" =
              all(msp_title_line_pt(C_X_TITLE) <= geo_C$w),
            "a line of old Figure 3C's y axis title is longer than the plotting area it stands beside" =
              all(msp_title_line_pt(C_Y_TITLE) <= geo_C$h))
  ## The genes of interest that BOTH proteomes quantify, named with unconditional leaders, as
  ## old Figure 2E names its four. Cers6 and Sgms1 are absent from the TMT proteome and so cannot
  ## appear; the legend states that rather than leaving it to be inferred.
  named <- h[h$gene %in% EPL_FOLLOWED, ]
  stopifnot("neither gene of interest is quantified in both proteomes, so old Figure 3C can name nothing" =
              nrow(named) >= 1L,
            "a gene has appeared in old Figure 3C that old Figure 2E does not follow" =
              all(named$gene %in% EPL_FOLLOWED))
  h_obs <- data.frame(x = h$x, y = h$y, r = C_DOT_R)
  h_soft <- data.frame(x = h_line$tmt_t, y = h_line$astral_t, r = 0.8)
  h_named <- named
  h_named$label <- h_named$gene
  h_named$face <- "bold.italic"
  h_named$own_r <- C_DOT_R
  h_named <- place_labels(geo_C, h_named, hard = h_obs, soft = h_soft, min_leader = C_LEADER)
  stopifnot("a name in old Figure 3C sits on a marker or another name" =
              all(label_overlaps(geo_C, h_named, h_obs) == 0L),
            "a name in old Figure 3C carries no leader line" = all(h_named$leader))
  pC <- Reduce(`+`, label_layers(geo_C, h_named), pC_base)
  check_geometry(pC, geo_C, C_W, C_H, "placing old Figure 3C's names moved its panel")
  cat(sprintf("old 3C names: %s\n", paste(sprintf("%s %+.1f,%+.1f pt", h_named$label,
    h_named$cx - h_named$px, h_named$cy - h_named$py), collapse = "; ")))
  save_panel(pC, "old_Figure3C", C_W, C_H)

  invisible(saved)
}

epl_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: enzyme_protein_layers_panels.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure2"
  epl_panels(output, if (length(args)) output else "results/figure_panels/orphaned_panels")
}

if (sys.nframe() == 0L) epl_run()
