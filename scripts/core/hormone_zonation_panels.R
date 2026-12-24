# Figures 5G, 5H and 5I and Figure S8E: gonadectomy, hormone replacement,
# sex-biased liver zonation and the gonadal sex-biased regulatory programme.
# Called by scripts/workflows/33_gdx_hormone_zonation.R; see
# docs/workflow_plans/33_gdx_hormone_zonation.md.
#
# These are main-figure panels. Figure 5 ends at 5F and is the only main figure
# with free space (James, 17 December 2026), and all three speak to Figure 5's
# own claim.
#
# The bottom row was two panels until 24 December 2026, when James asked for it
# to be rebuilt: "i really dont like the bottom row ... ideally adding a third
# panel ... in general it should be about GDX and GDX+GR. We should start simple
# with the zonation equivalent of 1C and 2D." Figures 1C and 2D are both titled
# "FCG versus male gonadectomy": one point per feature, the FCG gonadal sex
# effect on x and the MALE GONADECTOMY effect on y, with the correlation printed
# in the empty corner. The row now reads the same way twice over and then
# summarises, left to right:
#
#   5G  the zonation equivalent of 1C and 2D: the 173 sex-polarised zonation
#       genes of 5A-B, their FCG sex x zone interaction on x and their zonation
#       in gonadectomised versus sham MALES on y. Removing the testes reverses
#       the axis, so the cloud falls from upper left to lower right and the
#       correlation is negative, exactly as it is in 1C and 2D.
#   5H  the same genes and the same x axis, with testosterone replacement on y
#       (GDX + T versus GDX). Unchanged since 21 December 2026.
#   5I  the summary: one arm per contrast, grouped by the sex of the animals,
#       each arm's Spearman correlation with the sham zonation sex axis, a dot
#       per mouse (hz_replicates in Workflow 33) and the group rho as the bar
#       the text cites. This was 5G until 24 December 2026; it keeps its form
#       and its quarter turn of that morning and is only moved and widened, from
#       122 to 190 pt, so the three panels fill the width of the artboard and the
#       four arms stop crowding each other.
#
# 5G and 5H keep the four-class palette of 5A-B and D (ovaries red, testes blue;
# darker pericentral, lighter periportal).
#
# The two scatters come from DIFFERENT fits, and that is deliberate: since
# 705b1d5 a sham-versus-gonadectomy contrast is fitted on all 22 vehicle mice
# (rule B) while a hormone-replacement contrast keeps the 38-mouse cohort
# (rule A). 5G is therefore the vehicle fit's 153 testable genes and 5H the
# hormone fit's 160. Neither scatter is scored against the other, and neither is
# scored against a sex axis that is not its own fit's, so no statistic crosses
# the two models; the figure legend carries the two cohorts.

HZ_SEX_COLS <- c(male = "#4173d8", female = "#e54141")  # GONADAL_COLORS
HZ_CLASS_COLS <- c(
  "Ovaries pericentral" = "#bf2e2e", "Ovaries periportal" = "#ff6969",
  "Testes pericentral" = "#205cbc", "Testes periportal" = "#7ba7ff")
# The arms of 5I. They read "GDX vs sham" and "GDX + T vs GDX" until 24 December 2026: turned a
# quarter turn those two had to be set vertically, and they then took more than half the panel's
# height, which is most of why the row looked crowded. They are now the arm itself, in the words
# 5G and 5H use for their own y axes, so the three panels of the row name the same two contrasts
# the same way and the labels fit on one horizontal line. The comparison each is against is the
# figure legend's to carry: GDX against sham, GDX + T against GDX.
HZ_LABELS <- c(zon_m_gdx = "GDX", zon_m_testo = "GDX + T",
  zon_f_gdx = "GDX", zon_f_testo = "GDX + T")
# 5G's page, in points, because that is the unit the artwork places it in. It was 62 x 40 mm
# (175 x 113 pt) for the four rows left after the E2 rows went (21 Dec), and FCGL_Fig5.ai placed it
# at 107.88%, the largest departure from 100% left in the paper (24 December 2026). The artboard
# holds it in a 188.797 x 121.909 pt frame, so the 7 pt row labels printed at 7.55 pt and the 8 pt
# axis title at 8.63 pt - inside MSP_TEXT_PT's 7-9 pt band, but visibly larger than 5E, 5F and 5H
# around it, which link at 100%. It is now drawn at the size it is placed, so a 100%
# link prints the sizes the clamp promises; James must set this link to 100%, and until he does it
# will place 8% large. msp_page_mm() turns these into the millimetres the device takes.
# 5G turned a quarter turn (James, 24 December 2026). The old page was 189 x 122 pt; the rotated panel
# is 122 pt wide and takes 5H's own 155 pt height, so the two sit at the same height side by side.
# That panel is now 5I, and it is widened to 190 pt. The three pages below are what the bottom row of
# FCGL_Fig5.ai has room for: the art of Figure 5 runs from x = 14.41 pt to x = 598.92 pt on the
# artboard, 584.51 pt, measured from the placement matrices in the file's AIPrivateData stream on
# 24 December 2026. 155 + 155 + 190 = 500 pt of panel leaves two gutters of 42.25 pt, which is the
# row filled edge to edge at the gutter the rest of the figure uses.
# The two scatters are drawn on the 55 x 55 mm page 5H has had since 21 December 2026; the PDF device
# cuts that to a whole 155 x 155 pt, which is how FCGL_Fig5.ai places it. Given in millimetres rather
# than through msp_page_mm(155) so that 5H re-renders pixel-identically.
HZ_SCATTER_MM <- 55
HZ_PAGE_SCATTER_PT <- c(width = 155, height = 155)
HZ_PAGE_SUMMARY_PT <- c(width = 190, height = 155)
HZ_ROW_SPAN_PT <- c(left = 14.41, right = 598.92)
stopifnot("The bottom row of Figure 5 is wider than the artboard's art" =
  2 * HZ_PAGE_SCATTER_PT[["width"]] + HZ_PAGE_SUMMARY_PT[["width"]] <=
    HZ_ROW_SPAN_PT[["right"]] - HZ_ROW_SPAN_PT[["left"]])
HZ_CLAMP <- 15  # t values are drawn at +/- 15, as in 5A and 5F
# Type of 5G and 5H (James, 24 December 2026: "the text is too small"). Both panels used to draw
# their in-panel text, row labels and tick labels at 7 pt and their axis titles at 8 pt, the sizes
# msp_type_rules() clamps them to; with both links set to 100% that is what reaches the reader, and
# 5G read smaller than it had when FCGL_Fig5.ai placed it at 107.88% (7.55 / 8.63 pt). These two
# constants raise the whole of both panels one step inside MSP_TEXT_PT's 7-9 pt band, to sizes the
# paper already uses elsewhere (8 pt appears 58 times and 9 pt 17 times across the six figures).
# Set them back to c(7, 8) to put the panels back where they were; nothing else has to change.
HZ_TYPE_PT <- 8    # row labels, tick labels, in-panel labels
HZ_TITLE_PT <- 9   # axis titles and the sex headings of 5G
# S8E names the group contrasts, which drop the zon_ prefix of the 5H rows.
HZ_LABELS2 <- c(m_gdx = "GDX vs sham", m_testo = "GDX + T vs GDX", m_e2 = "GDX + E2 vs GDX",
  f_gdx = "GDX vs sham", f_testo = "GDX + T vs GDX", f_e2 = "GDX + E2 vs GDX")

# The zonation equivalent of Figures 1C and 2D, and the shared body of 5G and 5H. One point per
# Figure 5 / Table S13 gene: the FCG sex x zone interaction on x, one gonadectomy-cohort zonation
# contrast on y, the four-class palette of 5A-B named in the caption instead of a legend key, and
# the Spearman rho with the direction agreement in whichever top corner the cloud leaves empty.
#
#   genes    the per-gene table of hz_fig5(), from the fit this contrast belongs to
#   summary  that fit's replication table, which supplies the rho and the per cent printed
#   column   the contrast drawn on y, e.g. "zon_m_gdx" (rule B) or "zon_m_testo" (rule A)
#   y_bold   the bold keyword of the y axis title, e.g. "GDX"
#   breaks   the y breaks, and labelled those of them that carry a number
#   panel    the panel's letter, for the assertion messages
#
# Table S13 polarity is periportal-minus-pericentral; negating the interaction makes both axes read
# as pericentral-minus-periportal, male-polarised to the right. Clamping to +/- HZ_CLAMP is cosmetic:
# the rho and the direction agreement printed come from the unclamped statistics table.
hz_scatter <- function(genes, summary, column, y_bold, breaks, labelled, panel, font) {
  # hz_panels() sources the manuscript panel helpers into its own frame, which this function does not
  # see, so it takes its own copy of msp_theme(), msp_axis_title() and the sparse-label maker.
  source("scripts/reports/manuscript_panel_io.R", local = TRUE)
  d <- genes
  d$fcg <- pmax(pmin(-d$fcg_interaction_t, HZ_CLAMP), -HZ_CLAMP)
  d$y <- pmax(pmin(d[[column]], HZ_CLAMP), -HZ_CLAMP)
  d$class <- factor(d$fcg_category, levels = names(HZ_CLASS_COLS))
  s <- summary[summary$contrast == column, ]
  stopifnot(nrow(s) == 1L, s$n_genes == nrow(d))
  # The values drawn are recomputed here from the per-gene table, so a panel can never print a
  # statistic its own points do not carry.
  rho <- stats::cor(d[[column]], -d$fcg_interaction_t, method = "spearman")
  pct <- 100 * mean(sign(d[[column]]) == sign(-d$fcg_interaction_t))
  stopifnot(abs(rho - s$rho_with_fcg_interaction) < 1e-9, abs(pct - s$pct_same_direction) < 1e-9)
  # ggplot takes the panel from the data, so nothing is ever clipped; what has to hold is that the
  # labelled ticks are inside the cloud, because a label beyond the last point would be a number the
  # panel does not show. Figure 5H's own y axis is labelled -4, 0 and 2 against data running to
  # -4.16 and 2.89, so the ticks are inside the range and not the other way round.
  stopifnot("A labelled tick of this Figure 5 scatter falls outside its own data" =
    all(labelled >= min(d$y) & labelled <= max(d$y)))
  # A positive rho leaves the top left corner empty and a negative one the top right, which is where
  # Figure 1C puts its own r for exactly this reason. The corner is chosen by the sign and then
  # checked against the points, so a future change of sign or spread fails here instead of printing
  # the correlation over the cloud.
  left <- rho > 0
  corner_x <- if (left) c(-HZ_CLAMP, -HZ_CLAMP + 13) else c(HZ_CLAMP - 13, HZ_CLAMP)
  corner_y <- max(breaks) - 0.26 * diff(range(breaks))
  stopifnot("A gene of this Figure 5 scatter lies under its correlation label" =
    !any(d$fcg > corner_x[1L] & d$fcg < corner_x[2L] & d$y > corner_y))
  # A typographic minus, as every axis label of the paper carries; the hyphen is not the paper's.
  lab <- sprintf("\u03c1 = %s\n%.0f%% same direction",
    sub("^-", "\u2212", sprintf("%.2f", rho)), pct)
  # The four classes of 5A-B named in their colours, in place of a legend key (gonadal female and
  # male). The venus/mars spelling is Figure 6's for the same four contexts (cf453_revised_figure6_plots.R);
  # at HZ_TYPE_PT the written-out names are wider than the 155 pt page, and this is less text besides.
  key <- paste(sprintf("<span style='color:%s'>%s</span>", HZ_CLASS_COLS,
    c("\u2640 PC", "\u2640 PP", "\u2642 PC", "\u2642 PP")), collapse = "\u2003")
  ggplot2::ggplot(d, ggplot2::aes(fcg, y)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dashed") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.35,
      se = TRUE, fill = "grey85") +
    ggplot2::geom_point(ggplot2::aes(colour = class), size = 0.95, shape = 16) +
    ggplot2::annotate("text", x = if (left) -HZ_CLAMP else HZ_CLAMP, y = Inf, label = lab,
      hjust = if (left) 0 else 1, vjust = 1.15,
      family = font, size = HZ_TYPE_PT, size.unit = "pt", lineheight = 1.05) +
    ggplot2::scale_colour_manual(values = HZ_CLASS_COLS, guide = "none", drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(-HZ_CLAMP, HZ_CLAMP), breaks = seq(-15, 15, 5),
      labels = msp_sparse_labels(c(-15, 0, 15))) +
    ggplot2::scale_y_continuous(breaks = breaks, labels = msp_sparse_labels(labelled)) +
    # Two-line axis titles, the form 5F beside it uses: at 9 pt the one-line titles are wider than
    # the 155 pt page, and the bold keyword on its own line is the first-submission idiom.
    ggplot2::labs(x = msp_axis_title("FCG", "sex \u00d7 zone interaction (t-value)", second_line = TRUE),
      y = msp_axis_title(y_bold, "zonation (t-value)", second_line = TRUE), caption = key) +
    msp_theme(size = HZ_TITLE_PT) +
    msp_markdown_titles() +
    ggplot2::theme(axis.text = ggplot2::element_text(size = HZ_TYPE_PT, colour = "black"),
      plot.caption = ggtext::element_markdown(size = HZ_TYPE_PT, hjust = 0.5,
        margin = ggplot2::margin(1, 0, 0, 0)),
      plot.caption.position = "plot", plot.margin = ggplot2::margin(2, 2, 1, 1, "mm"))
}

hz_panels <- function(rest, reps, fig5, fig5v, prog, outdir) {
  suppressPackageStartupMessages(library(ggplot2))
  # fcgl_theme.R sets FCGL_FIGDIR and then sources fcgl_paths.R in the global
  # environment, so it has to be sourced globally too, as the figure scripts do.
  figdir <- "scripts/figures"
  Sys.setenv(FCGL_FIGDIR = normalizePath(figdir))
  source(file.path(figdir, "fcgl_theme.R"))

  save <- function(p, file, w, h) ggplot2::ggsave(file.path(outdir, file), plot = msp_reference_lines_on_top(p),
    width = w / 25.4, height = h / 25.4, units = "in", device = grDevices::cairo_pdf)

  # 5G and 5H are main-figure panels, so they follow the first-submission panels of Figure 5 (msp_theme:
  # 8 pt titles with a bold keyword, 6.4 pt ticks, 7 pt labels, no legend keys). S8E stays in fcgl_theme_supp.
  source("scripts/reports/manuscript_panel_io.R", local = TRUE)
  font <- manuscript_panel_font
  minus <- function(x) sub("^-", "\u2212", format(x, trim = TRUE, drop0trailing = TRUE))

  ## 5G - the zonation equivalent of Figures 1C and 2D: FCG versus male gonadectomy.
  # The y axis is GDX versus sham in males, from the rule-B vehicle fit (22 mice), which is the fit
  # every sham-versus-gonadectomy contrast of this paper is taken from since 705b1d5. 153 of the
  # 173 Figure 5 genes are testable there, against 160 in the 38-mouse hormone fit 5H uses.
  save(hz_scatter(fig5v$genes, fig5v$summary, "zon_m_gdx", "GDX",
      breaks = seq(-4, 6, 2), labelled = c(-4, 0, 6), panel = "5G", font = font),
    "Figure5G.pdf", HZ_SCATTER_MM, HZ_SCATTER_MM)

  ## 5H - the same genes with testosterone replacement on y. Unchanged.
  save(hz_scatter(fig5$genes, fig5$summary, "zon_m_testo", "GDX + T",
      breaks = -4:4, labelled = c(-4, 0, 2), panel = "5H", font = font),
    "Figure5H.pdf", HZ_SCATTER_MM, HZ_SCATTER_MM)

  ## 5I - restoration of the sham zonation sex axis (5G until 24 December 2026)
  r <- rest[rest$contrast %in% names(HZ_LABELS), ]
  sex_strip <- c(Males = sprintf("<span style='color:%s'>**Male**</span>", HZ_SEX_COLS[["male"]]),
    Females = sprintf("<span style='color:%s'>**Female**</span>", HZ_SEX_COLS[["female"]]))
  r$sex <- factor(ifelse(substr(r$contrast, 5L, 5L) == "m", "Males", "Females"), levels = c("Males", "Females"))
  r$lab <- factor(HZ_LABELS[r$contrast], levels = rev(unique(HZ_LABELS)))
  r$dir <- ifelse(r$rho_with_sex > 0, "male", "female")
  m <- reps[reps$contrast %in% names(HZ_LABELS), ]
  stopifnot(setequal(m$contrast, r$contrast))
  m$sex <- r$sex[match(m$contrast, r$contrast)]
  m$lab <- factor(HZ_LABELS[m$contrast], levels = levels(r$lab))
  m$dir <- ifelse(m$rho_with_sex > 0, "male", "female")
  # The "Towards male" heading of the per cent column is set in the male blue, so that it keys the
  # blue of the dots without a legend; red dots are the other end of the paper's own sex pair.
  # James, 24 December 2026: "can you pls rotate 5G by 90 degrees to match 5H". The panel is turned a
  # quarter turn, not restyled: the four arms run left to right in the order they used to run top to
  # bottom, rho is now the vertical axis as it is in 5H, and the per cent read-out sits above each arm
  # and the "Towards male" note becoming a caption in the male blue. The sex strips move from the left to
  # the top, which is where 5H's own key sits, so the two panels are read the same way round.
  r$lab <- factor(as.character(r$lab), levels = rev(levels(r$lab)))
  m$lab <- factor(as.character(m$lab), levels = levels(r$lab))
  g <- ggplot(r, aes(lab, rho_with_sex)) +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dashed") +
    geom_point(data = m, aes(colour = dir), size = 1.35, alpha = 0.8, stroke = 0,
      position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    geom_errorbar(aes(ymin = rho_with_sex, ymax = rho_with_sex), width = 0.55, linewidth = 0.6, colour = "black") +
    geom_text(aes(y = 1.06, label = sprintf("%.0f%%", pct_towards_male)), vjust = 0,
      family = font, size = HZ_TYPE_PT, size.unit = "pt") +
    facet_grid(. ~ sex, labeller = as_labeller(sex_strip)) +
    scale_colour_manual(values = HZ_SEX_COLS, guide = "none") +
    scale_y_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = msp_sparse_labels(c(-1, 0, 1))) +
    labs(y = msp_axis_title("Zonation", "sex bias restored (\u03c1)", second_line = TRUE), x = NULL,
      # Rotated, the old "Towards male" heading would sit on the sex strips, so it becomes a caption
      # set in the male blue, which is how 5H carries its own key and keeps both panels legend-free.
      caption = sprintf("<span style='color:%s'>Labels, %% of genes towards male</span>",
        HZ_SEX_COLS[["male"]])) +
    coord_cartesian(ylim = c(-1, 1), clip = "off") +
    msp_theme(size = HZ_TITLE_PT) +
    msp_markdown_titles("y") +
    theme(axis.ticks.x = element_blank(), axis.line.x = element_blank(),
      axis.text = element_text(size = HZ_TYPE_PT, colour = "black"),
      axis.text.x = element_text(size = HZ_TYPE_PT, colour = "black"),
      strip.text.x = ggtext::element_markdown(size = HZ_TITLE_PT),
      strip.placement = "outside", strip.background = element_blank(),
      plot.caption = ggtext::element_markdown(size = HZ_TYPE_PT, hjust = 0.5, margin = margin(1.5, 0, 0, 0)),
      plot.caption.position = "plot",
      panel.spacing.x = unit(2.2, "mm"), plot.margin = margin(3.6, 2, 1, 1, "mm"))
  save(g, "Figure5I.pdf", msp_page_mm(HZ_PAGE_SUMMARY_PT[["width"]]), msp_page_mm(HZ_PAGE_SUMMARY_PT[["height"]]))

  ## S8E - is the Figure 2-3 regulatory programme induced, and is it zonal?
  # One row per contrast, grouped by the sex of the animals. Filled circle, all
  # hepatocytes; open circles, the same contrast taken within the pericentral
  # and the periportal profiles. The three agreeing is the point of the panel:
  # the hormones move the programme without acting through one zone.
  p <- prog$factor1[prog$factor1$contrast %in% names(HZ_LABELS2), ]
  p$sex <- factor(ifelse(substr(p$contrast, 1L, 1L) == "m", "Males", "Females"), levels = c("Males", "Females"))
  p$lab <- factor(HZ_LABELS2[p$contrast], levels = rev(unique(HZ_LABELS2)))
  p$scope <- factor(p$scope, levels = c("hepatocytes", "pericentral", "periportal"),
    labels = c("All hepatocytes", "Pericentral", "Periportal"))
  seg <- p[p$scope == "All hepatocytes", ]
  s7e <- ggplot(p, aes(rho_with_factor1, lab)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_segment(data = seg, aes(x = 0, xend = rho_with_factor1, yend = lab,
      colour = ifelse(rho_with_factor1 > 0, "male", "female")), linewidth = 0.5) +
    geom_point(aes(shape = scope, colour = ifelse(rho_with_factor1 > 0, "male", "female")),
      size = 1.5, stroke = 0.4) +
    facet_grid(sex ~ ., switch = "y") +
    scale_colour_manual(values = HZ_SEX_COLS, guide = "none") +
    scale_shape_manual(values = c("All hepatocytes" = 16, "Pericentral" = 1, "Periportal" = 2),
      name = NULL, guide = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_x_continuous(limits = c(-0.5, 0.5), breaks = c(-0.4, -0.2, 0, 0.2, 0.4),
      labels = c("−0.4", "−0.2", "0", "0.2", "0.4")) +
    labs(x = "ρ with MOFA Factor 1 weights", y = NULL) +
    fcgl_theme_supp() +
    theme(axis.text = element_text(size = FCG$annot_small, colour = "black"),
      axis.title = element_text(size = FCG$axis_text),
      axis.ticks.y = element_blank(), axis.line.y = element_blank(),
      strip.text.y.left = element_text(size = FCG$annot_small, angle = 90),
      strip.placement = "outside", strip.background = element_blank(),
      legend.position = "bottom", legend.key.size = unit(2.6, "mm"),
      legend.text = element_text(size = FCG$annot_small),
      legend.margin = margin(-3, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
      plot.margin = margin(3, 3, 1, 1, "mm"))
  save(s7e, "FigureS8E.pdf", SUPP$half, 56)

  invisible(c("Figure5G.pdf", "Figure5H.pdf", "Figure5I.pdf", "FigureS8E.pdf"))
}
