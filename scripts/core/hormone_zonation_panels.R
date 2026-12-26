# Figure 6G and Figure S8E: gonadectomy, hormone replacement, sex-biased liver
# zonation and the gonadal sex-biased regulatory programme.
# Called by scripts/workflows/33_gdx_hormone_zonation.R; see
# docs/workflow_plans/33_gdx_hormone_zonation.md.
#
# Figure 5's bottom row has been three things in two days. It was a restoration
# summary (5G) and a scatter (5H) until 24 December 2026, when James asked for it
# to be rebuilt - "i really dont like the bottom row ... ideally adding a third
# panel ... in general it should be about GDX and GDX+GR. We should start simple
# with the zonation equivalent of 1C and 2D" - and became three panels: the GDX
# scatter, the GDX + T scatter and the summary. On 25 December 2026 he cut it
# back again: "delete 5I. think about how to make 5G and 5H less redundant (same
# X axis....)", "could we rotate the plots and stack them, such that there is a
# single right axis (FCG) and two bottom axes (GDX and GDX+T)", "and then put
# them in one panel G".
#
# So the row is now ONE panel, 5G, and the restoration summary is gone from the
# figure (its numbers stay in zonation_restoration.csv and Table S10c, and the
# same statistic is drawn for the whole-hepatocyte and lipid arms in S8C-D).
#
# 5G is the zonation equivalent of Figures 1C and 2D, which are both titled "FCG
# versus male gonadectomy": one point per feature, the FCG gonadal sex effect
# against the male gonadectomy effect, with the correlation in the empty corner.
# Here it is drawn twice, because the cohort has a gonadectomy arm and a
# testosterone arm, and the two plots shared an axis:
#
#   left    zonation in gonadectomised versus sham MALES. Removing the testes
#           reverses the FCG axis, so the cloud falls from upper left to lower
#           right and rho is negative, exactly as in 1C and 2D.
#   right   the same genes under testosterone replacement (GDX + T versus GDX).
#
# The redundancy James saw was that both repeated the FCG axis. The variables are
# therefore swapped: the FCG sex x zone interaction is now the VERTICAL axis,
# drawn once, on the LEFT of the pair, and each plot keeps its own horizontal
# zonation axis, named by the strip beneath it. Both axes increase the usual way;
# this is the axes exchanged, not the artwork turned, because a literal quarter
# turn would leave one of them running backwards. The brief said a right-hand
# axis, which was James's own first wording; having seen it he asked for the
# left - "5g definitely going in right direction. pls move right axis to left" -
# and the left is where every other axis in the paper sits.
#
# The two plots share the FCG SCALE, which is honest - it is one per-gene value
# from the FCG cohort, the same number in both - but they do NOT share a gene
# set, and nothing in the panel implies they do. Since 705b1d5 a
# sham-versus-gonadectomy contrast is fitted on all 22 vehicle mice (rule B) and
# a hormone contrast on the 38-mouse cohort (rule A), so the left plot carries
# the vehicle fit's 153 testable genes and the right the hormone fit's 160. The
# two clouds are drawn as separate fields with their own fits and their own rho,
# no gene is joined across the gutter, and the counts belong to the legend.
#
# The horizontal RANGE is shared even though the axes are drawn twice, so that
# the two clouds can be read against each other; only the contrast they measure
# differs, which is the point of the pair.
#
# The panel keeps the four-class palette of 5A-B and D (ovaries red, testes blue;
# darker pericentral, lighter periportal), named once in its own colours.

HZ_SEX_COLS <- c(male = "#4173d8", female = "#e54141")  # GONADAL_COLORS
HZ_CLASS_COLS <- c(
  "Ovaries pericentral" = "#bf2e2e", "Ovaries periportal" = "#ff6969",
  "Testes pericentral" = "#205cbc", "Testes periportal" = "#7ba7ff")
# 5G's page. The bottom row of FCGL_Fig5.ai runs from x = 14.41 pt to x = 598.92 pt on the artboard,
# 584.51 pt, measured from the placement matrices in the file's AIPrivateData stream on 24 December
# 2026, and was 155 pt tall, from y = 434.622 to y = 589.622. The merged panel takes a little over
# half the width; 6H and 6I are stacked in a 175 pt column in what is left, which is why the page
# below cannot be narrowed to make room for them side by side. The colour key is 116 pt wide and is
# set from the page's left edge, so it meets the centred x-axis title below about 291 pt of width -
# the stopifnot() in hz_scatter() is the test - and the two scatters stop being square well before
# that: at 207 pt they would be 80.7 x 136.9 pt.
#
# The height is no longer the row's. James, 25 December 2026: "pls also make G about 20% taller".
# 186 pt is exactly 1.2 x 155, and it is also the height at which the two plots come out SQUARE: with
# the colour key lifted onto the axis title's line (below) each plot is drawn 147.2 pt wide and
# 145.5 pt tall, which is square to 1%, measured off the render. Square is the right shape here. The
# vertical axis runs over 30 t-units and the horizontal over 11.6, so on the old 155 pt page one
# horizontal t-unit was 3.6x the length of one vertical one; now it is 1.5x, and the clouds read as
# the correlations they are instead of as flat smears. The page therefore GROWS, which the link in
# FCGL_Fig5.ai does not absorb - James has to reposition it, and he asked for the height knowing
# that. 186 pt still leaves 171 pt of artboard below the bottom row's top edge.
#
# 25 December 2026: the page is now FCGL_Fig5.ai's SLOT for this link, not a round number. The
# artwork placed 5G at 96.417%, so the 340 x 186 pt page printed 327.82 x 179.34 pt and the 8 pt
# type set below printed at 7.71 pt - above the 7 pt floor, but not the size this file asks for,
# and the artwork, not the script, was deciding it. James, asked whether to redraw at the slot or
# let the artwork scale: "redraw". The page is drawn at the slot and placed at 100%, so the panel
# occupies exactly the region it occupies today and every size here is the size that prints. The
# page SHRINKS by 12 x 7 pt for it; the two plots go from 147.2 x 145.5 pt to about 141 x 138 pt
# and stay square to 2%, and the one-line y-axis title keeps 6 pt of slack (see HZ_FURNITURE_PT).
HZ_SLOT_5G_PT <- c(width = 327.8168, height = 179.3351)  # main_figure_layout.csv, row Fig6G
HZ_PAGE_5G_PT <- round(HZ_SLOT_5G_PT)                    # the device cuts a page to whole points
stopifnot("Figure 6G's page has drifted more than half a point from its slot in FCGL_Fig5.ai" =
  all(abs(HZ_PAGE_5G_PT - HZ_SLOT_5G_PT) < .5))
HZ_ROW_SPAN_PT <- c(left = 14.41, right = 598.92)
HZ_ROW_TOP_PT <- 434.622   # the bottom row's top edge on the 612 x 792 pt artboard
stopifnot("Figure 6G is wider than the artboard's art" =
  HZ_PAGE_5G_PT[["width"]] <= HZ_ROW_SPAN_PT[["right"]] - HZ_ROW_SPAN_PT[["left"]],
  "Figure 6G is taller than the artboard below the bottom row" =
  HZ_PAGE_5G_PT[["height"]] <= 792 - HZ_ROW_TOP_PT)
HZ_CLAMP <- 15  # t values are drawn at +/- 15, as in 5A and 5F
# The corner of each plot reserved for its correlation label, as fractions of the drawn x and y
# ranges. Measured off the panel, not guessed: see hz_scatter().
HZ_CORNER <- c(width = 0.30, height = 0.16)
# Type of 5G. On 24 December 2026 James said "the text is too small" and both sizes went up a step,
# to 8 pt for labels and 9 pt for titles. On 25 December, looking at the merged panel: "pls make sure
# text of axis titles isnt too big." 9 pt is above the first-submission band for an axis title, which
# is 7-8 pt (docs/handoffs/2026-12-18_revision_panels_first_submission_style.md), so the titles come
# back to 8 pt, the top of that band, and the labels stay where he put them. 7 pt is the floor for the
# whole paper (MSP_TEXT_PT) and nothing here goes near it.
#
# The y-axis title also stops being a block of text. At 9 pt it needed three lines to clear a 98 pt
# plot; at 8 pt against the taller page it measures 128.7 pt of a 145.5 pt axis and fits on ONE line,
# which is what every other axis title in Figure 5 is. That is the larger part of what made it read
# big: the size came down one step, the block came down from three lines to one. The slot page of
# 25 December takes the axis to about 138 pt, which still holds the 128.7 pt title on one line; the
# assertion in hz_scatter() is what enforces it.
HZ_TYPE_PT <- 8    # row labels, tick labels, in-panel labels, the colour key
HZ_TITLE_PT <- 8   # axis titles and the strips of 5G
# Furniture under the data of 5G: the page margins, the x ticks, the GDX / GDX + T strips and the
# zonation title. Measured off the render of 25 December 2026 as 38.4 pt and rounded UP to 44, which
# is the conservative direction: it is used only to prove that the rotated y-axis title is shorter
# than the axis it is rotated against, so a longer wording fails here instead of running off the top.
HZ_FURNITURE_PT <- 44
# How far the colour key is lifted out of its own row to sit on the x-axis title's line (James, 25
# December 2026: "pls also move the PC/PP colour key at the bottom to the bottom right corner at the
# same height as the zonation x axis title", then "pls move colour key to bottom left instead"). It
# is the height of the title's row, so the key's top lands on the title's top and, both being set in
# HZ_TYPE_PT, their baselines agree. Measured off the render: at 3.65 mm the key sat 2.94 pt above
# the title, so the lift is 2.94 pt less. The corner it sits in changes nothing about the lift.
HZ_KEY_RAISE_MM <- 2.61
# S8E names the group contrasts, which drop the zon_ prefix of the Workflow 33 rows.
HZ_LABELS2 <- c(m_gdx = "GDX vs sham", m_testo = "GDX + T vs GDX", m_e2 = "GDX + E2 vs GDX",
  f_gdx = "GDX vs sham", f_testo = "GDX + T vs GDX", f_e2 = "GDX + E2 vs GDX")

# One side of Figure 6G: the points, the fit and the statistics of one contrast, prepared for the
# merged panel. Table S13 polarity is periportal-minus-pericentral, so the interaction is negated
# and both axes read as pericentral-minus-periportal, male-polarised upwards. Clamping to
# +/- HZ_CLAMP is cosmetic: the rho printed is recomputed from the unclamped values below.
#
#   genes    the per-gene table of hz_fig5(), from the fit this contrast belongs to
#   summary  that fit's replication table, which supplies the published rho and per cent
#   column   the contrast drawn, "zon_m_gdx" (rule B, 22 vehicle mice) or "zon_m_testo" (rule A, 38)
#   strip    the words under that plot, the bold keyword of a first-submission axis title
hz_side <- function(genes, summary, column, strip) {
  d <- genes
  d$y <- pmax(pmin(-d$fcg_interaction_t, HZ_CLAMP), -HZ_CLAMP)
  d$x <- pmax(pmin(d[[column]], HZ_CLAMP), -HZ_CLAMP)
  d$class <- factor(d$fcg_category, levels = names(HZ_CLASS_COLS))
  d$side <- strip
  s <- summary[summary$contrast == column, ]
  stopifnot(nrow(s) == 1L, s$n_genes == nrow(d))
  # The values drawn are recomputed here from the per-gene table, so the panel can never print a
  # statistic its own points do not carry. The per cent of genes keeping the direction of the FCG
  # interaction is still computed and still checked, and is still written to
  # fig5_zonation_replication.csv; it is no longer drawn (James, 25 December 2026: "5g-h get rid of
  # the same direction text, too crowded") and is reported in the text instead.
  rho <- stats::cor(d[[column]], -d$fcg_interaction_t, method = "spearman")
  pct <- 100 * mean(sign(d[[column]]) == sign(-d$fcg_interaction_t))
  stopifnot(abs(rho - s$rho_with_fcg_interaction) < 1e-9, abs(pct - s$pct_same_direction) < 1e-9)
  # Only the drawn columns are kept: the two fits do not carry the same contrasts, so the per-gene
  # tables have different shapes and the sides could not otherwise be put on one page together.
  list(points = d[c("gene", "x", "y", "class", "side")], rho = rho, pct = pct, n = nrow(d), side = strip)
}

# Figure 6G: the two sides side by side, sharing one FCG axis drawn on the left.
hz_scatter <- function(sides, breaks, labelled, font) {
  # hz_panels() sources the manuscript panel helpers into its own frame, which this function does not
  # see, so it takes its own copy of msp_theme(), msp_axis_title() and the sparse-label maker.
  source("scripts/reports/manuscript_panel_io.R", local = TRUE)
  order <- vapply(sides, function(z) z$side, "")
  d <- do.call(rbind, lapply(sides, function(z) z$points))
  d$side <- factor(d$side, levels = order)
  # The horizontal range is shared, so the two clouds can be read against each other; only the
  # contrast differs. The y axis is the FCG interaction, the same number for a gene in both fits.
  stopifnot("A labelled tick of Figure 6G falls outside its own data" =
    all(labelled >= min(d$x) & labelled <= max(d$x)))
  # The horizontal scale is taken from the data of BOTH sides, never from the breaks: a limit set to
  # the outermost tick would quietly drop the genes beyond it, and three of them lie outside -4..6.
  xr <- range(d$x); yr <- c(-HZ_CLAMP, HZ_CLAMP)
  # A positive rho leaves the top left corner of its plot empty and a negative one the top right,
  # which is where Figure 1C puts its own r for exactly this reason. The corner is chosen by the
  # sign and then checked against that plot's own points, so a future change of sign or of spread
  # fails here instead of printing the correlation over the cloud. HZ_CORNER is the share of each
  # range the label needs, measured off the drawn panel on 25 December 2026: at HZ_TYPE_PT the rho
  # reads 33.9 pt wide and 8.9 pt tall and the two plots are 147.2 x 145.5 pt, so the label takes
  # 0.23 of the drawn x range and 0.06 of the y range. 0.30 and 0.16 are reserved, which is the whole
  # label and a good deal of air; they are deliberately not tightened to the taller page, because a
  # larger reserve only makes the emptiness test stricter.
  labels <- do.call(rbind, lapply(sides, function(z) {
    left <- z$rho > 0
    cx <- if (left) xr[1L] + HZ_CORNER[["width"]] * diff(xr) else xr[2L] - HZ_CORNER[["width"]] * diff(xr)
    cy <- yr[2L] - HZ_CORNER[["height"]] * diff(yr)
    inside <- if (left) z$points$x < cx else z$points$x > cx
    stopifnot("A gene of Figure 6G lies under its correlation label" = !any(inside & z$points$y > cy))
    # A typographic minus, as every axis label of the paper carries; the hyphen is not the paper's.
    data.frame(side = z$side, x = if (left) xr[1L] else xr[2L], hjust = if (left) 0 else 1,
      label = sprintf("\u03c1 = %s", sub("^-", "\u2212", sprintf("%.2f", z$rho))))
  }))
  labels$side <- factor(labels$side, levels = order)
  # The four classes of 5A-B named in their colours, in place of a legend key (gonadal female and
  # male). The venus/mars spelling is Figure 6's for the same four contexts (cf453_revised_figure6_plots.R);
  # written out they are wider than the page, and this is less text besides. One key serves the pair
  # (James, 25 December 2026: "drop the pc/pp key under H because already under g"), and it sits in
  # the bottom left corner, on the x-axis title's own line.
  key <- paste(sprintf("<span style='color:%s'>%s</span>", HZ_CLASS_COLS,
    c("\u2640 PC", "\u2640 PP", "\u2642 PC", "\u2642 PP")), collapse = "\u2003")
  # The key is lifted onto the x-axis title's line and pushed into the BOTTOM LEFT corner of the page
  # (James, 25 December 2026: "pls move colour key to bottom left instead", having first asked for
  # the bottom right). It shares its line with nothing but the title: the y-axis title and the "-15"
  # tick label stop level with the data, well above this line, so the only thing the key can run into
  # is the title, which is centred over the plotting area. The key starts at the page's left edge, so
  # they clear each other whenever the key plus half the title is shorter than half the page - a test
  # that does not depend on how much room the y axis happens to take, because the plotting area can
  # only start further right than the page does, never further left. Asserted from the real Arial
  # widths, so a longer wording of either fails now rather than overprinting in the figure.
  x_title <- "zonation (t-value)"
  y_title <- "**FCG** sex \u00d7 zone interaction (t-value)"
  plain <- function(s) gsub("<[^>]*>|\\*\\*", "", s)
  wide <- function(s, pt) systemfonts::string_width(plain(s), family = font, size = pt) +
    # string_width does not count the em spaces of the key, so they are added at their nominal width.
    pt * lengths(regmatches(s, gregexpr("\u2003", s)))
  stopifnot("Figure 6G's colour key and its x-axis title would overlap" =
    wide(key, HZ_TYPE_PT) + wide(x_title, HZ_TITLE_PT) / 2 < HZ_PAGE_5G_PT[["width"]] / 2,
    # The y-axis title is rotated against the data, whose height is the page less its furniture.
    "Figure 6G's y-axis title is longer than the axis it is rotated against" =
    wide(y_title, HZ_TITLE_PT) < HZ_PAGE_5G_PT[["height"]] - HZ_FURNITURE_PT)
  # NO dashed zero lines. James, 25 December 2026: "sorry i meant 5g" - "drop the dashed lines".
  # This panel is now the exception in the paper: dashed zero references are drawn in 57 panels,
  # 5A, 5C and 5D among them, and msp_reference_lines_on_top() exists to keep them above dense
  # points. He has seen 5G with them and without and wants them out, so do not put them back to
  # make the figure consistent; the two scatters carry their fitted lines and their rho instead.
  # The fitted line is set to the AXIS WEIGHT, 0.2 pt, as Figure 1C's is (James, 23 December 2026);
  # 6G is the zonation equivalent of 1C and 2D and had been drawing it at 0.747 pt, three and a half
  # times heavier than the panels it answers to. msp_linewidth() converts an exact printed weight,
  # which msp_type_rules() does not do for a data line.
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "black",
      linewidth = msp_linewidth(MSP_AXIS_PT), se = TRUE, fill = "grey85") +
    ggplot2::geom_point(ggplot2::aes(colour = class), size = 0.95, shape = 16) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x = x, y = Inf, label = label, hjust = hjust),
      vjust = 1.15, inherit.aes = FALSE, family = font, size = HZ_TYPE_PT, size.unit = "pt") +
    ggplot2::facet_wrap(ggplot2::vars(side), nrow = 1L, strip.position = "bottom") +
    ggplot2::scale_colour_manual(values = HZ_CLASS_COLS, guide = "none", drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = breaks, labels = msp_sparse_labels(labelled)) +
    # The shared axis, drawn once on the LEFT of the pair, with its ticks and its numbers, which is
    # where every other axis of the paper sits.
    ggplot2::scale_y_continuous(limits = yr, breaks = seq(-15, 15, 5),
      labels = msp_sparse_labels(c(-15, 0, 15))) +
    # Each strip names its own contrast; the word they share is the axis title under both of them.
    ggplot2::labs(x = x_title, y = y_title, caption = key) +
    msp_theme(size = HZ_TITLE_PT) +
    msp_markdown_titles() +
    ggplot2::theme(axis.text = ggplot2::element_text(size = HZ_TYPE_PT, colour = "black"),
      strip.background = ggplot2::element_blank(), strip.placement = "outside",
      strip.text.x = ggtext::element_markdown(size = HZ_TITLE_PT,
        margin = ggplot2::margin(1.1, 0, 0, 0, "mm")),
      panel.spacing.x = grid::unit(4.2, "mm"),
      # 0.8 mm, not the 0.4 the stacked pair used: the title's line now carries the colour key too,
      # and the key sits directly under the "GDX + T" strip, which needs the air more than the title.
      axis.title.x = ggtext::element_markdown(size = HZ_TITLE_PT,
        margin = ggplot2::margin(0.8, 0, 0, 0, "mm")),
      axis.title.y = ggtext::element_markdown(size = HZ_TITLE_PT, angle = 90,
        margin = ggplot2::margin(0, 1.1, 0, 0, "mm")),
      # hjust = 0 puts the key at the left-hand edge of the page (plot.caption.position = "plot"),
      # and the negative top margin lifts it out of its own row onto the x-axis title's line, so the
      # band the key used to occupy goes to the data instead.
      plot.caption = ggtext::element_markdown(size = HZ_TYPE_PT, hjust = 0,
        margin = ggplot2::margin(-HZ_KEY_RAISE_MM, 0, 0, 0, "mm")),
      plot.caption.position = "plot", plot.margin = ggplot2::margin(2, 1, 1, 1, "mm"))
}

hz_panels <- function(fig5, fig5v, prog, outdir) {
  suppressPackageStartupMessages(library(ggplot2))
  # fcgl_theme.R sets FCGL_FIGDIR and then sources fcgl_paths.R in the global
  # environment, so it has to be sourced globally too, as the figure scripts do.
  figdir <- "scripts/figures"
  Sys.setenv(FCGL_FIGDIR = normalizePath(figdir))
  source(file.path(figdir, "fcgl_theme.R"))

  save <- function(p, file, w, h) ggplot2::ggsave(file.path(outdir, file), plot = msp_reference_lines_on_top(p),
    width = w / 25.4, height = h / 25.4, units = "in", device = grDevices::cairo_pdf)

  # 5G is a main-figure panel, so it follows the first-submission panels of Figure 5 (msp_theme:
  # titles with a bold keyword, sparse ticks, no legend keys). S8E stays in fcgl_theme_supp.
  source("scripts/reports/manuscript_panel_io.R", local = TRUE)
  font <- manuscript_panel_font
  minus <- function(x) sub("^-", "\u2212", format(x, trim = TRUE, drop0trailing = TRUE))

  ## 5G - the zonation equivalent of Figures 1C and 2D, drawn for both arms of the cohort.
  # Left, GDX versus sham in males, from the rule-B vehicle fit (22 mice); right, GDX + T versus GDX,
  # from the rule-A hormone fit (38 mice). 153 of the 173 Figure 5 genes are testable in the vehicle
  # fit and 160 in the hormone fit, so the two sides are drawn from their own tables and no gene is
  # carried across the gutter; the counts are the legend's to give.
  sides <- list(
    hz_side(fig5v$genes, fig5v$summary, "zon_m_gdx", "**GDX**"),
    hz_side(fig5$genes, fig5$summary, "zon_m_testo", "**GDX + T**"))
  save(hz_scatter(sides, breaks = seq(-4, 6, 2), labelled = c(-4, 0, 6), font = font),
    "Figure6G.pdf", msp_page_mm(HZ_PAGE_5G_PT[["width"]]), msp_page_mm(HZ_PAGE_5G_PT[["height"]]))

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

  invisible(c("Figure6G.pdf", "FigureS8E.pdf"))
}
