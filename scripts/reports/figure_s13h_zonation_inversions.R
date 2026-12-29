# Figure S13H: every gene whose zonation inverts between the gonadal sexes - four of 20,123.
#
#   Rscript scripts/reports/figure_s13h_zonation_inversions.R                 # to results/figure_panels/FigureS13/
#   Rscript scripts/reports/figure_s13h_zonation_inversions.R --output=DIR    # to a scratch directory
#
# James, 29 December 2026: "please clarify that there is now a supp figure showing all four inversions -
# this is a super cool new discovery". Figure S13G shows Aox3's inversion in every cohort that can test
# it; this panel shows that Aox3 is not alone, and how nearly alone it is.
#
# THE DEFINITION, AND WHY IT IS THE ONE DRAWN. A sex-inverted zonation bias is a gene zonated in BOTH
# gonadal sexes with OPPOSITE polarity. Table S10's all-gene t statistics give the zonation t inside each
# gonadal sex - portalova_vs_centralova and portaltestes_vs_centraltestes, periportal minus pericentral,
# so NEGATIVE IS PERICENTRAL - and the criterion is |t| > 4 in both with opposite signs. Of 20,123 genes
# exactly four qualify: Aox3 (-11.52 / +14.72, interaction 18.52), Spred1 (-5.30 / +6.53, 8.36), Gstt3
# (+5.23 / -5.88, -7.85) and Eda (+4.63 / -4.13, -6.20). Aox3 and Spred1 are pericentral in gonadal
# females and periportal in gonadal males; Gstt3 and Eda are the reverse.
#
# WHAT THE PANEL MAY NOT BE READ AS SAYING. These four are not the 173 sex-polarised zonation genes, and
# they are not a subset of them: 71 of those have opposite signs in the two sexes but none reaches |t| > 4
# in both, so they are genes zonated in ONE sex rather than inverted genes. 2,017 genes pass |t| > 4 in
# both sexes with the SAME sign, which is the comparison that makes four the small number it is.
#
# THE WINDOW. The axes are clipped to +/- 18 t and the 165 genes (0.8%) outside are squished onto the
# border rather than dropped, so the cloud is all 20,123 genes and the count printed on the page is the
# count drawn. Every inverted gene is well inside the window, which is asserted below.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

# The page. The width keeps the three panels of Figure S13's row 3 inside the 577.98 pt text block:
# 168.2 (S13F) + 17.01 + 196 (S13G) + 17.01 + 174 = 572.22, which clears it by 5.77 pt. The height is
# under the 220 pt of Figure S13G, which sets the row's height, so this panel costs the page nothing.
# See tests/test_supplementary_figure_pages.py and the ROWS entry for S13 in assemble_manuscript_figures.py.
S13H_PAGE_PT <- c(width = 174.0, height = 180.0)
S13H_TABLE <- file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
  "supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv")
S13H_FEMALE <- "portalova_vs_centralova"
S13H_MALE <- "portaltestes_vs_centraltestes"
S13H_INTERACTION <- "testes_effect_zonation"
S13H_THRESHOLD <- 4
S13H_LIMIT <- 18
S13H_GENES <- 20123L
# The published four, so that a change upstream fails here instead of being redrawn quietly.
S13H_EXPECTED <- data.frame(
  gene = c("Aox3", "Spred1", "Gstt3", "Eda"),
  female = c(-11.515, -5.297, 5.233, 4.631),
  male = c(14.719, 6.534, -5.881, -4.126),
  interaction = c(18.523, 8.355, -7.853, -6.196),
  stringsAsFactors = FALSE)
# Each name beside its point, in data units, with the leader msp_placed_labels() draws. Gstt3 and Eda are
# 1.8 t apart on the y axis - 7.3 pt on this page, less than one line of type - so their names are pulled
# apart vertically rather than set beside the points; msp_assert_labels_clear() below is what checks it.
S13H_LABELS <- data.frame(
  gene = c("Aox3", "Spred1", "Gstt3", "Eda"),
  label_x = c(-12.6, -6.4, 6.4, 5.8),
  label_y = c(14.719, 6.534, -8.1, -1.9),
  hjust = c(1, 1, 0, 0),
  stringsAsFactors = FALSE)

s13h_values <- function(table = S13H_TABLE) {
  d <- utils::read.csv(table)
  msp_require(d, c("gene", S13H_FEMALE, S13H_MALE, S13H_INTERACTION))
  d <- data.frame(gene = d$gene, female = d[[S13H_FEMALE]], male = d[[S13H_MALE]],
    interaction = d[[S13H_INTERACTION]], stringsAsFactors = FALSE)
  d$inverted <- abs(d$female) > S13H_THRESHOLD & abs(d$male) > S13H_THRESHOLD & d$female * d$male < 0
  d$concordant <- abs(d$female) > S13H_THRESHOLD & abs(d$male) > S13H_THRESHOLD & d$female * d$male > 0
  inverted <- d[d$inverted, ][order(-abs(d$interaction[d$inverted])), ]
  stopifnot(
    "Figure S13H: Table S10 no longer holds 20,123 genes" = nrow(d) == S13H_GENES,
    "A Figure S13H zonation statistic is missing or not finite" = all(is.finite(c(d$female, d$male))),
    # THE CLAIM THE PANEL MAKES, stated as a test rather than drawn and hoped for.
    "Figure S13H: the number of sex-inverted zonation genes is no longer exactly four" =
      sum(d$inverted) == 4L,
    "Figure S13H: the four inverted genes are no longer Aox3, Spred1, Gstt3 and Eda" =
      identical(inverted$gene, S13H_EXPECTED$gene),
    "Figure S13H: an inverted gene's zonation t statistics have moved" =
      isTRUE(all.equal(inverted[, c("female", "male", "interaction")],
        S13H_EXPECTED[, c("female", "male", "interaction")], tolerance = 1e-3,
        check.attributes = FALSE)),
    "Figure S13H: Aox3 is not the strongest inversion of the four" =
      which.max(abs(inverted$interaction)) == 1L,
    # Two each way, which is what the two shaded corners of the panel say.
    "Figure S13H: the inversions are no longer two each way" =
      sum(inverted$female < 0) == 2L && sum(inverted$female > 0) == 2L,
    # The comparison that makes four a small number, and the count printed in the legend.
    "Figure S13H: the concordant count is no longer 2,017" = sum(d$concordant) == 2017L,
    # Nothing that carries a name may be squished onto the border.
    "Figure S13H: an inverted gene falls outside the drawn window" =
      all(abs(c(inverted$female, inverted$male)) < S13H_LIMIT - 1),
    # Every name has to stay inside the window too, leader and all.
    "Figure S13H: a gene name is placed outside the drawn window" =
      all(abs(c(S13H_LABELS$label_x, S13H_LABELS$label_y)) < S13H_LIMIT))
  list(all = d, inverted = inverted)
}

s13h_panel <- function(table = S13H_TABLE) {
  values <- s13h_values(table)
  d <- values$all
  inverted <- values$inverted
  gonads <- get_color_palette("gonadal")
  lim <- c(-S13H_LIMIT, S13H_LIMIT)
  # The two corners where an inversion has to lie: zonated past the threshold in both sexes, opposite
  # ways. Their inner edges ARE the |t| > 4 criterion, so the panel needs no threshold lines of its own.
  corners <- data.frame(
    xmin = c(-Inf, S13H_THRESHOLD), xmax = c(-S13H_THRESHOLD, Inf),
    ymin = c(S13H_THRESHOLD, -Inf), ymax = c(Inf, -S13H_THRESHOLD))
  plot <- ggplot2::ggplot(d, ggplot2::aes(female, male)) +
    ggplot2::geom_rect(data = corners, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = "grey91") +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = msp_pt_to_linewidth(.2),
      colour = "grey40") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = msp_pt_to_linewidth(.2),
      colour = "grey40") +
    ggplot2::geom_point(shape = 16, size = .12, colour = "grey55", alpha = .45) +
    ggplot2::geom_point(data = inverted, shape = 16, size = 1.2, colour = "black") +
    msp_placed_labels(inverted, S13H_LABELS, "gene", "female", "male", colour = "black", gap = .7,
      size = 7, face = "italic", line = .2) +
    # The rarity, in the empty far corner of the lower-right region: two lines of the panel's small type.
    ggplot2::annotate("text", x = S13H_LIMIT - .6, y = -S13H_LIMIT + 3.1,
      label = "Inverted:\n4 of 20,123", hjust = 1, vjust = 1, lineheight = 1.1, colour = "grey25",
      family = manuscript_panel_font, size = 6.4, size.unit = "pt") +
    ggplot2::scale_x_continuous(limits = lim, oob = scales::squish, breaks = seq(-15, 15, 5),
      labels = msp_sparse_labels(c(-15, 0, 15))) +
    ggplot2::scale_y_continuous(limits = lim, oob = scales::squish, breaks = seq(-15, 15, 5),
      labels = msp_sparse_labels(c(-15, 0, 15))) +
    ggplot2::labs(
      x = sprintf("<span style='color:%s'>**Gonadal \u2640**</span> zonation, PP \u2212 PC (t)",
        unname(gonads[["Ovaries"]])),
      y = sprintf("<span style='color:%s'>**Gonadal \u2642**</span> zonation, PP \u2212 PC (t)",
        unname(gonads[["Testes"]]))) +
    msp_theme() + msp_markdown_titles() + ggplot2::theme(
      axis.text = ggplot2::element_text(size = 6.4, colour = "black"),
      plot.margin = ggplot2::margin(1.2, 1.2, 0, 0, "mm"))
  msp_assert_labels_clear(plot, inverted, S13H_LABELS, "gene", "female", "male",
    S13H_PAGE_PT[["width"]], S13H_PAGE_PT[["height"]], "Figure S13H", size = 7)
  list(plot = plot, data = list(zonation_inversions = inverted),
    width = S13H_PAGE_PT[["width"]] / 72 * 25.4, height = S13H_PAGE_PT[["height"]] / 72 * 25.4,
    bg = "transparent")
}

s13h_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_s13h_zonation_inversions.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/FigureS13"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- s13h_panel()
  manuscript_panel_graphics(panel$plot, file.path(output, "FigureS13H"), panel$width, panel$height, panel$bg)
  message(sprintf("FigureS13H  %g x %g pt; %d genes, %d inverted, %d concordant past |t| > %g",
    S13H_PAGE_PT[["width"]], S13H_PAGE_PT[["height"]], S13H_GENES, nrow(panel$data$zonation_inversions),
    2017L, S13H_THRESHOLD))
  print(panel$data$zonation_inversions[, c("gene", "female", "male", "interaction")])
  invisible(panel)
}

if (sys.nframe() == 0L) s13h_run()
