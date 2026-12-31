# Figure 4C: every gene whose zonation inverts between the gonadal sexes - four of 20,123.
#
#   Rscript scripts/reports/figure_5c_zonation_inversions.R                 # to results/figure_panels/Figure4/
#   Rscript scripts/reports/figure_5c_zonation_inversions.R --output=DIR    # to a scratch directory
#
# A sex-inverted zonation bias is a gene zonated in BOTH gonadal sexes with OPPOSITE polarity. Table S10's all-gene t
# statistics give the zonation t inside each gonadal sex - portalova_vs_centralova and portaltestes_vs_centraltestes,
# periportal minus pericentral, so NEGATIVE IS PERICENTRAL - and the criterion is |t| > 4 in both with opposite signs.
# Of 20,123 genes exactly four qualify: Aox3 (-11.52 / +14.72, interaction 18.52), Spred1 (-5.30 / +6.53, 8.36), Gstt3
# (+5.23 / -5.88, -7.85) and Eda (+4.63 / -4.13, -6.20).
#
# The criterion is stricter than the 5% FDR of Figure 4B because inversions are rare: several thousand genes are zonated
# in one sex only, and a loose threshold in the other sex lets some of them cross it with the wrong sign by chance.
#
# These four are not the 173 sex-polarised zonation genes, and not a subset of them: 71 of those have opposite signs in
# the two sexes but none reaches |t| > 4 in both. 2,017 genes pass |t| > 4 in both sexes with the SAME sign.
#
# The window and the format are those of Figure 4B: values beyond +/- 20 t are drawn on the border.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

source("scripts/reports/saved_panels_common.R")

FIG5C_PAGE_PT <- c(width = 194, height = 206)   # the page of Figure 4B
FIG5C_TABLE <- file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
  "supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv")
FIG5C_FEMALE <- "portalova_vs_centralova"
FIG5C_MALE <- "portaltestes_vs_centraltestes"
FIG5C_INTERACTION <- "testes_effect_zonation"
FIG5C_THRESHOLD <- 4
FIG5C_LIMIT <- 20
FIG5C_GENES <- 20123L
# The published four, so that a change upstream fails here instead of being redrawn quietly.
FIG5C_EXPECTED <- data.frame(
  gene = c("Aox3", "Spred1", "Gstt3", "Eda"),
  female = c(-11.515, -5.297, 5.233, 4.631),
  male = c(14.719, 6.534, -5.881, -4.126),
  interaction = c(18.523, 8.355, -7.853, -6.196),
  stringsAsFactors = FALSE)
# Each name beside its point, in data units, with the leader msp_placed_labels() draws.
FIG5C_LABELS <- data.frame(
  gene = c("Aox3", "Spred1", "Gstt3", "Eda"),
  label_x = c(-13.4, -7.2, 7.2, 6.6),
  label_y = c(14.719, 6.534, -9.2, -2.1),
  hjust = c(1, 1, 0, 0),
  face = c("bold.italic", "italic", "italic", "italic"),
  stringsAsFactors = FALSE)
FIG5C_YLIM <- c(-21.8, 22.9)                    # the y range of Figure 4B
FIG5C_UNITS_PER_PT <- diff(FIG5C_YLIM) / 167.5   # t per point, on the 167.5 pt the y axis takes on this page
FIG5C_DOT_RADIUS <- .488                        # t; the points of Figure 4D, 3.66 pt across

# A disc in two halves: left the zone in gonadal females, right the zone in gonadal males.
fig5c_split_dots <- function(d, colours, radius = FIG5C_DOT_RADIUS) {
  turn <- seq(pi / 2, 3 * pi / 2, length.out = 30L)
  do.call(rbind, lapply(seq_len(nrow(d)), function(i) do.call(rbind, lapply(c(1, -1), function(side) data.frame(
    x = d$female[i] + side * radius * cos(turn), y = d$male[i] + radius * sin(turn), id = paste(d$gene[i], side),
    fill = colours[[if (side == 1) paste0("O", if (d$female[i] < 0) "PC" else "PP") else
      paste0("T", if (d$male[i] < 0) "PC" else "PP")]])))))
}

# The zone of each corner in gonadal females, then in gonadal males, in the type of the corner labels of Figure 4D.
fig5c_corner_labels <- function(colours) {
  corners <- expand.grid(x = c("PC", "PP"), y = c("PC", "PP"), stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(corners)), function(i) {
    words <- c(corners$x[i], " / ", corners$y[i])
    width <- vapply(words, msp_width_pt, numeric(1L), size = 7, face = "plain") * FIG5C_UNITS_PER_PT
    start <- if (corners$x[i] == "PC") -19.63 else 19.63 - sum(width)
    data.frame(label = words, x = start + c(0, cumsum(width)[1:2]), y = if (corners$y[i] == "PC") -21.65 else 21.25,
      colour = c(colours[[paste0("O", corners$x[i])]], "black", colours[[paste0("T", corners$y[i])]]))
  }))
}

fig5c_values <- function(table = FIG5C_TABLE) {
  d <- utils::read.csv(table)
  msp_require(d, c("gene", FIG5C_FEMALE, FIG5C_MALE, FIG5C_INTERACTION))
  d <- data.frame(gene = d$gene, female = d[[FIG5C_FEMALE]], male = d[[FIG5C_MALE]],
    interaction = d[[FIG5C_INTERACTION]], stringsAsFactors = FALSE)
  d$inverted <- abs(d$female) > FIG5C_THRESHOLD & abs(d$male) > FIG5C_THRESHOLD & d$female * d$male < 0
  d$concordant <- abs(d$female) > FIG5C_THRESHOLD & abs(d$male) > FIG5C_THRESHOLD & d$female * d$male > 0
  inverted <- d[d$inverted, ][order(-abs(d$interaction[d$inverted])), ]
  stopifnot(
    "Figure 4C: Table S10 no longer holds 20,123 genes" = nrow(d) == FIG5C_GENES,
    "A Figure 4C zonation statistic is missing or not finite" = all(is.finite(c(d$female, d$male))),
    # THE CLAIM THE PANEL MAKES, stated as a test rather than drawn and hoped for.
    "Figure 4C: the number of sex-inverted zonation genes is no longer exactly four" =
      sum(d$inverted) == 4L,
    "Figure 4C: the four inverted genes are no longer Aox3, Spred1, Gstt3 and Eda" =
      identical(inverted$gene, FIG5C_EXPECTED$gene),
    "Figure 4C: an inverted gene's zonation t statistics have moved" =
      isTRUE(all.equal(inverted[, c("female", "male", "interaction")],
        FIG5C_EXPECTED[, c("female", "male", "interaction")], tolerance = 1e-3,
        check.attributes = FALSE)),
    "Figure 4C: Aox3 is not the strongest inversion of the four" =
      which.max(abs(inverted$interaction)) == 1L,
    # Two each way.
    "Figure 4C: the inversions are no longer two each way" =
      sum(inverted$female < 0) == 2L && sum(inverted$female > 0) == 2L,
    # The comparison that makes four a small number, and the count printed in the legend.
    "Figure 4C: the concordant count is no longer 2,017" = sum(d$concordant) == 2017L,
    # Nothing that carries a name may be squished onto the border.
    "Figure 4C: an inverted gene falls outside the drawn window" =
      all(abs(c(inverted$female, inverted$male)) < FIG5C_LIMIT - 1),
    # Every name has to stay inside the window too, leader and all.
    "Figure 4C: a gene name is placed outside the drawn window" =
      all(abs(c(FIG5C_LABELS$label_x, FIG5C_LABELS$label_y)) < FIG5C_LIMIT))
  list(all = d, inverted = inverted)
}

fig5c_panel <- function(table = FIG5C_TABLE) {
  values <- fig5c_values(table)
  inverted <- values$inverted
  colours <- ZONATION_GONAD_COLORS
  cloud <- values$all[!values$all$inverted, ]
  cloud$female <- pmax(-FIG5C_LIMIT, pmin(FIG5C_LIMIT, cloud$female))
  cloud$male <- pmax(-FIG5C_LIMIT, pmin(FIG5C_LIMIT, cloud$male))
  dots <- fig5c_split_dots(inverted, colours)
  corners <- fig5c_corner_labels(colours)
  breaks <- c(-1, -.5, 0, .5, 1) * FIG5C_LIMIT
  labels <- msp_sparse_labels(c(-FIG5C_LIMIT, 0, FIG5C_LIMIT))
  plot <- ggplot2::ggplot(cloud, ggplot2::aes(female, male)) +
    ggplot2::geom_point(colour = "#CECECE", size = .51, stroke = 0) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * FIG5C_THRESHOLD, linetype = "dashed", linewidth = .24, colour = "grey32") +
    ggplot2::geom_hline(yintercept = c(-1, 1) * FIG5C_THRESHOLD, linetype = "dashed", linewidth = .24, colour = "grey32") +
    msp_placed_labels(inverted, FIG5C_LABELS, "gene", "female", "male", colour = "black", gap = .25, size = 7,
      line = msp_linewidth(.2)) +
    ggplot2::geom_polygon(data = dots, ggplot2::aes(x, y, group = id), fill = dots$fill, inherit.aes = FALSE) +
    ggplot2::annotate("text", x = corners$x, y = corners$y, label = corners$label, colour = corners$colour, hjust = 0,
      vjust = 0, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::annotate("text", x = FIG5C_THRESHOLD + .7, y = -17.4, label = sprintf("|t| = %g", FIG5C_THRESHOLD), hjust = 0,
      vjust = 0, colour = "grey32", family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_x_continuous(breaks = breaks, labels = labels) +
    ggplot2::scale_y_continuous(breaks = breaks, labels = labels) +
    ggplot2::coord_fixed(xlim = c(-1, 1) * (FIG5C_LIMIT + .8), ylim = FIG5C_YLIM, expand = FALSE) +
    ggplot2::labs(x = msp_sex_title("female", "zonation bias (t-statistic)"),
      y = msp_sex_title("male", "zonation bias (t-statistic)")) +
    msp_theme() + msp_markdown_titles()
  width <- FIG5C_PAGE_PT[["width"]]
  height <- FIG5C_PAGE_PT[["height"]]
  msp_panel(msp_page(width, height, list(msp_page_text("", 0, 0)), plot, c(0, 0, width, height)),
    list(zonation_inversions = inverted), msp_page_mm(width), msp_page_mm(height), "transparent")
}

fig5c_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_fig5c_zonation_inversions.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure4"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- fig5c_panel()
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure4C"), panel$width, panel$height, panel$bg)
  message(sprintf("Figure4C  %g x %g pt; %d genes, %d inverted, %d concordant past |t| > %g",
    FIG5C_PAGE_PT[["width"]], FIG5C_PAGE_PT[["height"]], FIG5C_GENES, nrow(panel$data$zonation_inversions),
    2017L, FIG5C_THRESHOLD))
  print(panel$data$zonation_inversions[, c("gene", "female", "male", "interaction")])
  invisible(panel)
}

if (sys.nframe() == 0L) fig5c_run()
