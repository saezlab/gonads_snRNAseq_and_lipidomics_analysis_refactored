# Figure S17I: every gene whose zonation inverts between the gonadal sexes - four of 20,123.
#
#   Rscript scripts/reports/zonation_inversions.R                 # to results/figure_panels/FigureS17/
#   Rscript scripts/reports/zonation_inversions.R --output=DIR    # to a scratch directory
#
# A sex-inverted zonation bias is a gene zonated in BOTH gonadal sexes with OPPOSITE polarity. Table S10's all-gene t
# statistics give the zonation t inside each gonadal sex - portalova_vs_centralova and portaltestes_vs_centraltestes,
# periportal minus pericentral, so NEGATIVE IS PERICENTRAL - and the criterion is |t| > 4 in both with opposite signs.
# Of 20,123 genes exactly four qualify: Aox3 (-11.52 / +14.72, interaction 18.52), Spred1 (-5.30 / +6.53, 8.36), Gstt3
# (+5.23 / -5.88, -7.85) and Eda (+4.63 / -4.13, -6.20).
#
# The criterion is stricter than a 5% FDR because inversions are rare: several thousand genes are zonated
# in one sex only, and a loose threshold in the other sex lets some of them cross it with the wrong sign by chance.
#
# These four are not the 173 sex-polarised zonation genes, and not a subset of them: 71 of those have opposite signs in
# the two sexes but none reaches |t| > 4 in both. 2,017 genes pass |t| > 4 in both sexes with the SAME sign.
#
# Values beyond +/- 20 t are drawn on the border.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")

source("scripts/reports/saved_panels_common.R")

S17I_PAGE_PT <- c(width = 168, height = 179)   # the height of Figure S17C, beside which it stands
S17I_TABLE <- file.path("results/current/04_pericentral_and_periportal_hepatocyte_bias",
  "supplementary_tables/TableS10_zonation_all_gene_t_statistics.csv")
S17I_FEMALE <- "portalova_vs_centralova"
S17I_MALE <- "portaltestes_vs_centraltestes"
S17I_INTERACTION <- "testes_effect_zonation"
S17I_THRESHOLD <- 4
S17I_LIMIT <- 20
S17I_GENES <- 20123L
# The published four, so that a change upstream fails here instead of being redrawn quietly.
S17I_EXPECTED <- data.frame(
  gene = c("Aox3", "Spred1", "Gstt3", "Eda"),
  female = c(-11.515, -5.297, 5.233, 4.631),
  male = c(14.719, 6.534, -5.881, -4.126),
  interaction = c(18.523, 8.355, -7.853, -6.196),
  stringsAsFactors = FALSE)
# Each name beside its point, in data units, with the leader msp_placed_labels() draws.
S17I_LABELS <- data.frame(
  gene = c("Aox3", "Spred1", "Gstt3", "Eda"),
  label_x = c(-13.4, -7.2, 7.2, 6.6),
  label_y = c(14.719, 6.534, -9.2, -2.1),
  hjust = c(1, 1, 0, 0),
  face = c("bold.italic", "italic", "italic", "italic"),
  stringsAsFactors = FALSE)
S17I_YLIM <- c(-21.8, 22.9)                    # room for the corner labels
S17I_UNITS_PER_PT <- diff(S17I_YLIM) / 140.5   # t per point, on the 140.5 pt the y axis takes on this page
S17I_DOT_RADIUS <- .488                        # t; the points, 3.1 pt across

# A disc in two halves: left the zone in gonadal females, right the zone in gonadal males.
s17i_split_dots <- function(d, colours, radius = S17I_DOT_RADIUS) {
  turn <- seq(pi / 2, 3 * pi / 2, length.out = 30L)
  do.call(rbind, lapply(seq_len(nrow(d)), function(i) do.call(rbind, lapply(c(1, -1), function(side) data.frame(
    x = d$female[i] + side * radius * cos(turn), y = d$male[i] + radius * sin(turn), id = paste(d$gene[i], side),
    fill = colours[[if (side == 1) paste0("O", if (d$female[i] < 0) "PC" else "PP") else
      paste0("T", if (d$male[i] < 0) "PC" else "PP")]])))))
}

# The zone of each corner in gonadal females, then in gonadal males.
s17i_corner_labels <- function(colours) {
  corners <- expand.grid(x = c("PC", "PP"), y = c("PC", "PP"), stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(corners)), function(i) {
    words <- c(corners$x[i], " / ", corners$y[i])
    width <- vapply(words, msp_width_pt, numeric(1L), size = 7, face = "plain") * S17I_UNITS_PER_PT
    start <- if (corners$x[i] == "PC") -19.63 else 19.63 - sum(width)
    data.frame(label = words, x = start + c(0, cumsum(width)[1:2]), y = if (corners$y[i] == "PC") -21.65 else 21.25,
      colour = c(colours[[paste0("O", corners$x[i])]], "black", colours[[paste0("T", corners$y[i])]]))
  }))
}

s17i_values <- function(table = S17I_TABLE) {
  d <- utils::read.csv(table)
  msp_require(d, c("gene", S17I_FEMALE, S17I_MALE, S17I_INTERACTION))
  d <- data.frame(gene = d$gene, female = d[[S17I_FEMALE]], male = d[[S17I_MALE]],
    interaction = d[[S17I_INTERACTION]], stringsAsFactors = FALSE)
  d$inverted <- abs(d$female) > S17I_THRESHOLD & abs(d$male) > S17I_THRESHOLD & d$female * d$male < 0
  d$concordant <- abs(d$female) > S17I_THRESHOLD & abs(d$male) > S17I_THRESHOLD & d$female * d$male > 0
  inverted <- d[d$inverted, ][order(-abs(d$interaction[d$inverted])), ]
  stopifnot(
    "Figure S17I: Table S10 no longer holds 20,123 genes" = nrow(d) == S17I_GENES,
    "A Figure S17I zonation statistic is missing or not finite" = all(is.finite(c(d$female, d$male))),
    # THE CLAIM THE PANEL MAKES, stated as a test rather than drawn and hoped for.
    "Figure S17I: the number of sex-inverted zonation genes is no longer exactly four" =
      sum(d$inverted) == 4L,
    "Figure S17I: the four inverted genes are no longer Aox3, Spred1, Gstt3 and Eda" =
      identical(inverted$gene, S17I_EXPECTED$gene),
    "Figure S17I: an inverted gene's zonation t statistics have moved" =
      isTRUE(all.equal(inverted[, c("female", "male", "interaction")],
        S17I_EXPECTED[, c("female", "male", "interaction")], tolerance = 1e-3,
        check.attributes = FALSE)),
    "Figure S17I: Aox3 is not the strongest inversion of the four" =
      which.max(abs(inverted$interaction)) == 1L,
    # Two each way.
    "Figure S17I: the inversions are no longer two each way" =
      sum(inverted$female < 0) == 2L && sum(inverted$female > 0) == 2L,
    # The comparison that makes four a small number, and the count printed in the legend.
    "Figure S17I: the concordant count is no longer 2,017" = sum(d$concordant) == 2017L,
    # Nothing that carries a name may be squished onto the border.
    "Figure S17I: an inverted gene falls outside the drawn window" =
      all(abs(c(inverted$female, inverted$male)) < S17I_LIMIT - 1),
    # Every name has to stay inside the window too, leader and all.
    "Figure S17I: a gene name is placed outside the drawn window" =
      all(abs(c(S17I_LABELS$label_x, S17I_LABELS$label_y)) < S17I_LIMIT))
  list(all = d, inverted = inverted)
}

s17i_panel <- function(table = S17I_TABLE) {
  values <- s17i_values(table)
  inverted <- values$inverted
  colours <- ZONATION_GONAD_COLORS
  cloud <- values$all[!values$all$inverted, ]
  cloud$female <- pmax(-S17I_LIMIT, pmin(S17I_LIMIT, cloud$female))
  cloud$male <- pmax(-S17I_LIMIT, pmin(S17I_LIMIT, cloud$male))
  dots <- s17i_split_dots(inverted, colours)
  corners <- s17i_corner_labels(colours)
  breaks <- c(-1, -.5, 0, .5, 1) * S17I_LIMIT
  labels <- msp_sparse_labels(c(-S17I_LIMIT, 0, S17I_LIMIT))
  plot <- ggplot2::ggplot(cloud, ggplot2::aes(female, male)) +
    ggplot2::geom_point(colour = "#CECECE", size = .51, stroke = 0) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * S17I_THRESHOLD, linetype = "dashed", linewidth = .24, colour = "grey32") +
    ggplot2::geom_hline(yintercept = c(-1, 1) * S17I_THRESHOLD, linetype = "dashed", linewidth = .24, colour = "grey32") +
    msp_placed_labels(inverted, S17I_LABELS, "gene", "female", "male", colour = "black", gap = .25, size = 7,
      line = msp_linewidth(.2)) +
    ggplot2::geom_polygon(data = dots, ggplot2::aes(x, y, group = id), fill = dots$fill, inherit.aes = FALSE) +
    ggplot2::annotate("text", x = corners$x, y = corners$y, label = corners$label, colour = corners$colour, hjust = 0,
      vjust = 0, family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::annotate("text", x = S17I_THRESHOLD + .7, y = -17.4, label = sprintf("|t| = %g", S17I_THRESHOLD), hjust = 0,
      vjust = 0, colour = "grey32", family = manuscript_panel_font, size = 7, size.unit = "pt") +
    ggplot2::scale_x_continuous(breaks = breaks, labels = labels) +
    ggplot2::scale_y_continuous(breaks = breaks, labels = labels) +
    ggplot2::coord_fixed(xlim = c(-1, 1) * (S17I_LIMIT + .8), ylim = S17I_YLIM, expand = FALSE) +
    ggplot2::labs(x = msp_sex_title("female", "zonation bias (t-statistic)"),
      y = msp_sex_title("male", "zonation bias (t-statistic)")) +
    msp_theme() + msp_markdown_titles()
  width <- S17I_PAGE_PT[["width"]]
  height <- S17I_PAGE_PT[["height"]]
  msp_panel(msp_page(width, height, list(msp_page_text("", 0, 0)), plot, c(0, 0, width, height)),
    list(zonation_inversions = inverted), msp_page_mm(width), msp_page_mm(height), "transparent")
}

s17i_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: zonation_inversions.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/FigureS17"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  panel <- s17i_panel()
  manuscript_panel_graphics(panel$plot, file.path(output, "FigureS17I"), panel$width, panel$height, panel$bg)
  message(sprintf("FigureS17I  %g x %g pt; %d genes, %d inverted, %d concordant past |t| > %g",
    S17I_PAGE_PT[["width"]], S17I_PAGE_PT[["height"]], S17I_GENES, nrow(panel$data$zonation_inversions),
    2017L, S17I_THRESHOLD))
  print(panel$data$zonation_inversions[, c("gene", "female", "male", "interaction")])
  invisible(panel)
}

if (sys.nframe() == 0L) s17i_run()
