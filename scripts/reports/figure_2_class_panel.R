# Figure 2F: sex bias of the eight enzyme classes in hepatocyte RNA (above) and in the liver TMT proteome (below).
#
#   Rscript scripts/reports/figure_2_class_panel.R                  # to results/figure_panels/Figure2
#   Rscript scripts/reports/figure_2_class_panel.R --output=DIR     # to a scratch directory
#   Rscript scripts/reports/figure_2_class_panel.R --both           # only the enzymes measured in both layers
#
# The values are the ones figure_2_enzyme_class_tests.R wrote: the RNA t as the enzyme panel fits it, the protein
# t as Workflow 02 saved it. Nothing here recomputes a value and nothing is read off an image.
#
# HOW IT IS DRAWN. Like the other schematics of this figure, the panel is laid out in ABSOLUTE PAGE POINTS from
# the top left of its page rather than by ggplot: the two halves share one class axis under the lower one, so
# their plot areas have to stand at heights this script sets, not at heights a layout engine chooses. Hard-coded
# coordinates are correct here, not a smell.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")       # msp_width_pt, manuscript_panel_graphics, msp_inline_symbol
source("scripts/reports/saved_panels_networks.R")     # msp_artboard_panel, msp_text_pt, msp_line_pt

FCP_POINTS <- file.path(analysis_current(
  "03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data"), "Figure2F_enzyme_class_points.csv")

FCP_W <- 225; FCP_H <- 236       # the page
FCP_TOP <- 12                    # the top of the RNA half, 2 pt under the foot of the panel letter on the page
FCP_HIGH <- 81                   # the height of one half
FCP_FACET_GAP <- 10              # white between the two halves
FCP_LEFT <- 40; FCP_WIDE <- 182.4   # the class axis
FCP_TICK <- 2.27
FCP_LIMIT <- 10                  # t values beyond this stand at the edge of their half
FCP_PAD <- .5                    # so that a point at the limit is still inside the axis
FCP_LEAD <- 7.6                  # line to line of a two-line class name
FCP_START <- c(RNA = FCP_TOP, Protein = FCP_TOP + FCP_HIGH + FCP_FACET_GAP)
FCP_FOOT <- FCP_TOP + 2 * FCP_HIGH + FCP_FACET_GAP    # the one class axis, under the protein half
FCP_NAMES <- c("De novo synthesis" = "De novo\nsynthesis", "Elongation cycle" = "Elongation\ncycle",
  "Desaturation" = "Desaturation", "Acyl-CoA pool" = "Acyl-CoA\npool",
  "Sphingoid base and N-acyl length" = "Sphingoid\nbase/N-acyl", "Head group and backbone" = "Head group/\nbackbone",
  "Storage and mobilisation" = "Storage/\nmobilization", "Phospholipid remodelling" = "Phospholipid\nremodeling")
FCP_TITLES <- c(RNA = "Hepatocyte RNA", Protein = "Liver protein")

fcp_panel <- function(d) {
  prot <- d[d$layer == "Protein", ]
  rows <- names(sort(tapply(prot$t, prot$group, mean)))       # the classes in the order of the protein half
  stopifnot(setequal(rows, names(FCP_NAMES)), setequal(d$group, rows), !anyDuplicated(d[c("layer", "gene")]))
  pitch <- FCP_WIDE / 8; mid <- stats::setNames(FCP_LEFT + pitch * (seq_along(rows) - .5), rows)
  # negative t (female) at the top, as in the volcano of Figure 2D
  y_of <- function(t, layer) unname(FCP_START[layer]) +
    FCP_HIGH * (pmax(pmin(t, FCP_LIMIT), -FCP_LIMIT) + FCP_LIMIT + FCP_PAD) / (2 * (FCP_LIMIT + FCP_PAD))
  d$py <- y_of(d$t, d$layer)
  set.seed(1); d$px <- unname(mid[d$group]) + stats::runif(nrow(d), -.3, .3) * pitch
  d$ink <- unname(GONADAL_COLORS[ifelse(d$t < 0, "Ovaries", "Testes")])
  print(table(d$layer, d$group)[c("RNA", "Protein"), rows])
  for (l in names(FCP_START)) {
    v <- d[d$layer == l, ]; beyond <- sum(abs(v$t) > FCP_LIMIT)
    cat(sprintf("%s: %d enzymes, %d drawn at the edge\n", l, nrow(v), beyond))
    stopifnot("more than one enzyme in twenty stands at the edge of its half" = beyond / nrow(v) < .05)
  }
  cap <- .716; em <- MSP_INLINE_SEX_PT / 2048
  half <- function(l) {
    a <- FCP_START[[l]]; e <- a + FCP_HIGH; at <- c(-10, 0, 10)
    symbol <- function(sex, y) ggplot2::annotation_custom(grid::grobTree(grid::grobTree(
      msp_inline_symbol(sex, 0, 0, MSP_SEX_COLORS[[sex]], MSP_INLINE_SEX_PT),
      vp = grid::viewport(x = grid::unit(17 - 768 * em, "bigpts"), y = grid::unit(FCP_H - y, "bigpts"),
        width = grid::unit(1, "bigpts"), height = grid::unit(1, "bigpts"), just = c("left", "bottom"), clip = "off"))))
    list(msp_line_pt(FCP_LEFT, a, FCP_LEFT, e, MSP_AXIS_PT, lineend = "square"),
      # ticks every five, numbers on the ends and nought only
      msp_line_pt(FCP_LEFT - FCP_TICK, y_of(c(-10, -5, 0, 5, 10), l), FCP_LEFT, y_of(c(-10, -5, 0, 5, 10), l), MSP_AXIS_PT),
      msp_text_pt(FCP_LEFT - FCP_TICK - 1.4, y_of(at, l) + cap * 3.5, msp_minus(at), 7, hjust = 1),
      ggplot2::annotate("segment", x = FCP_LEFT, xend = FCP_LEFT + FCP_WIDE, y = (a + e) / 2, yend = (a + e) / 2,
        linetype = "dashed", colour = "grey32", linewidth = .24),
      ggplot2::geom_point(data = d[d$layer == l, ], ggplot2::aes(px, py, colour = ink), size = 1.15, stroke = 0,
        shape = 16, alpha = .85),
      msp_text_pt(8, (a + e) / 2, FCP_TITLES[[l]], 8, fontface = "bold", angle = 90),
      msp_text_pt(18, (a + e) / 2, "(t-statistic)", 8, angle = 90),
      # the direction of the axis, at its two ends: female below nought, male above it
      symbol("female", a + 1507 * em), symbol("male", e - 262 * em))
  }
  # class names: turned, ending at the axis, one or two lines centered on their column
  lines <- do.call(rbind, lapply(rows, function(g) {
    s <- strsplit(FCP_NAMES[[g]], "\n", fixed = TRUE)[[1L]]
    data.frame(label = s, x = mid[[g]] + FCP_LEAD * (seq_along(s) - (length(s) + 1) / 2) + cap * 3.5)
  }))
  stopifnot("a class name of Figure 2F leaves the page" =
              max(vapply(lines$label, msp_width_pt, 0, size = 7)) < FCP_H - FCP_FOOT - FCP_TICK - 2,
            "a layer name of Figure 2F is longer than its axis" =
              max(vapply(FCP_TITLES, msp_width_pt, 0, size = 8, face = "bold")) < FCP_HIGH)
  msp_artboard_panel(c(half("RNA"), half("Protein"), list(      # one class axis, under the protein half, serves both
    msp_line_pt(FCP_LEFT, FCP_FOOT, FCP_LEFT + FCP_WIDE, FCP_FOOT, MSP_AXIS_PT, lineend = "square"),
    msp_line_pt(unname(mid), FCP_FOOT, unname(mid), FCP_FOOT + FCP_TICK, MSP_AXIS_PT),
    msp_text_pt(lines$x, FCP_FOOT + FCP_TICK + 1.8, lines$label, 7, hjust = 1, angle = 90))),
    list(points = d), c(0, 0, FCP_W, FCP_H), bg = "transparent")
}

fcp_run <- function(args = commandArgs(TRUE)) {
  both <- "--both" %in% args; args <- args[args != "--both"]
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: figure_2_class_panel.R [--output=DIRECTORY] [--both]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure2"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  d <- utils::read.csv(FCP_POINTS)
  if (both) d <- d[d$in_both, ]
  panel <- fcp_panel(d)
  stem <- file.path(output, if (both) "Figure2F_enzymes_in_both_layers" else "Figure2F")
  manuscript_panel_graphics(panel$plot, stem, panel$width, panel$height, panel$bg)
  message(sprintf("%s  %.0f x %.0f pt", basename(stem), FCP_W, FCP_H))
  invisible(panel)
}

if (sys.nframe() == 0L) fcp_run()
