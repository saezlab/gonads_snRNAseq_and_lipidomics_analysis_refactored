# Figure 3C: hepatocyte expression of the four knockdown-arm enzymes, in the two gonadal
# designs the figure rests on.
#
#   Rscript scripts/reports/arm_gene_expression_panel.R                 # to results/figure_panels/Figure3/
#   Rscript scripts/reports/arm_gene_expression_panel.R --output=DIR    # to a scratch directory
#
# WHAT THE PANEL SAYS. One column per arm gene, each column a gene's own log2 CPM axis, and two
# sub-rows that are the two experiments:
#   top     Four Core Genotypes hepatocytes, ovaries against testes (43 mice)
#   bottom  the gonadectomy cohort's MALES, sham against gonadectomised (11 mice)
# A reader should see the gonadal sex difference in the top sub-row and whether removing the
# gonad moves the male value back towards the female one in the bottom sub-row.
#
# WHY NOT THE ENZYME PANEL. Figure 3B draws the a priori 97-enzyme panel, which does not contain
# Sgms1, so it can only emphasise three of the four arms. This panel is NOT restricted to that
# list: both contrasts are fitted over every gene that passes filterByExpr in hepatocytes
# (13,827 of them), so all four arm genes are already there and nothing about the panel's
# definition has to change for this figure to show four genes. The values drawn here are the
# same limma-voom fits Workflow 26 uses, read through ep_fits(), and the per-mouse points are
# the same edgeR filter and TMM normalisation those fits are built on.
#
# NO BARS. Every group is drawn as its mice with a mean rule across them, never as a bar.
# Significance is a single asterisk for BH q < 0.05 over the whole expressed transcriptome;
# the q-values are written into the panel's source data rather than onto its face, which at
# this column width would not hold them at the 7 pt type floor.

setwd(dirname(dirname(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))))
suppressPackageStartupMessages(library(ggplot2))
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/cell_type_counts.R")

FEMALE <- unname(GONADAL_COLORS[["Ovaries"]])
MALE   <- unname(GONADAL_COLORS[["Testes"]])
GONADLESS <- "grey62"   # the gonadectomised males: the gonadal colour is what the surgery removes

## The four arms, in the order the knockdown read-outs name them. The arm ordered against Elovl3
## depletes Elovl1 and is reported, here as everywhere in Figure 3, as an Elovl1 knockdown.
AGE_GENES <- c("Cers6", "Elovl1", "Scd1", "Sgms1")
AGE_FDR <- 0.05

AGE_SOURCE_DIR <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/enzyme_knockdown/source_data")

AGE_W <- 142          # pt, the page this panel is drawn on
AGE_COLUMN_GAP_PT <- 6   # pt between one gene's column and the next
AGE_H <- 199          # pt, Figure 3B's height, so the top row's three pages end together

## ---------------------------------------------------------------------
## The per-mouse values, under the same filter and normalisation as the fits.
## ---------------------------------------------------------------------
age_logcpm <- function(counts, group) {
  y <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(y, group = group)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  edgeR::cpm(y, log = TRUE)
}

age_points <- function() {
  fcg <- ctc_read("fcg_cell_types")
  hep <- fcg$profiles$cell_type == "Hepatocytes"
  gonad <- factor(fcg$profiles$gonadal_type[hep], levels = c("Ovaries", "Testes"))
  stopifnot("Figure 3C no longer has the 43 Four Core Genotypes hepatocyte profiles" =
    sum(hep) == 43L, !anyNA(gonad))
  a <- age_logcpm(fcg$counts[, hep], gonad)

  gdx <- ctc_read("gdx_cell_types")
  ghep <- gdx$profiles$cell_type == "Hepatocytes"
  grp <- factor(gsub("-", "_", gdx$profiles$group[ghep]))
  stopifnot("Figure 3C no longer has the 22 gonadectomy hepatocyte profiles" = sum(ghep) == 22L,
    setequal(levels(grp), c("f_g_v", "f_s_v", "m_g_v", "m_s_v")))
  b <- age_logcpm(gdx$counts[, ghep], grp)

  stopifnot("An arm gene is not expressed in one of Figure 3C's two cohorts" =
    all(AGE_GENES %in% rownames(a)), all(AGE_GENES %in% rownames(b)))

  male <- grp %in% c("m_s_v", "m_g_v")
  rbind(
    data.frame(gene = rep(AGE_GENES, each = sum(hep)),
      contrast = "Four Core Genotypes",
      group = rep(as.character(gonad), times = length(AGE_GENES)),
      log2_cpm = as.vector(t(a[AGE_GENES, , drop = FALSE])), stringsAsFactors = FALSE),
    data.frame(gene = rep(AGE_GENES, each = sum(male)),
      contrast = "Gonadectomy (males)",
      group = rep(c(m_s_v = "Sham", m_g_v = "GDX")[as.character(grp[male])],
        times = length(AGE_GENES)),
      log2_cpm = as.vector(t(b[AGE_GENES, male, drop = FALSE])), stringsAsFactors = FALSE))
}

AGE_LEVELS <- c("Ovaries", "Testes", "Sham", "GDX")
AGE_COLOURS <- c(Ovaries = FEMALE, Testes = MALE, Sham = MALE, GDX = GONADLESS)
AGE_CONTRASTS <- c("Four Core Genotypes", "Gonadectomy (males)")

## The sub-row is named once, down the right-hand edge, and its two groups are named with it as
## coloured words - the house key, rather than a legend box or an x axis crowded at 45 degrees.
age_word <- function(label, colour) sprintf("<span style='color:%s'>**%s**</span>", colour, label)
AGE_STRIPS <- stats::setNames(c(
  paste0("Four Core Genotypes<br>", age_word("Ovaries", FEMALE), "  ", age_word("Testes", MALE)),
  paste0("Gonadectomy, males<br>", age_word("Sham", MALE), "  ", age_word("GDX", GONADLESS))),
  AGE_CONTRASTS)

## The two BH q-values a gene carries, from the fits Workflow 26 builds. Both are adjusted over
## every expressed gene, not over a panel, so neither depends on which enzymes are listed.
age_q <- function(fits) {
  q <- data.frame(gene = rep(AGE_GENES, 2L),
    contrast = rep(AGE_CONTRASTS, each = length(AGE_GENES)),
    q = c(fits$sex$adj.P.Val[match(AGE_GENES, rownames(fits$sex))],
          fits$gdx$adj.P.Val[match(AGE_GENES, rownames(fits$gdx))]),
    t = c(fits$sex$t[match(AGE_GENES, rownames(fits$sex))],
          fits$gdx$t[match(AGE_GENES, rownames(fits$gdx))]), stringsAsFactors = FALSE)
  stopifnot("A Figure 3C gene has no fitted contrast" = !anyNA(q$q))
  q
}

## ---------------------------------------------------------------------
## ONE y AXIS, NOT FOUR. The four genes sit three log2 units apart in absolute expression
## (Elovl1 near 3, Cers6 near 8), so an absolute axis has to be given to each gene separately,
## and four axes of their own eat so much of a 140 pt page that each gene is left an 18 pt
## column to spread 43 mice in. Every mouse is therefore drawn against the mean of its own
## sub-row's REFERENCE group - ovaries in the Four Core Genotypes, sham in the gonadectomy
## cohort - which puts all eight strips on one axis in log2 units and lets a reader compare the
## size of the gonadal difference with the size of the gonadectomy shift directly.
## Nothing is rescaled: the quantity drawn is still the mouse's log2 CPM, only its origin moved.
AGE_REFERENCE <- c("Four Core Genotypes" = "Ovaries", "Gonadectomy (males)" = "Sham")

age_relative <- function(points) {
  key <- paste(points$gene, points$contrast)
  ref <- points$group == AGE_REFERENCE[points$contrast]
  means <- tapply(points$log2_cpm[ref], key[ref], mean)
  stopifnot("A Figure 3C gene and contrast has no reference group" =
    all(unique(key) %in% names(means)))
  points$reference_log2_cpm <- unname(means[key])
  points$relative_log2 <- points$log2_cpm - points$reference_log2_cpm
  points
}

age_plot <- function(points, q) {
  d <- age_relative(points)
  d$group <- factor(d$group, levels = AGE_LEVELS)
  d$gene <- factor(d$gene, levels = AGE_GENES)
  d$contrast <- factor(d$contrast, levels = AGE_CONTRASTS)
  stars <- q[q$q < AGE_FDR, ]
  stars$gene <- factor(stars$gene, levels = AGE_GENES)
  stars$contrast <- factor(stars$contrast, levels = AGE_CONTRASTS)
  n <- table(d$contrast, d$group, d$gene)
  stopifnot(
    "Figure 3C no longer draws 21 ovary and 22 testis mice in every gene's column" =
      all(n["Four Core Genotypes", "Ovaries", ] == 21L) &&
      all(n["Four Core Genotypes", "Testes", ] == 22L),
    "Figure 3C no longer draws 6 sham and 5 gonadectomised males in every gene's column" =
      all(n["Gonadectomy (males)", "Sham", ] == 6L) &&
      all(n["Gonadectomy (males)", "GDX", ] == 5L),
    "a reference group of Figure 3C does not sit on zero" =
      all(abs(tapply(d$relative_log2[d$group %in% AGE_REFERENCE],
        paste(d$gene, d$contrast)[d$group %in% AGE_REFERENCE], mean)) < 1e-9),
    "a gene name of Figure 3C is wider than the column it heads and the gap beside it" =
      max(vapply(AGE_GENES, msp_width_pt, 0, size = 7, face = "bold.italic")) <
        (AGE_W - 46) / length(AGE_GENES) + AGE_COLUMN_GAP_PT)
  span <- range(d$relative_log2)
  head <- diff(span) * .14
  stars$y <- span[2L] + head * .55
  ggplot(d, aes(group, relative_log2, colour = group)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = msp_linewidth(.3), colour = "grey56",
      linetype = "22") +
    ggplot2::geom_point(size = 1.2, position = ggplot2::position_jitter(width = .2, height = 0,
      seed = 3103L)) +
    ggplot2::stat_summary(fun.min = mean, fun.max = mean, geom = "errorbar", width = .78,
      colour = "black", linewidth = msp_linewidth(.6)) +
    ggplot2::geom_text(data = stars, inherit.aes = FALSE,
      aes(x = 1.5, y = y, label = "*"), size = 8, size.unit = "pt", colour = "black",
      family = manuscript_panel_font) +
    ggplot2::scale_colour_manual(values = AGE_COLOURS, guide = "none", drop = FALSE) +
    ggplot2::scale_y_continuous(n.breaks = 5, labels = msp_minus) +
    ggplot2::coord_cartesian(ylim = c(span[1L] - head * .5, span[2L] + head), clip = "off") +
    ggplot2::facet_grid(rows = ggplot2::vars(contrast), cols = ggplot2::vars(gene),
      scales = "free_x", space = "free_x",
      labeller = ggplot2::labeller(contrast = ggplot2::as_labeller(AGE_STRIPS))) +
    ggplot2::labs(x = NULL,
      y = "**Hepatocyte** expression (log<sub>2</sub>,<br>against ovaries / sham)") +
    msp_theme(8) + msp_markdown_titles("y") +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_text(size = 7, face = "bold.italic", colour = "black",
        margin = ggplot2::margin(0, 0, 2, 0, "pt")),
      strip.text.y = ggtext::element_markdown(size = 7, colour = "black", lineheight = 1.1,
        angle = -90, margin = ggplot2::margin(0, 0, 0, 2, "pt")),
      ## No x axis: the two groups of a strip are named by the coloured words down the right-hand
      ## edge, so a line, a tick and a label under each would say nothing the key does not.
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(),
      ## A gene name is wider than the column it heads; the names are kept clear of each other by
      ## panel.spacing.x and age_plot() asserts it, so the strip must not clip them.
      strip.clip = "off",
      axis.text.y = ggplot2::element_text(size = 7),
      panel.spacing.x = grid::unit(AGE_COLUMN_GAP_PT, "pt"),
      panel.spacing.y = grid::unit(8, "pt"),
      plot.margin = ggplot2::margin(3, 4, 4, 3, "pt"))
}

age_run <- function(args = commandArgs(TRUE)) {
  if (length(args) > 1L || (length(args) == 1L && !startsWith(args, "--output=")))
    stop("Usage: arm_gene_expression_panel.R [--output=DIRECTORY]", call. = FALSE)
  output <- if (length(args)) sub("^--output=", "", args) else "results/figure_panels/Figure3"
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  source("scripts/workflows/26_enzyme_panel.R")
  fits <- ep_fits()
  points <- age_points()
  q <- age_q(fits)
  print(q, row.names = FALSE, digits = 3)
  plot <- age_plot(points, q)
  manuscript_panel_graphics(plot, file.path(output, "Figure3C"),
    msp_page_mm(AGE_W), msp_page_mm(AGE_H))
  ## The source data does NOT go beside the panel: every other panel's values live under
  ## results/current, and a CSV in the panel shelf is read as a canonical panel of its own.
  source_dir <- if (length(args)) output else AGE_SOURCE_DIR
  dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(merge(points, q[c("gene", "contrast", "q", "t")],
      by = c("gene", "contrast"), all.x = TRUE),
    file.path(source_dir, "Figure3C_source_data.csv"), row.names = FALSE)
  message(sprintf("Figure3C  %d x %d pt", AGE_W, AGE_H))
}

if (sys.nframe() == 0L) age_run()
