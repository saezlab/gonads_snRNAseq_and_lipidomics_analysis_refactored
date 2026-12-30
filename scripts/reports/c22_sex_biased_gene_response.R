#!/usr/bin/env Rscript
# Figure 4K: does the C22:0 ceramide response look like the male programme?
#
# Figure 4J shows that one applied chain, C22:0, changed 1,749 genes while the others changed
# none, and that C22:0 is the one male-biased chain of the FCG liver lipidome. This panel asks the
# obvious next question - whether the genes it moved are the genes gonadal sex moves, and in the
# same direction - and answers it twice: in examples a reader can check, and in a statistic over
# the whole set.
#
# THE PANEL draws twelve genes, six male-biased and six female-biased, each as a log2 ratio with
# every replicate shown:
#   * above, one point per FCG mouse with testes, against the mean of the mice with ovaries
#     (hepatocyte pseudobulk CPM, 43 mice);
#   * below, one point per replicate block of the CSB335 treatment, the C22:0 well over the
#     vehicle well of the SAME block, so the pairing the limma fit uses is the pairing drawn.
# The black tick is the mean. James asked for this shape on 30 December 2026: "i like the
# male-like point, but no bars, individual genes and replicates pls", then "make it horizontal
# instead of vertical with genes along the bottom; show ratio (m/f or c22/ctrl) to save space,
# and then show more genes".
#
# The twelve are EXAMPLES, and the selection is part of what the legend must say: of the genes
# that are both sex-biased in FCG hepatocytes and changed by C22:0, those moved the same way by
# both, ranked by the two effect sizes together. Picking them that way cannot test anything, which
# is why the script also computes the statistic below and writes it out.
#
# THE STATISTIC tests the direction over all 569 genes that pass both filters, by shuffling the
# treatment labels WITHIN replicate blocks - the only exchangeability the design allows - and
# re-choosing the gene set inside every shuffle, so the selection is tested too, not assumed.
# Three statistics are computed on the same 5,000 shuffles:
#   up_minus_down  the male-biased share among the genes C22:0 raised minus the share among those
#                  it lowered: 81% against 59%, a difference of 22 points, p = 0.06 two-sided;
#   rho            Spearman correlation of the C22:0 effect with the gonadal sex effect, 0.17,
#                  p = 0.07;
#   concordant     the share of genes moved in their own sex-biased direction, 58% against 50%
#                  expected, p = 0.18.
# The first is the one to quote, and to quote as suggestive. A Fisher test of the same table gives
# p = 8e-09 and is wrong here: genes within a transcriptome are not independent, which is exactly
# what shuffling the labels keeps and what the Fisher test throws away.
#
# Observed values come from the saved limma fit (Table S21), the null from unweighted fits of the
# same design to the same counts; the two agree to r = 0.998 gene by gene, and only the null needs
# re-fitting 5,000 times.
#
# Inputs, all tracked except the FCG pseudobulk object, which is too large to track and lives in
# misc/data beside the objects the other figure scripts read:
#   results/current/03_.../supplementary_tables/TableS21_csb335_...csv   CSB335 limma vs vehicle
#   results/current/02_.../pseudobulk/ttop_full_long.csv                 FCG hepatocyte sex effect
#   ../misc/data/fcg_sci/fcg_pseudobulks.rds                             43 FCG mice, per mouse
#   ../misc/data/figure_source_data/salmon.merged...csb335.tsv           CSB335 counts, 28 wells
#   ../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv
#
# Run:
#   Rscript scripts/reports/c22_sex_biased_gene_response.R [--output=DIRECTORY] [--shuffles=N]

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/reports/saved_panels_common.R")
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(limma); library(edgeR)
})

C22K_PAGE_PT <- c(170, 190)
C22K_N_PER_SIDE <- 6L
C22K_TABLES <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "in_vitro_validation/chain_specificity/tables")
C22K_RNA <- file.path("results/current/03_gonadal_sex_biased_regulatory_circuitry",
  "supplementary_tables/TableS21_csb335_ceramide_SM_LPS_treatments_limma_vs_VO.csv")
C22K_FCG <- file.path("results/current/02_gonadal_sex_and_hepatocyte_gene_expression",
  "pseudobulk/ttop_full_long.csv")
C22K_COUNTS <- "../misc/data/figure_source_data/salmon.merged.gene_counts_length_scaled_csb335.tsv"
C22K_SAMPLES <- "../misc/data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv"
C22K_PSEUDOBULK <- "../misc/data/fcg_sci/fcg_pseudobulks.rds"

## ---- the two saved fits, joined gene by gene --------------------------------

c22k_effects <- function() {
  rna <- utils::read.csv(C22K_RNA, stringsAsFactors = FALSE)
  c22 <- subset(rna, contrast == "C22-Cer" & !is.na(gene_name) & gene_name != "")
  c22 <- c22[!duplicated(c22$gene_name), ]
  fcg <- utils::read.csv(C22K_FCG, stringsAsFactors = FALSE)
  fcg <- fcg[fcg$contrast == "Testes vs Ovaries" & fcg$cell_type == "Hepatocytes", ]
  stopifnot("The FCG hepatocyte fit lists a gene twice" = !anyDuplicated(fcg$gene))
  at <- match(c22$gene_name, fcg$gene)
  out <- data.frame(gene = c22$gene_name, gene_id = c22$gene_id,
    c22_log2fc = c22$logFC, c22_fdr = c22$adj.P.Val,
    sex_log2fc = fcg$logFC[at], sex_fdr = fcg$adj.P.Val[at], stringsAsFactors = FALSE)
  out[!is.na(out$sex_log2fc), ]
}

# The genes the statistic is computed over: sex-biased in FCG hepatocytes AND changed by C22:0.
c22k_responsive <- function(effects) effects[effects$c22_fdr < .05 & effects$sex_fdr < .05, ]

# The twelve drawn genes. Predicted gene models (Gm..., ...Rik) are left out: they would be
# unreadable as axis labels and say nothing to a reader.
c22k_examples <- function(effects, n = C22K_N_PER_SIDE) {
  q <- c22k_responsive(effects)
  q <- q[sign(q$sex_log2fc) == sign(q$c22_log2fc) & !grepl("^Gm[0-9]|Rik$", q$gene), ]
  pick <- function(side) {
    side$rank <- rank(-abs(side$sex_log2fc)) + rank(-abs(side$c22_log2fc))
    head(side[order(side$rank), ], n)
  }
  rbind(pick(q[q$sex_log2fc > 0, ]), pick(q[q$sex_log2fc < 0, ]))
}

## ---- the drawn replicates ---------------------------------------------------

# One row per hepatocyte pseudobulk of the named genes. The object is read once.
c22k_fcg_cpm <- function(genes) {
  stopifnot("Missing cohort object" = file.exists(C22K_PSEUDOBULK))
  object <- readRDS(C22K_PSEUDOBULK)
  meta <- object@meta.data[object@meta.data$cell_type == "Hepatocytes", , drop = FALSE]
  counts <- as.matrix(SeuratObject::LayerData(object, assay = "RNA", layer = "counts"))[,
    rownames(meta), drop = FALSE]
  rm(object)
  stopifnot("A drawn gene is missing from the FCG pseudobulks" = all(genes %in% rownames(counts)),
    all(colSums(counts) > 0))
  do.call(rbind, lapply(genes, function(gene) data.frame(gene = gene, sample = meta$sample_name,
    gonad = meta$gonadal_type, cpm = 1e6 * counts[gene, ] / colSums(counts), row.names = NULL,
    stringsAsFactors = FALSE)))
}

# The CSB335 wells, TMM-normalised log2 CPM, with the treatment and block of each well.
c22k_csb335 <- function() {
  x <- utils::read.delim(C22K_COUNTS, skip = 1L, check.names = FALSE, stringsAsFactors = FALSE)
  samples <- utils::read.csv(C22K_SAMPLES, stringsAsFactors = FALSE)
  y <- DGEList(as.matrix(x[, -(1:2)]), genes = x[, 1:2])
  well <- as.integer(sub("CSB335_", "", colnames(y)))
  samples <- samples[match(well, samples$csb335_well), ]
  stopifnot("A CSB335 column is not in the sample sheet" = !anyNA(samples$treatment),
    "The CSB335 design is no longer one well per treatment per block" =
      all(table(samples$treatment, samples$replicate_block) == 1L))
  treatment <- factor(samples$treatment)
  y <- calcNormFactors(y[filterByExpr(y, group = treatment), , keep.lib.sizes = FALSE])
  list(y = y, treatment = treatment, block = factor(samples$replicate_block))
}

## ---- the statistic ----------------------------------------------------------

# Moderated t of C22:0 against vehicle, by ordinary least squares on log2 CPM with a block term:
# the same design as the saved fit, fast enough to run thousands of times. Unweighted t agrees
# with the saved voom fit at r = 0.998, which is asserted once against the saved table below.
c22k_t <- function(expression, treatment, block) {
  design <- model.matrix(~ 0 + treatment + block)
  colnames(design) <- make.names(colnames(design))
  inverse <- chol2inv(chol(crossprod(design)))
  coefficients <- expression %*% design %*% inverse
  contrast <- numeric(ncol(design))
  contrast[colnames(design) == "treatmentC22.Cer"] <- 1
  contrast[colnames(design) == "treatmentVO"] <- -1
  residual <- expression - coefficients %*% t(design)
  variance <- rowSums(residual^2) / (ncol(expression) - ncol(design))
  posterior <- squeezeVar(variance, ncol(expression) - ncol(design))$var.post
  drop(coefficients %*% contrast) / sqrt(posterior * drop(t(contrast) %*% inverse %*% contrast))
}

c22k_permutation <- function(effects, shuffles = 5000L, seed = 1L) {
  fit <- c22k_csb335()
  expression <- cpm(fit$y, log = TRUE)
  observed_t <- c22k_t(expression, fit$treatment, fit$block)
  saved <- utils::read.csv(C22K_RNA, stringsAsFactors = FALSE)
  saved <- subset(saved, contrast == "C22-Cer")
  agreement <- stats::cor(observed_t, saved$t[match(fit$y$genes$gene_id, saved$gene_id)],
    use = "complete.obs")
  stopifnot("The unweighted fit no longer reproduces the saved C22:0 fit" = agreement > .99)

  sex <- effects$sex_log2fc[match(fit$y$genes$gene_name, effects$gene)]
  sex_fdr <- effects$sex_fdr[match(fit$y$genes$gene_name, effects$gene)]
  keep <- !is.na(sex) & sex_fdr < .05 & !duplicated(fit$y$genes$gene_name)
  expression <- expression[keep, ]
  sex <- sex[keep]
  n <- nrow(c22k_responsive(effects))   # as many genes as pass both filters in the real data
  stopifnot(n > 0, n <= length(sex))

  statistics <- function(t) {
    top <- order(-abs(t))[seq_len(n)]
    effect <- t[top]
    is_male <- sex[top] > 0
    c(up_minus_down = mean(is_male[effect > 0]) - mean(is_male[effect < 0]),
      rho = stats::cor(effect, sex[top], method = "spearman"),
      concordant = mean((effect > 0) == is_male))
  }
  observed <- statistics(c22k_t(expression, fit$treatment, fit$block))

  set.seed(seed)
  null <- vapply(seq_len(shuffles), function(i) {
    label <- fit$treatment
    for (b in levels(fit$block)) {
      label[fit$block == b] <- sample(fit$treatment[fit$block == b])
    }
    statistics(c22k_t(expression, label, fit$block))
  }, numeric(3L))

  data.frame(statistic = names(observed), observed = unname(observed),
    null_mean = apply(null, 1L, mean), null_sd = apply(null, 1L, stats::sd),
    p_one_sided = (1 + rowSums(null >= observed)) / (shuffles + 1),
    p_two_sided = (1 + rowSums(abs(null - apply(null, 1L, mean)) >=
      abs(observed - apply(null, 1L, mean)))) / (shuffles + 1),
    shuffles = shuffles, n_genes = n, row.names = NULL)
}

## ---- the panel --------------------------------------------------------------

# The two sex symbols of the upper y title. Arial Bold carries the same hairline symbols as Arial,
# 0.25 pt thick at this size, so beside bold words they never look bold. They are drawn instead,
# from the outlines of Arial's own symbols (2,048 units to the em, 9.5 pt type), with the outer
# extents of each symbol kept and its line thickened inwards to the stem of the bold F of "FCG",
# 296 units at 8 pt = 1.16 pt. along is the position of the symbol's origin along the title, in
# points from the middle of the plot; the title's baseline is 23.89 pt left of the y axis. Both are
# where ggtext sets the glyphs, which stay in the title in a transparent colour to hold their room.
C22K_SYMBOL_STEM_PT <- 296 / 2048 * 8
C22K_TITLE_BASELINE_PT <- -23.89
C22K_SYMBOL_ALONG_PT <- c(male = -2.68, female = 16.89)
c22k_symbol <- function(sex, colour) {
  em <- 9.5 / 2048
  half <- C22K_SYMBOL_STEM_PT / em / 2
  radius <- 523.5 - half
  if (sex == "male") {
    ring <- c(634.5, 261.5)
    tip <- c(1157, 1441)             # of the centre line; the mitred corner ends on the glyph's own tip
    reach <- (tip - ring) / sqrt(sum((tip - ring)^2)) * radius + ring
    strokes <- data.frame(x = c(reach[1L], tip[1L], 652, tip[1L], 1292), id = c(1, 1, 2, 2, 2),
      y = c(reach[2L], tip[2L], 1215, tip[2L], 954))
  } else {
    ring <- c(767.5, 983.5)
    strokes <- data.frame(x = c(767, 767, 277, 1255), y = c(ring[2L] - radius, -439, 29.5, 29.5),
      id = c(1, 1, 2, 2))
  }
  # The title reads upwards: along the line is up the page, and up from the baseline is to the left.
  X <- function(y) grid::unit(C22K_TITLE_BASELINE_PT - y * em, "bigpts")
  Y <- function(x) grid::unit(.5, "npc") + grid::unit(C22K_SYMBOL_ALONG_PT[[sex]] + x * em, "bigpts")
  gp <- grid::gpar(col = colour, fill = NA, lwd = C22K_SYMBOL_STEM_PT * 96 / 72, lineend = "butt",
    linejoin = "mitre")
  ggplot2::annotation_custom(grid::grobTree(
    grid::circleGrob(X(ring[2L]), Y(ring[1L]), grid::unit(radius * em, "bigpts"), gp = gp),
    grid::polylineGrob(X(strokes$y), Y(strokes$x), id = strokes$id, gp = gp)))
}

c22k_panel <- function(effects = c22k_effects()) {
  genes <- c22k_examples(effects)
  gonadal <- get_color_palette("gonadal")
  MALE <- gonadal[["Testes"]]; FEMALE <- gonadal[["Ovaries"]]

  mice <- c22k_fcg_cpm(genes$gene)
  stopifnot("The FCG pseudobulks are no longer 43 mice" = nrow(mice) == 43L * nrow(genes))
  mice$log2_cpm <- log2(mice$cpm + 1)
  ovaries <- tapply(mice$log2_cpm[mice$gonad == "Ovaries"], mice$gene[mice$gonad == "Ovaries"], mean)
  in_vivo <- mice[mice$gonad == "Testes", ]
  in_vivo$ratio <- in_vivo$log2_cpm - as.numeric(ovaries[in_vivo$gene])

  fit <- c22k_csb335()
  expression <- cpm(fit$y, log = TRUE)[match(genes$gene_id, fit$y$genes$gene_id), ]
  stopifnot("A drawn gene is missing from the CSB335 counts" = !anyNA(expression[, 1L]))
  in_vitro <- do.call(rbind, lapply(levels(fit$block), function(b) data.frame(gene = genes$gene,
    block = b, ratio = expression[, fit$treatment == "C22-Cer" & fit$block == b] -
      expression[, fit$treatment == "VO" & fit$block == b], row.names = NULL)))

  drawn <- rbind(data.frame(gene = in_vivo$gene, side = "a", replicate = in_vivo$sample,
      ratio = in_vivo$ratio),
    data.frame(gene = in_vitro$gene, side = "b", replicate = in_vitro$block,
      ratio = in_vitro$ratio))
  means <- stats::aggregate(ratio ~ gene + side, drawn, mean)
  wide <- stats::xtabs(ratio ~ gene + side, means)
  stopifnot("A gene's mean ratio disagrees with its fitted direction" =
    all(sign(wide[genes$gene, ]) == sign(genes$sex_log2fc)))

  male_side <- genes$gene[genes$sex_log2fc > 0]
  female_side <- genes$gene[genes$sex_log2fc < 0]
  order_in <- c(male_side[order(-wide[male_side, "a"])], female_side[order(-wide[female_side, "a"])])
  # A gap between the two halves, so the colours read as two groups rather than one run.
  place <- function(gene) match(gene, order_in) +
    ifelse(match(gene, order_in) > C22K_N_PER_SIDE, .8, 0)
  is_male <- function(gene) genes$sex_log2fc[match(gene, genes$gene)] > 0
  limits <- c(.3, 2 * C22K_N_PER_SIDE + 1.3)

  block_plot <- function(side, title, breaks, labelled) {
    points <- drawn[drawn$side == side, ]
    bars <- means[means$side == side, ]
    stopifnot("A drawn point lies outside its axis" =
      all(points$ratio > min(breaks) - 2 & points$ratio < max(breaks) + 2))
    ggplot(points, aes(place(gene), ratio)) +
      geom_hline(yintercept = 0, linewidth = msp_pt_to_linewidth(.5), linetype = "dashed") +
      geom_point(aes(colour = is_male(gene)), shape = 16, size = if (side == "a") .6 else .9) +
      geom_segment(data = bars, aes(x = place(gene) - .36, xend = place(gene) + .36, yend = ratio),
        colour = "black", linewidth = msp_pt_to_linewidth(.9)) +
      scale_colour_manual(values = c("TRUE" = MALE, "FALSE" = FEMALE), guide = "none") +
      scale_x_continuous(breaks = place(order_in), limits = limits, expand = expansion(0),
        labels = if (labelled) sprintf("<i style='color:%s'>%s</i>",
          ifelse(is_male(order_in), MALE, FEMALE), order_in) else NULL) +
      scale_y_continuous(breaks = breaks, labels = function(v) sub("-", "\u2212", v)) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = title) + msp_theme() + msp_markdown_titles("y") +
      theme(axis.text.x = if (labelled)
          ggtext::element_markdown(angle = 90, hjust = 1, vjust = .5) else element_blank(),
        plot.margin = margin(1.6, 1.5, .8, 1, "mm"))
  }

  plot <- (block_plot("a", paste0("<b>FCG</b> <b style='color:#FFFFFF00;font-size:9.5pt'>\u2642</b>",
      " vs <b style='color:#FFFFFF00;font-size:9.5pt'>\u2640</b><br>(log2 ratio)"),
      c(-6, -3, 0, 3), FALSE) + c22k_symbol("male", MALE) + c22k_symbol("female", FEMALE)) /
    block_plot("b", "**C22** vs **Ctrl**<br>(log2 ratio)", c(-1, 0, 1), TRUE)

  msp_panel(plot, list(genes = genes, points = drawn, means = means),
    C22K_PAGE_PT[[1L]] / 72 * 25.4, C22K_PAGE_PT[[2L]] / 72 * 25.4)
}

## ---- run --------------------------------------------------------------------

c22k_run <- function(args = commandArgs(TRUE)) {
  keys <- sub("=.*$", "", sub("^--", "", args))
  if (length(args) && (any(!grepl("^--(output|shuffles)=.+$", args)) || anyDuplicated(keys)))
    stop("Usage: c22_sex_biased_gene_response.R [--output=DIRECTORY] [--shuffles=N]", call. = FALSE)
  options <- as.list(stats::setNames(sub("^[^=]*=", "", args), keys))
  output <- if (is.null(options$output)) "results/figure_panels/Figure4" else options$output
  shuffles <- if (is.null(options$shuffles)) 5000L else as.integer(options$shuffles)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  effects <- c22k_effects()
  panel <- c22k_panel(effects)
  manuscript_panel_graphics(panel$plot, file.path(output, "Figure4K"), panel$width, panel$height,
    "transparent")

  responsive <- c22k_responsive(effects)
  dir.create(C22K_TABLES, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(panel$data$genes, file.path(C22K_TABLES, "c22_sex_biased_gene_examples.csv"),
    row.names = FALSE)
  utils::write.csv(panel$data$points, file.path(C22K_TABLES, "c22_sex_biased_gene_points.csv"),
    row.names = FALSE)
  permutation <- c22k_permutation(effects, shuffles)
  utils::write.csv(permutation, file.path(C22K_TABLES, "c22_sex_biased_direction_permutation.csv"),
    row.names = FALSE)

  raised <- responsive$sex_log2fc[responsive$c22_log2fc > 0] > 0
  lowered <- responsive$sex_log2fc[responsive$c22_log2fc < 0] > 0
  message(sprintf(paste("Figure4K  %d sex-biased genes changed by C22:0; male-biased share %.1f%%",
    "of those raised (n = %d) against %.1f%% of those lowered (n = %d)"),
    nrow(responsive), 100 * mean(raised), length(raised), 100 * mean(lowered), length(lowered)))
  print(permutation)
  invisible(panel)
}

if (sys.nframe() == 0L) c22k_run()
