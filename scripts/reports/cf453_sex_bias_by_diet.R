#!/usr/bin/env Rscript
# Figure 6J and Figure S24C: do sex differences grow or shrink on Western diet, and does body weight explain them?
#
# 6J, left. Genes and lipids that are gonadal sex-biased in the FCG cohort (BH q <= 0.05) are measured in CF453.
#   Gonadal sex difference = half the gap between the mean male-minus-female log2 difference of the FCG male-biased
#   features and that of the FCG female-biased features. A shift of all features towards one sex cancels out.
#   The features are chosen in another cohort, so regression to the mean cannot produce a diet difference.
#   Interval: 95% percentile bootstrap over mice within sex and diet. Test of SD against WD: diet labels permuted
#   within sex (two-sided). Genes: whole-hepatocyte pseudobulk counts, TMM log2 CPM. Lipids: log2 abundance.
# 6J, right. Lipids that differ between the sexes on each diet (Workflow 15 contrasts sex_SD and sex_WD, q <= 0.05).
# S24C. The Workflow 14 lipid model with body weight added. Body weight is partly a result of the diet, so this is a
#   sensitivity check and not a better estimate.
#
# Usage: Rscript scripts/reports/cf453_sex_bias_by_diet.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/support_functions.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/wdsd_intake.R")
source("scripts/core/pseudobulk_csv.R")

sbd_paths <- function() c(
  genes = "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/tables/sex_biased_genes_gonadectomy.csv",
  fcg_lipids = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/gonade_type_ttop.csv",
  lipids = analysis_current("cf453_direct_diet/tables/lipid_results.csv"),
  phenotype = "data/cohorts/cf453/Mouse_phenotypes.csv",
  hepatocytes = analysis_path("wdsd_hepatocytes_transport"))

# direction is +1 for features that are male-biased in FCG and -1 for female-biased ones.
sbd_difference <- function(x, direction, male, western, mice = seq_len(ncol(x))) {
  one_diet <- function(diet) {
    use <- mice[western[mice] == diet]
    effect <- rowMeans(x[, use[male[use]], drop = FALSE]) - rowMeans(x[, use[!male[use]], drop = FALSE])
    (mean(effect[direction > 0]) - mean(effect[direction < 0])) / 2
  }
  c(SD = one_diet(FALSE), WD = one_diet(TRUE))
}

sbd_test <- function(x, direction, male, western, draws = 4999L, seed = 1L) {
  observed <- sbd_difference(x, direction, male, western)
  set.seed(seed)
  permuted <- replicate(draws, {
    w <- western
    for (s in c(TRUE, FALSE)) w[male == s] <- sample(w[male == s])
    diff(sbd_difference(x, direction, male, w))
  })
  groups <- split(seq_along(male), paste(male, western))
  boot <- replicate(draws, sbd_difference(x, direction, male, western,
    unlist(lapply(groups, sample, replace = TRUE))))
  interval <- function(v) unname(stats::quantile(v, c(.025, .975)))
  data.frame(diet = c("SD", "WD"), features = nrow(x), male_biased = sum(direction > 0), estimate = unname(observed),
    low = c(interval(boot[1, ])[1], interval(boot[2, ])[1]), high = c(interval(boot[1, ])[2], interval(boot[2, ])[2]),
    change = unname(diff(observed)), change_low = interval(boot[2, ] - boot[1, ])[1],
    change_high = interval(boot[2, ] - boot[1, ])[2], change_percent = unname(100 * (observed[2] / observed[1] - 1)),
    p_permutation = (1 + sum(abs(permuted) >= abs(diff(observed)))) / (draws + 1))
}

sbd_analysis <- function(paths) {
  input <- suppressMessages(wp2_load_inputs())
  mice <- input$metadata
  male <- mice$sex == "male"
  western <- mice$diet == "WD"
  stopifnot(nrow(mice) == 28L, all(table(male, western) == 7L))
  ledger <- input$lipid_ledger
  lipid <- input$lipid[rownames(input$lipid) %in% ledger$feature_id[ledger$keep_qc30], mice$mouse_id]
  counts <- as.matrix(pb_read(paths[["hepatocytes"]])$layers$counts)
  colnames(counts) <- sub("_.*", "", colnames(counts))
  counts <- counts[, mice$mouse_id]
  expression <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE, prior.count = 2)

  fcg_genes <- utils::read.csv(paths[["genes"]])
  fcg_genes <- fcg_genes[fcg_genes$sex_FDR <= .05 & fcg_genes$gene %in% rownames(counts), ]
  fcg_genes <- fcg_genes[rowSums(counts[fcg_genes$gene, ] > 0) >= 14L, ]
  tests <- utils::read.csv(paths[["lipids"]])
  contrast <- function(name) {
    d <- tests[tests$contrast == name, ]
    d[match(rownames(lipid), d$lipid), ]
  }
  sd <- contrast("sex_SD"); wd <- contrast("sex_WD"); interaction <- contrast("sex_diet")
  stopifnot(nrow(lipid) == 1129L, identical(sd$lipid, rownames(lipid)), identical(wd$lipid, rownames(lipid)))
  fcg_lipids <- utils::read.csv(paths[["fcg_lipids"]])
  at <- match(sd$lipid_label, fcg_lipids$ID)
  use <- which(!is.na(at) & fcg_lipids$adj.P.Val[at] <= .05)
  stopifnot(!anyDuplicated(at[use]))

  gene_direction <- sign(fcg_genes$sex_logFC)
  lipid_direction <- sign(fcg_lipids$logFC[at[use]])
  strong <- abs(fcg_genes$sex_t) > 4
  no_tg <- sd$lipid_class[use] != "TG"
  main <- rbind(
    cbind(set = "Genes", sbd_test(expression[fcg_genes$gene, ], gene_direction, male, western)),
    cbind(set = "Lipids", sbd_test(lipid[use, ], lipid_direction, male, western)))
  one_side <- function(name, x, direction, side) {
    keep <- direction == side
    effect <- function(d) mean(rowMeans(x[keep, western == d & male]) - rowMeans(x[keep, western == d & !male]))
    data.frame(set = name, fcg_bias = if (side > 0) "male" else "female", features = sum(keep),
      male_minus_female_SD = effect(FALSE), male_minus_female_WD = effect(TRUE))
  }
  by_side <- rbind(one_side("Genes", expression[fcg_genes$gene, ], gene_direction, 1),
    one_side("Genes", expression[fcg_genes$gene, ], gene_direction, -1),
    one_side("Lipids", lipid[use, ], lipid_direction, 1), one_side("Lipids", lipid[use, ], lipid_direction, -1))
  sensitivity <- rbind(
    cbind(set = "Genes, FCG |t| > 4", sbd_test(expression[fcg_genes$gene[strong], ], gene_direction[strong], male, western)),
    cbind(set = "Genes, log-normalised", sbd_test(as.matrix(input$rna_hepatocytes_data)[fcg_genes$gene, mice$mouse_id],
      gene_direction, male, western)),
    cbind(set = "Lipids without triglycerides", sbd_test(lipid[use[no_tg], ], lipid_direction[no_tg], male, western)))

  on <- data.frame(SD = sd$q <= .05, WD = wd$q <= .05)
  counts_by_diet <- data.frame(diet = c("SD", "SD", "WD", "WD"), type = c("both", "one", "both", "one"),
    lipids = c(sum(on$SD & on$WD), sum(on$SD & !on$WD), sum(on$SD & on$WD), sum(!on$SD & on$WD)))
  significant <- interaction$q <= .05
  pattern <- ifelse(on$SD & on$WD, ifelse(sign(sd$effect) != sign(wd$effect), "reversed",
    ifelse(abs(wd$effect) > abs(sd$effect), "larger on WD", "smaller on WD")),
    ifelse(on$WD, "sex difference on WD only", ifelse(on$SD, "sex difference on SD only", "neither diet")))
  patterns <- as.data.frame(table(pattern = pattern[significant]), responseName = "lipids")

  phenotype <- utils::read.csv(paths[["phenotype"]], check.names = FALSE)
  weight <- as.numeric(phenotype[["Body weight (g)"]])[match(mice$mouse_id, phenotype[[1L]])]
  stopifnot(!anyNA(weight))
  design <- cbind(intercept = 1, male = male, western = western, interaction = male * western)
  fit <- function(x) limma::topTable(limma::eBayes(limma::lmFit(lipid, x)), coef = "interaction", number = Inf, sort.by = "none")
  plain <- fit(design); adjusted <- fit(cbind(design, weight = weight - mean(weight)))
  stopifnot(max(abs(plain$logFC - interaction$effect)) < 1e-8, max(abs(plain$adj.P.Val - interaction$q)) < 1e-8)
  body_weight <- data.frame(lipid = sd$lipid, lipid_label = sd$lipid_label, effect = plain$logFC, q = plain$adj.P.Val,
    effect_adjusted = adjusted$logFC, q_adjusted = adjusted$adj.P.Val)
  s <- body_weight[significant, ]
  weight_summary <- data.frame(measure = c("interaction_lipids", "interaction_lipids_weight_adjusted", "in_both",
    "same_direction_after_adjustment", "median_share_of_effect_kept"),
    value = c(nrow(s), sum(body_weight$q_adjusted <= .05), sum(s$q_adjusted <= .05),
      sum(sign(s$effect) == sign(s$effect_adjusted)), stats::median(s$effect_adjusted / s$effect)))
  list(main = main, by_side = by_side, sensitivity = sensitivity, sex_biased_lipids = counts_by_diet,
    interaction_patterns = patterns, body_weight = body_weight, body_weight_summary = weight_summary)
}

sbd_panel_6j <- function(result) {
  p_label <- function(p) sprintf("italic(p) == '%s'", if (p < .001) "<0.001" else formatC(p, digits = 2, format = "g", flag = "#"))
  main <- result$main
  main$diet <- factor(main$diet, levels = c("SD", "WD"))
  labels <- unique(main[c("set", "features", "p_permutation")])
  strip <- stats::setNames(sprintf("%s\n(n = %s)", labels$set, format(labels$features, big.mark = ",", trim = TRUE)), labels$set)
  top <- 1.13 * max(main$high)
  labels$label <- vapply(labels$p_permutation, p_label, "")
  left <- ggplot2::ggplot(main, ggplot2::aes(diet, estimate)) +
    ggplot2::geom_line(ggplot2::aes(group = set), colour = "grey55", linewidth = .3) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high), linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(fill = diet), shape = 21, size = 1.9, stroke = .4) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x = 1.5, y = top, label = label), parse = TRUE, size = 6.5, size.unit = "pt",
      family = manuscript_panel_font, inherit.aes = FALSE) +
    ggplot2::facet_wrap(~set, labeller = ggplot2::as_labeller(strip)) +
    ggplot2::scale_fill_manual(values = c(SD = "white", WD = "black"), guide = "none") +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = .45)) +
    ggplot2::scale_y_continuous(limits = c(0, 1.08 * top), breaks = seq(0, .8, .2), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "**Sex difference**<br>(log2)") + msp_theme(7) + msp_markdown_titles("y") +
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7),
      panel.spacing.x = grid::unit(2.5, "mm"))
  bars <- result$sex_biased_lipids
  bars$type <- factor(bars$type, levels = c("one", "both"))
  totals <- stats::aggregate(lipids ~ diet, bars, sum)
  right <- ggplot2::ggplot(bars, ggplot2::aes(diet, lipids, fill = type)) +
    ggplot2::geom_col(width = .62, colour = "black", linewidth = .2) +
    ggplot2::geom_text(data = totals, ggplot2::aes(diet, lipids, label = lipids), vjust = -.5, size = 6.5, size.unit = "pt",
      family = manuscript_panel_font, inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(values = c(one = "#F2B447", both = "grey80"), breaks = c("one", "both"),
      labels = c("this diet only", "both diets"), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 760), breaks = seq(0, 600, 200), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "**Sex-biased lipids**") + msp_theme(7) + msp_markdown_titles("y") +
    ggplot2::theme(legend.position = "top", legend.direction = "vertical", legend.text = ggplot2::element_text(size = 6.5),
      legend.key.size = grid::unit(2.2, "mm"), legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.5, "mm"),
      legend.key.spacing.y = grid::unit(.3, "mm"))
  patchwork::wrap_plots(left, right, widths = c(1.75, 1))
}

sbd_panel_s24c <- function(result) {
  d <- result$body_weight[result$body_weight$q <= .05, ]
  d$kept <- factor(ifelse(d$q_adjusted <= .05, "q ≤ 0.05 after adjustment", "q > 0.05 after adjustment"),
    levels = c("q ≤ 0.05 after adjustment", "q > 0.05 after adjustment"))
  d <- d[order(d$kept, decreasing = TRUE), ]
  limit <- 1.04 * max(abs(c(d$effect, d$effect_adjusted)))
  ggplot2::ggplot(d, ggplot2::aes(effect, effect_adjusted)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, colour = "grey75") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .2, colour = "grey75") +
    ggplot2::geom_abline(linetype = "dashed", linewidth = .22, colour = "grey55") +
    ggplot2::geom_point(ggplot2::aes(fill = kept), shape = 21, size = 1.3, stroke = .2) +
    ggplot2::scale_fill_manual(values = c("black", "grey80"), name = NULL) +
    ggplot2::coord_fixed(xlim = c(-limit, limit), ylim = c(-limit, limit)) +
    ggplot2::labs(x = "**Diet × sex effect**<br>(log2)", y = "**Adjusted for body weight**<br>(log2)") +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ggplot2::theme(legend.position = "top", legend.direction = "vertical", legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(1, "mm"), legend.key.spacing.y = grid::unit(.3, "mm"))
}

sbd_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- sbd_paths()
  stopifnot(all(file.exists(paths)))
  result <- sbd_analysis(paths)
  for (name in setdiff(names(result), "body_weight")) { cat("\n", name, "\n", sep = ""); print(result[[name]], row.names = FALSE, digits = 3) }
  if (validate) return(invisible(result))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  dir.create(file.path(output, "panels"))
  for (name in names(result)) utils::write.csv(result[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  manuscript_panel_graphics(sbd_panel_6j(result), file.path(output, "panels/Figure6J"), 84, 46)
  manuscript_panel_graphics(sbd_panel_s24c(result), file.path(output, "panels/FigureS24C"), 62, 70)
  utils::write.csv(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256")), file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figure 6J, Figure S24C and their tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) sbd_run()
