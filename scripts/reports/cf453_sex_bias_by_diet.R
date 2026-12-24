#!/usr/bin/env Rscript
# Figures 6G, S25C and S25D: do sex differences grow or shrink on Western diet, in which lipid classes, and does body
# weight explain them?
#
# 6G. Genes and lipids that are gonadal sex-biased in the FCG cohort (BH q <= 0.05), measured in CF453: mean
#   male-minus-female log2 difference of the FCG male-biased and of the FCG female-biased features, on each diet.
#   The tested quantity is half the gap between the two, so a shift of all features towards one sex cancels out. The
#   features are chosen in another cohort, so regression to the mean cannot produce a diet difference.
#   Genes: zone-resolved pseudobulk counts, TMM log2 CPM, drawn once for the pericentral and once for the
#   periportal zone (24 December 2026). Lipids: log2 abundance, whole liver and not zone-resolved. The
#   whole-hepatocyte gene measurement stays in main.csv for the text but is no longer drawn.
# Text only. Lipids that differ between the sexes on each diet (Workflow 15 contrasts sex_SD and sex_WD, q <= 0.05);
#   drawn beside 6G until 24 December 2026.
# S25D. Mean male-minus-female log2 difference of every lipid in a class, on each diet, for the Figure 1 classes with at
#   least five species in CF453 (scripts/core/lipid_classes.R). All lipids count, not only those with a sex bias in FCG.
#   BH over the classes shown.
# Tests: diet x sex term of lm(mean per mouse ~ sex * diet), as for the phenotypes in 6B, 6C and 6E. Freedman-Lane
#   permutation p values (residuals of the additive model) are saved beside them. Shuffling the diet labels themselves
#   is not valid here: it also shuffles the diet effect that both sexes share, which makes the test too conservative.
# Intervals: 95% percentile bootstrap over mice within sex and diet.
# S25C. The Workflow 14 lipid model with body weight added. Body weight is partly a result of the diet, so this is a
#   sensitivity check and not a better estimate.
#
# Usage: Rscript scripts/reports/cf453_sex_bias_by_diet.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/support_functions.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/wdsd_intake.R")
source("scripts/core/lipid_classes.R")
source("scripts/core/pseudobulk_csv.R")

sbd_paths <- function() c(
  genes = "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/tables/sex_biased_genes_gonadectomy.csv",
  fcg_lipids = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData",
  class_order = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv",
  lipids = analysis_current("cf453_direct_diet/tables/lipid_results.csv"),
  phenotype = "data/cohorts/cf453/Mouse_phenotypes.csv",
  hepatocytes = analysis_path("wdsd_hepatocytes_transport"))

sbd_group_difference <- function(per_mouse, male, western, mice = seq_along(male)) {
  one <- function(d) {
    use <- mice[western[mice] == d]
    rowMeans(per_mouse[, use[male[use]], drop = FALSE]) - rowMeans(per_mouse[, use[!male[use]], drop = FALSE])
  }
  cbind(SD = one(FALSE), WD = one(TRUE))
}

# per_mouse: one row per quantity, one column per mouse. Returns male minus female on each diet with intervals, and
# the diet x sex test.
sbd_test <- function(per_mouse, male, western, draws = 4999L, seed = 1L) {
  observed <- sbd_group_difference(per_mouse, male, western)
  groups <- split(seq_along(male), paste(male, western))
  set.seed(seed)
  boot <- replicate(draws, sbd_group_difference(per_mouse, male, western, unlist(lapply(groups, sample, replace = TRUE))),
    simplify = "array")
  limits <- apply(boot, c(1, 2), stats::quantile, c(.025, .975))
  change_limits <- apply(boot[, "WD", , drop = FALSE] - boot[, "SD", , drop = FALSE], 1, stats::quantile, c(.025, .975))
  full <- cbind(1, male, western, male * western)
  additive <- stats::lm.fit(full[, 1:3], t(per_mouse))
  fitted <- as.matrix(additive$fitted.values)
  residual <- as.matrix(additive$residuals)
  inverse <- solve(crossprod(full))
  degrees <- nrow(full) - 4L
  statistic <- function(y) {
    b <- inverse %*% crossprod(full, y)
    b[4, ] / sqrt(colSums((y - full %*% b)^2) / degrees * inverse[4, 4])
  }
  t <- statistic(t(per_mouse))
  permuted <- matrix(replicate(draws, statistic(fitted + residual[sample(nrow(residual)), , drop = FALSE])), nrow = length(t))
  data.frame(SD = observed[, "SD"], SD_low = limits[1, , "SD"], SD_high = limits[2, , "SD"],
    WD = observed[, "WD"], WD_low = limits[1, , "WD"], WD_high = limits[2, , "WD"],
    change = observed[, "WD"] - observed[, "SD"], change_low = change_limits[1, ], change_high = change_limits[2, ],
    p = 2 * stats::pt(-abs(t), degrees), p_freedman_lane = (1 + rowSums(abs(permuted) >= abs(t))) / (draws + 1), row.names = NULL)
}

# direction is +1 for features that are male-biased in FCG and -1 for female-biased ones.
sbd_gap <- function(name, x, direction, male, western) {
  up <- colMeans(x[direction > 0, , drop = FALSE]); down <- colMeans(x[direction < 0, , drop = FALSE])
  d <- sbd_test(rbind((up - down) / 2, up, down), male, western)
  cbind(set = name, quantity = c("half the gap", "FCG male-biased", "FCG female-biased"),
    features = c(length(direction), sum(direction > 0), sum(direction < 0)), d, change_percent = 100 * (d$WD / d$SD - 1))
}

# Classes in the order of Figure 1 (FCG class enrichment), kept when they have at least lipid_class_min_species species
# here (scripts/core/lipid_classes.R). FAHFA species are in FA.
sbd_classes <- function(lipid, lipid_class, order, male, western, interaction_q) {
  order <- order[order %in% names(which(table(lipid_class) >= lipid_class_min_species))]
  stopifnot(length(order) >= 15L, !anyDuplicated(order))
  member <- vapply(order, function(k) (lipid_class == k) / sum(lipid_class == k), numeric(nrow(lipid)))
  d <- sbd_test(crossprod(member, lipid), male, western)
  data.frame(lipid_class = order, lipids = as.integer(table(factor(lipid_class, order))), d, q = stats::p.adjust(d$p, "BH"),
    interaction_lipids = as.integer(tapply(interaction_q <= .05, factor(lipid_class, order), sum)), row.names = NULL)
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
  # Zone-resolved CF453 (24 December 2026). The zonation pseudobulk transport carries one periportal and
  # one pericentral profile for each of the same 28 mice, on the same gene roster as the hepatocyte
  # profiles (scripts/core/wdsd_intake.R). The feature set, the detection rule, the TMM normalisation, the
  # bootstrap and the diet x sex test are all redone inside each zone; nothing is carried over from the
  # whole-hepatocyte fit. The lipids are measured in whole liver and cannot be split this way.
  zone_counts <- lapply(input$rna_counts, function(z) as.matrix(z)[, mice$mouse_id, drop = FALSE])
  stopifnot(identical(names(zone_counts), c("Periportal", "Pericentral")),
    vapply(zone_counts, function(z) identical(rownames(z), rownames(counts)), TRUE))
  zone_keep <- lapply(zone_counts, function(z) rowSums(z[fcg_genes$gene, , drop = FALSE] > 0) >= 14L)
  zone_expression <- lapply(zone_counts, function(z)
    edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(z)), log = TRUE, prior.count = 2))
  zone_set <- lapply(names(zone_counts), function(zone) list(
    genes = fcg_genes$gene[zone_keep[[zone]]], direction = sign(fcg_genes$sex_logFC[zone_keep[[zone]]])))
  names(zone_set) <- names(zone_counts)
  zone_gap <- function(zone) sbd_gap(paste0("Genes, ", tolower(zone)),
    zone_expression[[zone]][zone_set[[zone]]$genes, ], zone_set[[zone]]$direction, male, western)
  fcg_genes <- fcg_genes[rowSums(counts[fcg_genes$gene, ] > 0) >= 14L, ]
  tests <- utils::read.csv(paths[["lipids"]])
  contrast <- function(name) {
    d <- tests[tests$contrast == name, ]
    d[match(rownames(lipid), d$lipid), ]
  }
  sd <- contrast("sex_SD"); wd <- contrast("sex_WD"); interaction <- contrast("sex_diet")
  stopifnot(nrow(lipid) > 900L,  # 966; 1,129 before the 22 Dec 2026 deduplication
     identical(sd$lipid, rownames(lipid)), identical(wd$lipid, rownames(lipid)))
  # the published FCG fit (43 mice). Until 22 Dec 2026 this read gonade_type_ttop.csv, an older fit that no
  # workflow writes (773 lipids at FDR 5% instead of 744).
  saved <- new.env()
  load(paths[["fcg_lipids"]], envir = saved)
  fcg_lipids <- saved$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
  at <- match(sd$lipid_label, fcg_lipids$ID)
  use <- which(!is.na(at) & fcg_lipids$adj.P.Val[at] <= .05)
  stopifnot(!anyDuplicated(at[use]))

  gene_direction <- sign(fcg_genes$sex_logFC)
  lipid_direction <- sign(fcg_lipids$logFC[at[use]])
  strong <- abs(fcg_genes$sex_t) > 4
  no_tg <- sd$lipid_class[use] != "TG"
  main <- rbind(sbd_gap("Genes", expression[fcg_genes$gene, ], gene_direction, male, western),
    zone_gap("Pericentral"), zone_gap("Periportal"),
    sbd_gap("Lipids", lipid[use, ], lipid_direction, male, western))
  log_normalised <- as.matrix(input$rna_hepatocytes_data)[fcg_genes$gene, mice$mouse_id]
  sensitivity <- rbind(
    sbd_gap("Genes, FCG |t| > 4", expression[fcg_genes$gene[strong], ], gene_direction[strong], male, western),
    sbd_gap("Genes, log-normalised", log_normalised, gene_direction, male, western),
    sbd_gap("Lipids without triglycerides", lipid[use[no_tg], ], lipid_direction[no_tg], male, western))
  sensitivity <- sensitivity[sensitivity$quantity == "half the gap", ]
  classes <- sbd_classes(lipid, sd$lipid_class, utils::read.csv(paths[["class_order"]])$lipid_class, male, western, interaction$q)

  on <- data.frame(SD = sd$q <= .05, WD = wd$q <= .05)
  side <- function(x, d, sign) sum(d & sign * x$effect > 0)
  counts_by_diet <- data.frame(diet = c("SD", "SD", "WD", "WD"), higher_in = c("female", "male", "female", "male"),
    lipids = c(side(sd, on$SD, -1), side(sd, on$SD, 1), side(wd, on$WD, -1), side(wd, on$WD, 1)),
    on_both_diets = sum(on$SD & on$WD))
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
  list(main = main, sensitivity = sensitivity, sex_biased_lipids = counts_by_diet, classes = classes,
    interaction_patterns = patterns, body_weight = body_weight, body_weight_summary = weight_summary)
}

# Colours of Figure 6F: blue, higher in males; red, higher in females. Open points SD, filled points WD, as in 6H.
sbd_sex_colours <- function() stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("female", "male"))
sbd_points <- function(d, x_SD, x_WD, ...) {
  rbind(data.frame(x = x_SD, y = d$SD, low = d$SD_low, high = d$SD_high, diet = "SD", ...),
    data.frame(x = x_WD, y = d$WD, low = d$WD_low, high = d$WD_high, diet = "WD", ...))
}

# The four-colour zonation scheme the rest of Figure 6 uses (ZONATION_GONAD_COLORS, as cf6_revised_colours in
# scripts/core/cf453_revised_figure6_plots.R draws 6H and 6J): dark red and dark blue for the pericentral zone,
# light red and light blue for the periportal one. The lipids are measured in whole liver and have no zone, so
# they keep the plain gonadal red and blue of 6F.
sbd_zone_colours <- function() {
  zone <- get_color_palette("zonation_gonad")
  list("Genes, pericentral" = c(female = unname(zone[["OPC"]]), male = unname(zone[["TPC"]])),
    "Genes, periportal" = c(female = unname(zone[["OPP"]]), male = unname(zone[["TPP"]])),
    "Lipids" = sbd_sex_colours())
}

# SD open and WD filled: mean male-minus-female difference of the features that are male- or female-biased in FCG. A
# third plot, the number of lipids that differ between the sexes, was dropped on 24 December 2026 (James): it repeated
# the lipid plot, as a count that depends on the q cut-off and carries no test. Its numbers are in the text.
# The gene plot is drawn twice on 24 December 2026, once for each zone (James: "is it possible to show the gene panel
# twice for PC and PP, with appropriate 4x reds/blues? this figure should be all about zonation"), in the colours of
# 6H and 6J. Each zone's measurement is made inside that zone: its own feature set, bootstrap and diet x sex test.
# The whole-hepatocyte gene row stays in main.csv, where the text quotes it, but is no longer drawn.
sbd_panel_6g <- function(result) {
  sets <- c("Genes, pericentral", "Genes, periportal", "Lipids")
  palette <- sbd_zone_colours()
  shown <- result$main[match(sets, result$main$set), ]
  stopifnot("Figure 6G is missing one of its three measurements" = !anyNA(shown$set))
  main <- result$main[result$main$set %in% sets & result$main$quantity != "half the gap", ]
  main$sex <- ifelse(main$quantity == "FCG male-biased", "male", "female")
  points <- sbd_points(main, "SD", "WD", set = factor(main$set, sets), sex = main$sex)
  colour_of <- function(set, sex) unname(mapply(function(s, x) palette[[s]][[x]], as.character(set), sex))
  points$colour <- colour_of(points$set, points$sex)
  points$fill <- ifelse(points$diet == "SD", "white", points$colour)
  tests <- result$main[result$main$set %in% sets & result$main$quantity == "half the gap", ]
  tests$set <- factor(tests$set, sets)
  tests$label <- sprintf("italic(p) == '%s'", ifelse(tests$p < .001, "<0.001", formatC(tests$p, digits = 2, format = "g", flag = "#")))
  # The zone first and the count beneath it, in plain type (James, 24 December 2026: "dont bold the
  # gene/lipid numbers at the top. and put them below the pericentral/periportal/whole liver"). Two lines
  # because on one line "Pericentral, 4,087 genes" is half as wide again as its panel and runs into the
  # strip beside it; strips are unboxed, so nothing would clip it.
  heads <- stats::setNames(sprintf("%s\n%s %s",
    c("Pericentral", "Periportal", "Whole liver")[match(tests$set, sets)],
    format(tests$features, big.mark = ",", trim = TRUE),
    c("genes", "genes", "lipids")[match(tests$set, sets)]), as.character(tests$set))
  range <- c(-1.05, 1.5)
  stopifnot("A value of Figure 6G is outside its axis" = min(points$low) > range[1L] && max(points$high) < 1.2)
  # No "Male-biased" / "Female-biased" key in the panel since 24 December 2026 (James: "drop the male
  # biased and female biased"). The red and blue are now carried by the legend, as they are in 6H and 6J.
  # The open-for-SD, filled-for-WD key, moved here from Figure 6A on 24 December 2026 (James: "move the
  # closed/open circle key to 6G where it is needed ... below the bottom x axes with a nice little gap
  # in between the axis titles and the key"). It is the only thing on the page that says what an open
  # circle means, now that the colour key has gone to the legend. Shape, not colour, so it is drawn as
  # two symbols rather than as coloured words: two black circles, two short words, no box, no title,
  # as Figure S25D already sets its own. The diet is mapped only to raise the guide; both values are
  # shape 21 and the fill stays the identity fill the points already carry.
  text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font)
  ggplot2::ggplot(points, ggplot2::aes(x, y, colour = colour)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = sex), linewidth = .35) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high), linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(fill = fill, shape = diet), size = 2, stroke = .45) +
    ggplot2::facet_wrap(~set, nrow = 1, labeller = ggplot2::as_labeller(heads)) +
    text(data = tests, ggplot2::aes(1.5, 1.37, label = label), parse = TRUE, inherit.aes = FALSE, colour = "black") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::scale_shape_manual(values = c(SD = 21, WD = 21), name = NULL,
      guide = ggplot2::guide_legend(override.aes = list(colour = "black", fill = c("white", "black"), size = 1.6, stroke = .4))) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = .5)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-1, -.5, 0, .5, 1), labels = msp_sparse_labels(-1:1), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "Male \u2212 female<br>(log2)") +
    msp_theme(8) + msp_markdown_titles("y") + msp_plain_strips(7) +
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7),
      legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1.6, "mm"),
      legend.key.spacing.x = grid::unit(1, "mm"), legend.key.size = grid::unit(2.6, "mm"))
}

sbd_panel_s19d <- function(result) {
  colours <- sbd_sex_colours()
  d <- result$classes
  d$x <- seq_len(nrow(d))
  offset <- .17
  points <- sbd_points(d, d$x - offset, d$x + offset)
  points$colour <- unname(colours[ifelse(points$y > 0, "male", "female")])
  points$fill <- ifelse(points$diet == "SD", "white", points$colour)
  stars <- d[d$q <= .05, ]
  stars$y <- pmax(stars$SD_high, stars$WD_high) + .22
  ggplot2::ggplot(points, ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, colour = "grey60") +
    ggplot2::geom_segment(data = d, ggplot2::aes(x = x - offset, xend = x + offset, y = SD, yend = WD), colour = "grey55", linewidth = .3) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high, colour = colour), linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(colour = colour, fill = fill, shape = diet), size = 1.5, stroke = .4) +
    ggplot2::geom_text(data = stars, ggplot2::aes(x, y, label = "*"), size = 9, size.unit = "pt", vjust = .75, family = manuscript_panel_font) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_shape_manual(values = c(SD = 21, WD = 21), name = NULL,
      guide = ggplot2::guide_legend(override.aes = list(colour = "black", fill = c("white", "black")))) +
    ggplot2::scale_x_continuous(breaks = d$x, labels = sprintf("%s (%d)", d$lipid_class, d$lipids), expand = ggplot2::expansion(add = .6)) +
    ggplot2::scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    ggplot2::labs(x = NULL, y = "**Male − female**<br>(log2)") + msp_theme(7) + msp_markdown_titles("y") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 6.5),
      legend.position = "top", legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.5, "mm"))
}

sbd_panel_s19c <- function(result) {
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
    # Typographic minus, as 6G and S25D already set theirs (24 December 2026).
    ggplot2::scale_x_continuous(labels = scales::label_number(style_negative = "minus")) +
    ggplot2::scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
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
  # 232 x 130 pt since 24 December 2026, when the gene plot was drawn once for each zone and needed a third
  # panel's width. The row keeps the 572 pt it already had: 6H gives back the 60 pt (400 -> 340 pt).
  manuscript_panel_graphics(sbd_panel_6g(result), file.path(output, "panels/Figure6G"),
    msp_page_mm(232), msp_page_mm(130))
  manuscript_panel_graphics(sbd_panel_s19d(result), file.path(output, "panels/FigureS25D"), 101, 46)
  manuscript_panel_graphics(sbd_panel_s19c(result), file.path(output, "panels/FigureS25C"), 62, 70)
  # analysis_current() and analysis_path() resolve to absolute paths; record them relative to the
  # repository root so the promoted manifest does not carry this checkout's location (22 Dec 2026).
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figure 6G, Figure S25C, Figure S25D and their tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) sbd_run()
