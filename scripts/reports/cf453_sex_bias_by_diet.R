#!/usr/bin/env Rscript
# Figures 7G, 7I, 7J, S25C and S25D: do sex differences grow or shrink on Western diet, in which lipid classes and
# sphingolipid chain lengths, and does body weight explain them?
#
# 6G. Genes and lipids that are gonadal sex-biased in the FCG cohort (BH q <= 0.05), measured in CF453: the mean
#   log2 level of each sex in the FCG male-biased and in the FCG female-biased features on each diet, with every
#   feature measured from its own mean over all the standard-diet animals of both sexes. The female and the male
#   level of one feature set on one diet are joined into a segment, so the length of a segment is the
#   male-minus-female difference and where it sits says which sex moved; the panel drew the difference alone until
#   27 December 2026, and the centring changes no difference and no p value.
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
# 7I. The N-acyl chain axis of Figures 4H and S12C on each diet: median limma t (Workflow 15 contrasts sex_SD and
#   sex_WD) of the chain-resolved sphingolipids of each N-acyl chain length (scripts/core/n_acyl_chain.R; lengths with
#   at least three species). The test is the one of S25D with the species of a chain length in place of the lipids
#   of a class: mean male-minus-female log2 difference on each diet and its diet x sex term, BH over the chain lengths.
#   The C16 ceramides and the C16 sphingomyelins are also tested on their own; they are not part of that BH family.
# 7J. Cers6 in the Workflow 14 gene model (scripts/core/cf453_standalone.R::cf6_models: natural-log normalised
#   expression of the pericentral and the periportal profile of each mouse, cell means for sex x diet x zone, mouse as a
#   block, empirical Bayes with trend and robust). The sex difference on each diet and the diet effect in each sex are
#   the zone-averaged contrasts of that fit, so their difference is the diet x sex contrast of Table S33, which is
#   checked on every run. BH over the modelled genes within each contrast. One point per mouse: the mean of its two
#   zone profiles. The same contrasts are saved for the other enzymes of the knockdown experiment (Table S15).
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
source("scripts/core/n_acyl_chain.R")
source("scripts/core/cf453_standalone.R")

sbd_paths <- function() c(
  genes = "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/tables/sex_biased_genes_gonadectomy.csv",
  fcg_lipids = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData",
  class_order = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv",
  lipids = analysis_current("cf453_direct_diet/tables/lipid_results.csv"),
  phenotype = "data/cohorts/cf453/Mouse_phenotypes.csv",
  hepatocytes = analysis_path("wdsd_hepatocytes_transport"),
  chain_axis = "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/chain_specificity/tables/cf453_sex_effect_by_nacyl_chain.csv",
  diet_genes = "results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_cf453_diet_gene_interactions.csv")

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

# The mean of each row in each of the four sex x diet groups.
sbd_group_level <- function(per_mouse, male, western, mice = seq_along(male)) {
  one <- function(m, d) rowMeans(per_mouse[, mice[male[mice] == m & western[mice] == d], drop = FALSE])
  cbind(female_SD = one(FALSE, FALSE), male_SD = one(TRUE, FALSE),
    female_WD = one(FALSE, TRUE), male_WD = one(TRUE, TRUE))
}

# The same two feature sets as sbd_gap(), but as a level for each sex on each diet rather than as the difference
# between the sexes, so that the absolute size of the move is kept and it can be seen which sex made it. Every
# feature is first measured from its own mean over all the standard-diet animals of both sexes: that is one
# number per feature, so it leaves every male-minus-female difference exactly as sbd_gap() reports it, and it
# puts genes and lipids of very different abundance on one axis. It also fixes the standard diet as the origin,
# which is the comparison the figure is making. The intervals are the bootstrap of sbd_test(), over mice within
# sex and diet, with the same draws and the same seed.
sbd_levels <- function(name, x, direction, male, western, draws = 4999L, seed = 1L) {
  centred <- x - rowMeans(x[, !western, drop = FALSE])
  per_mouse <- rbind(colMeans(centred[direction > 0, , drop = FALSE]),
    colMeans(centred[direction < 0, , drop = FALSE]))
  observed <- sbd_group_level(per_mouse, male, western)
  groups <- split(seq_along(male), paste(male, western))
  set.seed(seed)
  boot <- replicate(draws, sbd_group_level(per_mouse, male, western,
    unlist(lapply(groups, sample, replace = TRUE))), simplify = "array")
  limits <- apply(boot, c(1, 2), stats::quantile, c(.025, .975))
  do.call(rbind, lapply(colnames(observed), function(k) data.frame(set = name,
    quantity = c("FCG male-biased", "FCG female-biased"),
    features = c(sum(direction > 0), sum(direction < 0)),
    sex = sub("_.*", "", k), diet = sub(".*_", "", k),
    level = observed[, k], low = limits[1, , k], high = limits[2, , k], row.names = NULL)))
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

# N-acyl chain lengths. sd, wd and interaction are the Workflow 15 contrasts sex_SD, sex_WD and sex_diet in the row
# order of lipid; all three are male minus female, and sex_diet is sex_WD minus sex_SD. saved is the table behind
# Figure S12C, which holds the standard-diet curve of this cohort and the FCG curve.
sbd_chain_lengths <- function(lipid, sd, wd, interaction, male, western, saved) {
  carbons <- n_acyl_carbons(sd$lipid_label)
  chain <- n_acyl_lengths(carbons)
  axis <- do.call(rbind, Map(function(name, d) cbind(contrast = name,
    n_acyl_chain_axis(d$t, carbons, effect = d$effect, significant = d$q <= .05)),
    c("sex_SD", "sex_WD", "sex_diet"), list(sd, wd, interaction)))
  rownames(axis) <- NULL
  drawn <- saved[saved$cohort == "CF453", ]
  mine <- axis[axis$contrast == "sex_SD", ]
  stopifnot("The standard-diet chain axis differs from the one saved for Figure S12C" =
    identical(as.integer(drawn$C), mine$C) && identical(as.integer(drawn$n), mine$n) &&
    max(abs(drawn$median_t - mine$median_t)) < 1e-8)
  fcg <- saved[saved$cohort == "FCG", ]
  agreement <- do.call(rbind, lapply(c("sex_SD", "sex_WD"), function(name) {
    both <- merge(axis[axis$contrast == name, ], fcg, by = "C", suffixes = c("", "_fcg"))
    test <- suppressWarnings(stats::cor.test(both$median_t, both$median_t_fcg, method = "spearman"))
    data.frame(contrast = name, chain_lengths = nrow(both), spearman_rho_with_fcg = unname(test$estimate), p = test$p.value)
  }))
  head_group <- sub("[(].*", "", sd$lipid_label)
  sets <- c(stats::setNames(lapply(chain, function(k) which(carbons == k)), paste0("C", chain)),
    list("C16 Cer" = which(carbons == 16L & head_group == "Cer"), "C16 SM" = which(carbons == 16L & head_group == "SM")))
  family <- seq_along(sets) <= length(chain)
  d <- sbd_test(crossprod(n_acyl_set_weights(sets, nrow(lipid)), as.matrix(lipid)), male, western)
  q <- rep(NA_real_, length(sets))
  q[family] <- stats::p.adjust(d$p[family], "BH")
  tests <- data.frame(set = names(sets), C = c(chain, 16L, 16L), lipids = lengths(sets), d, q = q,
    in_bh_family = family, change_percent = 100 * (d$WD / d$SD - 1), row.names = NULL)
  # What Figure 7I and the text say, so that a change in the data stops here.
  at <- function(name) tests[tests$set == name, ]
  stopifnot("Figure 7I expects eight chain lengths, 12 C16 and 18 C22 species" =
      identical(chain, c(16L, 18L, 20L, 22L, 23L, 24L, 25L, 26L)) && at("C16")$lipids == 12L && at("C22")$lipids == 18L,
    "C16 sphingolipids are no longer female-biased on both diets, or less so on Western diet" =
      at("C16")$SD_high < 0 && at("C16")$WD_high < 0 && at("C16")$change > 0 && at("C16")$q <= .05,
    "C22 sphingolipids are no longer male-biased on both diets" = at("C22")$SD_low > 0 && at("C22")$WD_low > 0,
    "The chain axis no longer follows the FCG axis on both diets" = all(agreement$spearman_rho_with_fcg > .8))
  list(chain_axis = axis, chain_axis_vs_fcg = agreement, chain_lengths = tests)
}

# The enzymes of the knockdown experiment (Table S15) in the Workflow 14 gene model. Units: natural log of
# normalised expression. Sex is male minus female, diet is Western minus standard, and diet_sex is the diet effect in
# males minus that in females, which equals sex_WD minus sex_SD.
SBD_ENZYMES <- c("Cers6", "Sgms1", "Scd1", "Elovl6", "Elovl1")

sbd_enzymes <- function(paths) {
  utils::capture.output(model <- cf6_models())
  profiles <- model$profile_metadata
  cells <- colnames(model$design)
  expression <- model$modeled_rna
  stopifnot(nrow(model$metadata) == 28L, nrow(profiles) == 56L, all(table(profiles$mouse_id) == 2L),
    identical(colnames(expression), profiles$profile_id), all(SBD_ENZYMES %in% rownames(expression)))
  cell <- function(sex, diet, zone) as.numeric(cells == paste(sex, diet, zone, sep = "_"))
  zone_mean <- function(contrast) (contrast("PC") + contrast("PP")) / 2
  sex_on <- function(diet) zone_mean(function(zone) cell("male", diet, zone) - cell("female", diet, zone))
  diet_in <- function(sex) zone_mean(function(zone) cell(sex, "WD", zone) - cell(sex, "SD", zone))
  contrasts <- cbind(sex_SD = sex_on("SD"), sex_WD = sex_on("WD"), diet_female = diet_in("female"),
    diet_male = diet_in("male"), diet_sex = sex_on("WD") - sex_on("SD"))
  rownames(contrasts) <- cells
  fit <- limma::lmFit(expression, model$design, block = profiles$mouse_id, correlation = model$rho)
  fit <- limma::eBayes(limma::contrasts.fit(fit, contrasts), trend = TRUE, robust = TRUE)
  averaged <- cf6_tests(fit, colnames(contrasts))
  averaged <- averaged[averaged$gene %in% SBD_ENZYMES, ]
  averaged$zone <- "mean of PC and PP"
  averaged$family <- paste("BH over the", format(nrow(expression), big.mark = ","), "modelled genes, this contrast only")
  # The diet x sex contrast is the primary one of Workflow 15: its q is taken from Table S33, whose BH family is the
  # three primary contrasts of every gene, and the estimate here has to be the one saved there.
  saved <- utils::read.csv(paths[["diet_genes"]])
  saved <- saved[saved$contrast == "diet_sex", ]
  at <- match(averaged$gene[averaged$contrast == "diet_sex"], saved$gene)
  mine <- averaged[averaged$contrast == "diet_sex", ]
  stopifnot("The diet x sex contrast differs from Table S33" = !anyNA(at) &&
    max(abs(mine$effect - saved$effect_natural_log[at]), abs(mine$t - saved$t[at]), abs(mine$p - saved$p[at])) < 1e-8)
  averaged$q[averaged$contrast == "diet_sex"] <- saved$q[at]
  averaged$family[averaged$contrast == "diet_sex"] <- "Table S33: BH over the three primary Workflow 15 contrasts of every gene"
  # The same simple effects inside each zone are contrasts of Workflow 14 itself, with its own BH families.
  zonal <- model$rna_results
  zonal <- zonal[zonal$gene %in% SBD_ENZYMES & grepl("^(sex_(SD|WD)|diet_(female|male))_(PC|PP)$", zonal$contrast), ]
  zonal$zone <- sub("^.*_", "", zonal$contrast)
  zonal$contrast <- sub("_(PC|PP)$", "", zonal$contrast)
  zonal$family <- paste("Workflow 14 family", zonal$family)
  columns <- c("gene", "contrast", "zone", "effect", "se", "t", "p", "low", "high", "q", "family")
  tests <- rbind(averaged[columns], zonal[columns])
  tests <- tests[order(match(tests$gene, SBD_ENZYMES), tests$zone != "mean of PC and PP", tests$zone, tests$contrast), ]
  rownames(tests) <- NULL
  mice <- model$metadata
  value <- function(gene, zone) {
    p <- profiles[profiles$zone == zone, ]
    unname(expression[gene, p$profile_id[match(mice$mouse_id, p$mouse_id)]])
  }
  per_mouse <- do.call(rbind, lapply(SBD_ENZYMES, function(gene) data.frame(gene = gene, mouse_id = mice$mouse_id,
    sex = mice$sex, diet = mice$diet, pericentral = value(gene, "PC"), periportal = value(gene, "PP"))))
  per_mouse$zone_mean <- (per_mouse$pericentral + per_mouse$periportal) / 2
  # The points of Figure 7J are these per-mouse means; their group means have to give the fitted contrasts.
  mean_of <- function(gene, sex, diet) mean(per_mouse$zone_mean[per_mouse$gene == gene & per_mouse$sex == sex & per_mouse$diet == diet])
  get <- function(gene, contrast) averaged[averaged$gene == gene & averaged$contrast == contrast, ]
  for (gene in SBD_ENZYMES) stopifnot("Per-mouse means do not reproduce the fitted contrasts" = max(abs(c(
    mean_of(gene, "male", "SD") - mean_of(gene, "female", "SD") - get(gene, "sex_SD")$effect,
    mean_of(gene, "male", "WD") - mean_of(gene, "female", "WD") - get(gene, "sex_WD")$effect,
    mean_of(gene, "male", "WD") - mean_of(gene, "male", "SD") - get(gene, "diet_male")$effect,
    mean_of(gene, "female", "WD") - mean_of(gene, "female", "SD") - get(gene, "diet_female")$effect))) < 1e-8)
  # What Figure 7J and the text say about Cers6.
  stopifnot("Cers6 is no longer female-biased on both diets, or less so on Western diet" =
      get("Cers6", "sex_SD")$high < 0 && get("Cers6", "sex_WD")$high < 0 &&
      abs(get("Cers6", "sex_WD")$effect) < abs(get("Cers6", "sex_SD")$effect),
    "Cers6 no longer rises on Western diet in males only" =
      get("Cers6", "diet_male")$effect > 0 && get("Cers6", "diet_male")$q <= .05 && get("Cers6", "diet_female")$p > .05)
  list(enzymes = tests, enzyme_expression = per_mouse)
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
  # The three sets Figure 7G draws, as a level for each sex on each diet (27 December 2026, James: "does it
  # make sense to show something other than male - female? a way that preserves absolute differences?"). The
  # same sets, the same mice and the same bootstrap as the rows of main.csv they are drawn beside; only the
  # quantity is different, and the p values stay those of main.csv, which test half the gap.
  drawn <- list(list(set = "Genes, pericentral", zone = "Pericentral"),
    list(set = "Genes, periportal", zone = "Periportal"),
    list(set = "Lipids", x = lipid[use, ], direction = lipid_direction))
  by_sex <- do.call(rbind, lapply(drawn, function(s) {
    if (is.null(s$zone)) sbd_levels(s$set, s$x, s$direction, male, western)
    else sbd_levels(s$set, zone_expression[[s$zone]][zone_set[[s$zone]]$genes, ],
      zone_set[[s$zone]]$direction, male, western)
  }))
  # Subtracting one number per feature cannot change a difference between two groups of animals, so the levels
  # have to give back exactly the male-minus-female values main.csv already carries - the values the printed p
  # values are computed from. A change of measure that moved them would be a change of result, and stops here.
  for (diet in c("SD", "WD")) {
    at <- by_sex[by_sex$diet == diet, ]
    gap <- tapply(ifelse(at$sex == "male", 1, -1) * at$level, paste(at$set, at$quantity), sum)
    from_main <- stats::setNames(main[[diet]], paste(main$set, main$quantity))[names(gap)]
    stopifnot("The per-sex levels of Figure 7G do not reproduce the differences main.csv tests" =
      max(abs(gap - from_main)) < 1e-10)
  }
  # Seven mice a sex on each diet, so the standard-diet centring is exact and the two sexes sit symmetrically
  # about zero there. Everything the panel shows beyond the gap is therefore in the Western-diet levels.
  at <- by_sex[by_sex$diet == "SD", ]
  stopifnot("The standard-diet levels of Figure 7G are not centred on zero" =
    max(abs(tapply(at$level, paste(at$set, at$quantity), sum))) < 1e-10)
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
  c(list(main = main, levels_by_sex = by_sex, sensitivity = sensitivity, sex_biased_lipids = counts_by_diet, classes = classes,
    interaction_patterns = patterns, body_weight = body_weight, body_weight_summary = weight_summary),
    sbd_chain_lengths(lipid, sd, wd, interaction, male, western, utils::read.csv(paths[["chain_axis"]])),
    sbd_enzymes(paths))
}

# Colours of Figure 7F: blue, higher in males; red, higher in females. Open points SD, filled points WD, as in 6H.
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

# The page Figure 7G occupies, 216 x 143 pt. The plot is drawn into the lower 113.121 pt and the 29.879 pt band
# above it holds the three zone cartoons that name the columns. main_figure_layout.csv places the page so that
# the cartoons and the plot together have as much white above them as below.
SBD_7G_PAGE <- c(width = 216, height = 143, plot = 113.121)

# The four places a column of Figure 7G holds, as positions on its x axis: the two diets of the FCG male-biased
# features and then the two of the female-biased ones. The two diets of one feature set stand side by side,
# because the comparison the panel is making is between them; the 1.8 between the sets is more than twice the
# 0.8 inside one, so the four segments read as two pairs. The axis carries no tick labels - the open and filled circles of the key below name the
# diets once for the whole panel, and for Figure 7I under it.
SBD_7G_X <- c("FCG male-biased SD" = 1, "FCG male-biased WD" = 1.8,
  "FCG female-biased SD" = 3.6, "FCG female-biased WD" = 4.4)

# Where the p value is written, in the units of the y axis: above every interval, and clear of the top of the axis.
SBD_7G_P_AT <- .715

# The slice of the lobule over each column, in points, and the shape Figure 5C draws under its x axis:
# 48 pt long by 12.912 pt deep, which is 5C's 55.24 x 14.86 at 0.869, with 5C's own boundary, short side and
# its two greys. 8.4835 pt of air above puts the row in the middle of the band, with as much white under it
# as over it, which sbd_7g_wedges() asserts.
SBD_7G_WEDGE <- c(length = 48, width = 12.912, top = 8.4835)
SBD_7G_WEDGE_SHAPE <- list(boundary = c(.554, .403), short = .848,
  colours = c(PC = "#666666", PP = "#BBBBBB"))

# The zone written on each cartoon: white, at the type size Figure 5C sets on its own slices.
SBD_7G_WEDGE_LABEL <- list(names = c("PC", "PP", "PC+PP"), size = 7)

# The centre of area of a closed outline along x, where a name written on it looks centred. A slice is wider at
# its long side than at its short one, so the middle of its extent is not the middle of the shape.
sbd_centroid_x <- function(x, y) {
  after <- c(seq_along(x)[-1L], 1L)
  cross <- x * y[after] - x[after] * y
  sum((x + x[after]) * cross) / (3 * sum(cross))
}

# Where a closed outline begins and ends along x at one height.
sbd_outline_ends <- function(x, y, at) {
  after <- c(seq_along(x)[-1L], 1L)
  crosses <- (y - at) * (y[after] - at) < 0
  range((x + (x[after] - x) * (at - y) / (y[after] - y))[crosses])
}

# Where ggplot2 puts the pieces of a plot on a page this size, in points from its top left corner. The gtable's
# fixed widths and heights convert straight to points and the null ones share what is left, so a facet panel's
# place on the page is known before it is drawn and the cartoon over it can be centred on it rather than guessed.
# Measured with a cairo_pdf device open, as msp_width_pt() measures a label: the axis column is a grobwidth, and
# without a device the conversion uses the default device's font rather than Arial.
sbd_gtable_pt <- function(plot, width, height) {
  file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(file, width = width / 72, height = height / 72, family = manuscript_panel_font)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plot)
  share <- function(units, total, convert) {
    fixed <- convert(units, "bigpts", valueOnly = TRUE)
    free <- ifelse(grid::unitType(units) == "null", as.numeric(units), 0)
    stopifnot(sum(free) > 0, total > sum(fixed))
    fixed + (total - sum(fixed)) * free / sum(free)
  }
  panels <- g$layout[grepl("^panel", g$layout$name), c("l", "t")]
  list(widths = share(g$widths, width, grid::convertWidth),
    heights = share(g$heights, height, grid::convertHeight), panels = panels)
}

# The centre of each facet panel, in points from the left edge of a page this wide.
sbd_facet_centres <- function(plot, width, height) {
  measured <- sbd_gtable_pt(plot, width, height)
  edges <- c(0, cumsum(measured$widths))
  columns <- sort(unique(measured$panels$l))
  list(centres = (edges[columns] + edges[columns + 1L]) / 2,
    panel_width = unname(measured$widths[columns[1L]]),
    panel_height = unname(measured$heights[sort(unique(measured$panels$t))[1L]]))
}

# What each column of 7G measures, drawn over it: the shape Figure 5C sets under its own x axis, in
# 5C's two greys, with the zone written on it in white. No sex: the cartoon says which part of the lobule the
# column counts, and nothing else. The three shapes are the three pieces of ONE slice - the
# pericentral wedge, the periportal ring, and both together - so the third really is the first two fused,
# and the first two are the sizes they are because that is how much of a lobule each zone is.
sbd_7g_wedges <- function(centres, panel_width) {
  len <- SBD_7G_WEDGE[["length"]]; wide <- SBD_7G_WEDGE[["width"]]; top <- SBD_7G_WEDGE[["top"]]
  shape <- SBD_7G_WEDGE_SHAPE
  band <- SBD_7G_PAGE[["height"]] - SBD_7G_PAGE[["plot"]]
  zones <- list("PC", "PP", c("PC", "PP"))
  stopifnot("The zone cartoons of Figure 7G do not sit in the middle of the band above the plot" =
    abs(top - (band - top - wide)) < .01)
  grobs <- list()
  for (index in seq_along(zones)) {
    drawn <- zones[[index]]
    # A zone alone does not reach both ends of the slice, so each piece is centred on the ink it actually
    # draws rather than on the slice it is cut from. The slice is borrowed geometry: a wider one, or a
    # narrower column, fails here instead of printing over the column next to it.
    piece <- msp_lobule_wedge_zones(0, 0, len, wide, "right", "top", shape$boundary, shape$short, drawn)
    span <- range(piece$x)
    stopifnot("A zone cartoon of Figure 7G is wider than the column it names" = diff(span) <= panel_width)
    grobs <- c(grobs, list(msp_lobule_wedge(centres[index] - mean(span), top, len, wide, shape$colours,
      towards = "right", long_side = "top", boundary = shape$boundary, short = shape$short,
      zones = drawn, labels = rep(NA_character_, length(drawn)))))
    # With both zones the periportal piece is the whole slice, so its outline is the one the name is centred on.
    outline <- piece[piece$zone == if (length(drawn) == 2L) "PP" else drawn, ]
    label <- SBD_7G_WEDGE_LABEL$names[index]; size <- SBD_7G_WEDGE_LABEL$size
    at <- centres[index] - mean(span) + sbd_centroid_x(outline$x, outline$y)
    # The name has to stay inside both slanted ends of its cartoon, at the foot and at the head of its capitals.
    ends <- vapply(wide / 2 + c(-.358, .358) * size, function(y) sbd_outline_ends(outline$x, outline$y, y), numeric(2L))
    reach <- sbd_centroid_x(outline$x, outline$y) + c(-.5, .5) * msp_width_pt(label, size)
    stopifnot("A zone name of Figure 7G runs over the edge of its cartoon" =
      reach[1L] > max(ends[1L, ]) + 1 && reach[2L] < min(ends[2L, ]) - 1)
    grobs <- c(grobs, list(msp_page_text(label, at, top + wide / 2 + .358 * size, size, "white", hjust = .5)))
  }
  grobs
}

# SD open and WD filled: the level of each sex in the features that are male- or female-biased in FCG, measured from
# their mean over all the standard-diet animals, with the two sexes of one diet joined into a segment whose length is
# the male-minus-female difference the p value tests. The panel drew that difference itself until 27 December 2026. A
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
  stopifnot("Figure 7G is missing one of its three measurements" = !anyNA(shown$set))
  points <- result$levels_by_sex[result$levels_by_sex$set %in% sets, ]
  points$set <- factor(points$set, sets)
  points$x <- unname(SBD_7G_X[paste(points$quantity, points$diet)])
  stopifnot("A measurement of Figure 7G has no place on its x axis" = !anyNA(points$x))
  colour_of <- function(set, sex) unname(mapply(function(s, x) palette[[s]][[x]], as.character(set), sex))
  points$colour <- colour_of(points$set, points$sex)
  points$fill <- ifelse(points$diet == "SD", "white", points$colour)
  # One segment for each feature set on each diet, from the female level to the male level, so that the
  # length of the segment is the sex difference the p value is computed from and where it sits says which
  # sex moved (27 December 2026, James: "does it make sense to show something other than male - female? a
  # way that preserves absolute differences?"). The segments carry no colour of their own: the two ends do.
  ends <- function(sex) points[points$sex == sex, c("set", "quantity", "diet", "x", "level")]
  bars <- merge(ends("female"), ends("male"), by = c("set", "quantity", "diet", "x"),
    suffixes = c("_female", "_male"))
  bars$set <- factor(as.character(bars$set), sets)
  stopifnot("Figure 7G no longer draws four segments in each column" = nrow(bars) == 4L * length(sets))
  tests <- result$main[result$main$set %in% sets & result$main$quantity == "half the gap", ]
  tests$set <- factor(tests$set, sets)
  tests$label <- sprintf("italic(p) == '%s'", ifelse(tests$p < .001, "<0.001", formatC(tests$p, digits = 2, format = "g", flag = "#")))
  # The columns carried three header lines until 27 December 2026: the zone, the number of features, and the
  # p value. The first two are gone (James: "you can delete the first two lines of text above each column"),
  # and a grey zone cartoon over each column now says which part of the lobule it counts. The zone name and
  # the counts are no longer printed anywhere on the panel; both stay in main.csv and belong to the legend,
  # which has to say that the first two columns count genes and the third counts lipids.
  range <- c(-.62, .8)
  stopifnot("A value of Figure 7G is outside its axis" =
    min(points$low) > range[1L] && max(points$high) < SBD_7G_P_AT - .05)
  # Red and blue meant the direction of the FCG bias until 27 December 2026; since the panel shows a level
  # for each sex rather than a difference between them, they mean the animals' sex, female red and male
  # blue. Each column keeps its own pair of shades, so the zonation reading of 24 December 2026 survives
  # the change of measure (James: "this figure should be all about zonation"): the dark pair pericentrally,
  # the light pair periportally, and the plain gonadal pair for the whole-liver lipids. Which pair of
  # segments is the FCG male-biased set and which the female-biased one is read off the data - blue above
  # red in the first, red above blue in the second - and said in the legend.
  # The open-for-SD, filled-for-WD key, moved here from Figure 6A on 24 December 2026 (James: "move the
  # closed/open circle key to 6G where it is needed ... below the bottom x axes with a nice little gap
  # in between the axis titles and the key"). It is the only thing on the page that says what an open
  # circle means, and it says it for Figure 7I below as well. Shape, not colour, so it is drawn as
  # two symbols rather than as coloured words: two black circles, two short words, no box, no title,
  # as Figure S25D already sets its own. The diet is mapped only to raise the guide; both values are
  # shape 21 and the fill stays the identity fill the points already carry. The x axis carries no tick
  # labels now that it holds four positions: the key names the diets once instead of four times.
  text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font)
  plot <- ggplot2::ggplot(points, ggplot2::aes(x, level, colour = colour)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_segment(data = bars, ggplot2::aes(x = x, xend = x, y = level_female, yend = level_male),
      inherit.aes = FALSE, colour = "grey45", linewidth = .35) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high), linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(fill = fill, shape = diet), size = 1.7, stroke = .45) +
    ggplot2::facet_wrap(~set, nrow = 1) +
    text(data = tests, ggplot2::aes(mean(SBD_7G_X), SBD_7G_P_AT, label = label), parse = TRUE, inherit.aes = FALSE, colour = "black") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::scale_shape_manual(values = c(SD = 21, WD = 21), name = NULL,
      guide = ggplot2::guide_legend(override.aes = list(colour = "black", fill = c("white", "black"), size = 1.6, stroke = .4))) +
    ggplot2::scale_x_continuous(limits = range(SBD_7G_X) + c(-.7, .7), breaks = NULL, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = seq(-.5, .5, .25), labels = msp_sparse_labels(c(-.5, 0, .5)), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "**Standard-diet**<br>centred (log2)") +
    msp_theme(8) + msp_markdown_titles("y") +
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7),
      # No strip at all now that the two header lines are gone: an empty strip would still hold its
      # 16.879 pt open, and that height is exactly what the plot gives up to the band of cartoons.
      strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
      # Set to the left and low in the panel rather than centred under it, so that it sits over
      # Figure 7I, which is drawn directly below on the same left edge (7G left 13.039, 7I left
      # 12.566) and carries no key of its own. The open-for-SD, filled-for-WD encoding is shared
      # by the two panels and is stated once here.
      legend.justification = "left",
      legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(3.2, "mm"),
      legend.key.spacing.x = grid::unit(1, "mm"), legend.key.size = grid::unit(2.6, "mm"))
  # The plot keeps the whole width of the page and its lower 113.121 pt; the cartoons are drawn on the page
  # above it, each centred on the facet panel ggplot2 reports for that column.
  region <- c(0, SBD_7G_PAGE[["height"]] - SBD_7G_PAGE[["plot"]], SBD_7G_PAGE[["width"]], SBD_7G_PAGE[["plot"]])
  facets <- sbd_facet_centres(plot, SBD_7G_PAGE[["width"]], SBD_7G_PAGE[["plot"]])
  stopifnot("Figure 7G no longer draws three columns" = length(facets$centres) == length(sets),
    # 85.341 pt since the x axis lost its tick labels on 27 December 2026; it was 75.552, the height the
    # panel had at 130 pt with its two header lines. The page did not change: the 9.79 pt the SD and WD
    # labels held under the axis went to the plotted rectangle, which is why the points have more room
    # than before although there are now eight of them to a column.
    "Figure 7G's plotted rectangle is no longer the height the page was measured for" =
      abs(facets$panel_height - 85.341) < .05)
  msp_page(SBD_7G_PAGE[["width"]], SBD_7G_PAGE[["height"]],
    sbd_7g_wedges(facets$centres, facets$panel_width), plot, region)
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

# 7I in the form of Figures 4H and S12C: median t of the species of each N-acyl chain length, red where the species
# are higher in females and blue where they are higher in males; SD open and WD filled, as in S25D. Stars mark the
# chain lengths whose mean sex difference changes with diet (diet x sex term, BH q <= 0.05 over the chain lengths).
# No shape key: Figure 7G sets open SD against filled WD in the row above, and the panel gains the 10 pt of
# plot rectangle the key would have taken. Nothing else is written in the panel either: the bold "C16" and "C22"
# beside those two chain lengths went on 27 December 2026 (James), so which chain lengths matter is read off the
# axis and from the stars, and the two the text singles out are named in the legend instead.
sbd_panel_7i <- function(result) {
  colours <- sbd_sex_colours()
  d <- result$chain_axis[result$chain_axis$contrast != "sex_diet", ]
  d$diet <- factor(sub("^sex_", "", d$contrast), levels = c("SD", "WD"))
  d$colour <- unname(colours[ifelse(d$median_t > 0, "male", "female")])
  d$fill <- ifelse(d$diet == "SD", "white", d$colour)
  tests <- result$chain_lengths[result$chain_lengths$in_bh_family, ]
  # The star marks a chain length, not one point: it says that the sex difference at that chain length is
  # not the same on the two diets, which is a statement about the pair of points standing one above the
  # other at that x. It was set in a row along the top of the panel until 27 December 2026; it is now
  # brought down to its own pair (James: "move the significance stars closer to their points and make them
  # more obvious") and set below the lower of the two, where no line of either diet passes. All three
  # starred chain lengths sit below zero, so below the pair is also away from the dashed zero line.
  # 0.66 of a chain-length unit is 3.37 pt on the 99.47 pt plotted rectangle this page draws, which clears
  # the 2.1 pt radius of a point; the asterisk's ink sits at the top of its line box, so vjust = 1 drops
  # it just under that gap. 11 pt bold, up from 9 pt plain, is the "more obvious" half.
  stars <- tests[tests$q <= .05, ]
  lowest <- vapply(stars$C, function(c) min(d$median_t[d$C == c]), 0)
  stars$y <- lowest - .66
  range <- c(-10.5, 9)
  stopifnot("A value of Figure 7I is outside its axis" = min(d$median_t) > range[1L] + 1 && max(d$median_t) < 7.8,
    "A star of Figure 7I falls off the foot of its axis" = all(stars$y - 1.4 > range[1L]),
    # Below the pair only works while the pair is below zero; above zero the star would meet the dashed line.
    "A starred chain length of Figure 7I is no longer below the zero line" = all(lowest < -.5))
  ggplot2::ggplot(d, ggplot2::aes(C, median_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = diet, linetype = diet), colour = "grey45", linewidth = .3, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(colour = colour, fill = fill, shape = diet), size = 1.5, stroke = .4) +
    ggplot2::geom_text(data = stars, ggplot2::aes(C, y, label = "*"), size = 11, size.unit = "pt", vjust = 1,
      fontface = "bold", family = manuscript_panel_font) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_linetype_manual(values = c(SD = "22", WD = "solid")) +
    ggplot2::scale_shape_manual(values = c(SD = 21, WD = 21), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(15, 27), breaks = seq(16, 26, 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-10, -5, 0, 5), labels = scales::label_number(style_negative = "minus"),
      expand = c(0, 0)) +
    ggplot2::labs(x = "**N-acyl chain length** (carbons)", y = "**Male \u2212 female** (median t)") +
    # msp_theme() and not msp_theme(7), from 27 December 2026: at 7 pt the ticks came to 5.6 pt, below the
    # 6-6.4 pt the first submission sets, and Figure 6I draws the same quantity against the same axis at 8.
    msp_theme() + msp_markdown_titles(c("x", "y"))
}

# Two significant figures, and plain exponent notation below 0.001, as the phenotype panels of Figure 6 print theirs.
sbd_p_label <- function(p) {
  text <- if (p >= .001) formatC(signif(p, 2), digits = 2, format = "fg", flag = "#") else formatC(p, digits = 2, format = "g")
  sprintf('italic(p) == "%s"', text)
}

# 7J in the box format of Figures 7B, 7C and 7E: one facet for each sex, standard against Western diet, one point
# per mouse. The p value above each pair is the diet effect in that sex in the Workflow 14 gene model.
sbd_panel_7j <- function(result, gene = "Cers6") {
  points <- result$enzyme_expression[result$enzyme_expression$gene == gene, ]
  points$facet <- factor(ifelse(points$sex == "female", "Female", "Male"), levels = c("Female", "Male"))
  points$diet <- factor(points$diet, levels = c("SD", "WD"))
  stopifnot("Figure 7J expects seven mice per sex and diet" = nrow(points) == 28L && all(table(points$facet, points$diet) == 7L))
  tests <- result$enzymes[result$enzymes$gene == gene & result$enzymes$zone == "mean of PC and PP", ]
  tests <- tests[match(c("diet_female", "diet_male"), tests$contrast), ]
  tests$facet <- factor(c("Female", "Male"), levels = c("Female", "Male"))
  tests$label <- vapply(tests$p, sbd_p_label, character(1))
  colours <- stats::setNames(unname(sbd_sex_colours()[c("female", "male")]), c("Female", "Male"))
  top <- max(points$zone_mean)
  ggplot2::ggplot(points, ggplot2::aes(diet, zone_mean, fill = facet)) +
    ggplot2::geom_boxplot(width = .55, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .08, height = 0, seed = 1L), shape = 16, size = 1) +
    msp_box_bracket(tests$facet, tests$label, y = top * 1.12, drop = top * .04) +
    ggplot2::coord_cartesian(ylim = c(0, top * 1.28), clip = "off") +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = sprintf("***%s*** expression<br>(ln normalised counts)", gene)) +
    msp_theme() + msp_box_format(colours) + msp_markdown_titles("y")
}

# The pages of Figures 7I and 7J in points; GLS_7K_PAGE in cf453_gene_lipid_stability.R is the third of their row.
SBD_7I_PAGE <- c(width = 140, height = 120)
SBD_7J_PAGE <- c(width = 128, height = 120)

sbd_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- sbd_paths()
  stopifnot(all(file.exists(paths)))
  result <- sbd_analysis(paths)
  for (name in setdiff(names(result), c("body_weight", "enzyme_expression"))) { cat("\n", name, "\n", sep = ""); print(result[[name]], row.names = FALSE, digits = 3) }
  if (validate) return(invisible(result))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  dir.create(file.path(output, "panels"))
  for (name in names(result)) utils::write.csv(result[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  manuscript_panel_graphics(sbd_panel_6g(result), file.path(output, "panels/Figure7G"),
    msp_page_mm(SBD_7G_PAGE[["width"]]), msp_page_mm(SBD_7G_PAGE[["height"]]))
  manuscript_panel_graphics(sbd_panel_s19d(result), file.path(output, "panels/FigureS25D"), 101, 46)
  manuscript_panel_graphics(sbd_panel_s19c(result), file.path(output, "panels/FigureS25C"), 62, 70)
  # The middle row of Figure 7 holds 7I, 7J and 7K, whose drawn content is equally tall. The three pages carry
  # different margins, so main_figure_layout.csv places them from their ink, with even white between them.
  manuscript_panel_graphics(sbd_panel_7i(result), file.path(output, "panels/Figure7I"),
    msp_page_mm(SBD_7I_PAGE[["width"]]), msp_page_mm(SBD_7I_PAGE[["height"]]))
  manuscript_panel_graphics(sbd_panel_7j(result), file.path(output, "panels/Figure7J"),
    msp_page_mm(SBD_7J_PAGE[["width"]]), msp_page_mm(SBD_7J_PAGE[["height"]]))
  # analysis_current() and analysis_path() resolve to absolute paths; record them relative to the
  # repository root so the promoted manifest does not carry this checkout's location (22 Dec 2026).
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figure 7G, Figure 7I, Figure 7J, Figure S25C, Figure S25D and their tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) sbd_run()
