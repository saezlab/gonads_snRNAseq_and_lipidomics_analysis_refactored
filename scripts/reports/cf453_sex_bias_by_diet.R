#!/usr/bin/env Rscript
# Figures S20B, S20D, S20E, S20F, S20G, S19D and S19E: do sex differences grow or shrink on Western diet, in which lipid classes,
# sphingolipid chain lengths and enzymes of Figure 2, and does body weight explain them?
#
# S20B. Genes and lipids that are gonadal sex-biased in the FCG cohort (BH q <= 0.05), measured in CF453: the mean
#   log2 level of each sex in the FCG male-biased and in the FCG female-biased features on each diet, with every
#   feature measured from its own mean over all the standard-diet animals of both sexes. The female and the male
#   level of one feature set on one diet are joined into a segment, so the length of a segment is the
#   male-minus-female difference and where it sits says which sex moved.
#   The tested quantity is half the gap between the two, so a shift of all features towards one sex cancels out. The
#   features are chosen in another cohort, so regression to the mean cannot produce a diet difference.
#   Genes: zone-resolved pseudobulk counts, TMM log2 CPM, drawn once for the pericentral and once for the
#   periportal zone. Lipids: log2 abundance, whole liver and not zone-resolved. The whole-hepatocyte gene
#   measurement is in main.csv for the text and is not drawn.
# Text only. Lipids that differ between the sexes on each diet (Workflow 15 contrasts sex_SD and sex_WD, q <= 0.05).
# S19E. Mean male-minus-female log2 difference of every lipid in a class, on each diet, for the Figure 1 classes with at
#   least five species in CF453 (scripts/core/lipid_classes.R). All lipids count, not only those with a sex bias in FCG.
#   BH over the classes shown.
# Tests: diet x sex term of lm(mean per mouse ~ sex * diet), as for the phenotypes in S20A and 6B. Freedman-Lane
#   permutation p values (residuals of the additive model) are saved beside them. Shuffling the diet labels themselves
#   is not valid here: it also shuffles the diet effect that both sexes share, which makes the test too conservative.
# Intervals: 95% percentile bootstrap over mice within sex and diet.
# S19D. The Workflow 14 lipid model with body weight added. Body weight is partly a result of the diet, so this is a
#   sensitivity check and not a better estimate.
# S20D. The N-acyl chain axis of Figures 3J and S7D on each diet: median limma t (Workflow 15 contrasts sex_SD and
#   sex_WD) of the chain-resolved sphingolipids of each N-acyl chain length (scripts/core/n_acyl_chain.R; lengths with
#   at least three species). The test is the one of S19E with the species of a chain length in place of the lipids
#   of a class: mean male-minus-female log2 difference on each diet and its diet x sex term, BH over the chain lengths.
#   The C16 ceramides and the C16 sphingomyelins are also tested on their own; they are not part of that BH family.
# S20E, S20F. Cers6 and Scd1 in the Workflow 14 gene model (scripts/core/cf453_standalone.R::cf6_models: natural-log
#   normalized expression of the pericentral and the periportal profile of each mouse, cell means for sex x diet x zone,
#   mouse as a block, empirical Bayes with trend and robust). The sex difference on each diet and the diet effect in each
#   sex are the zone-averaged contrasts of that fit, so their difference is the diet x sex contrast of Table S33, which
#   is checked on every run. BH over the modelled genes within each contrast. One point per mouse: the mean of its two
#   zone profiles. The same contrasts are saved for the other enzymes of the knockdown experiment (Table S15).
# S20G. The Scd1 lipid set of Figure S8D in this cohort: chain-resolved TG and DG carrying a 16:1 or 18:1 chain, beside the
#   other chain-resolved TG and DG (scripts/core/validation_enzyme_kd.R::ekd_chains, the rule of the knockdown test).
#   One point per mouse: mean over the set of log2 abundance, each lipid measured from its standard-diet mean over both
#   sexes. The test is that of S19E. The numbers the panel prints, the Western-diet shift of each sex and the
#   three-way set x diet x sex contrast the Results quote are read back from the committed
#   scd1_lipid_set_tests.csv and checked against this run, so the figure and the text cannot drift apart.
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
source("scripts/core/validation_enzyme_kd.R")   # ekd_chains
source("scripts/core/cf453_standalone.R")

sbd_paths <- function() c(
  genes = "results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/tables/sex_biased_genes_gonadectomy.csv",
  fcg_lipids = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData",
  class_order = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/enrichment/lipid_class_enrichment_gonadal.csv",
  lipids = analysis_current("cf453_direct_diet/tables/lipid_results.csv"),
  phenotype = "data/cohorts/cf453/Mouse_phenotypes.csv",
  hepatocytes = analysis_path("wdsd_hepatocytes_transport"),
  chain_axis = "results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/chain_specificity/tables/cf453_sex_effect_by_nacyl_chain.csv",
  diet_genes = "results/current/06_western_diet_and_gene_lipid_circuitry/supplementary_tables/TableS33_cf453_diet_gene_interactions.csv",
  # This script's own committed table, read back so that Figure S20G prints the published numbers rather than
  # whatever this run computes, in the way the Table S33 check above reads back the gene contrasts.
  scd1_tests = "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_sex_bias_by_diet/tables/scd1_lipid_set_tests.csv")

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
# Figure S7D, which holds the standard-diet curve of this cohort and the FCG curve.
sbd_chain_lengths <- function(lipid, sd, wd, interaction, male, western, saved) {
  carbons <- n_acyl_carbons(sd$lipid_label)
  chain <- n_acyl_lengths(carbons)
  axis <- do.call(rbind, Map(function(name, d) cbind(contrast = name,
    n_acyl_chain_axis(d$t, carbons, effect = d$effect, significant = d$q <= .05)),
    c("sex_SD", "sex_WD", "sex_diet"), list(sd, wd, interaction)))
  rownames(axis) <- NULL
  drawn <- saved[saved$cohort == "CF453", ]
  mine <- axis[axis$contrast == "sex_SD", ]
  stopifnot("The standard-diet chain axis differs from the one saved for Figure S7D" =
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
  # What Figure S20D and the text say, so that a change in the data stops here.
  at <- function(name) tests[tests$set == name, ]
  stopifnot("Figure S20D expects eight chain lengths, 12 C16 and 18 C22 species" =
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
  # The points of Figures S20E and S20F are these per-mouse means; their group means have to give the fitted contrasts.
  mean_of <- function(gene, sex, diet) mean(per_mouse$zone_mean[per_mouse$gene == gene & per_mouse$sex == sex & per_mouse$diet == diet])
  get <- function(gene, contrast) averaged[averaged$gene == gene & averaged$contrast == contrast, ]
  for (gene in SBD_ENZYMES) stopifnot("Per-mouse means do not reproduce the fitted contrasts" = max(abs(c(
    mean_of(gene, "male", "SD") - mean_of(gene, "female", "SD") - get(gene, "sex_SD")$effect,
    mean_of(gene, "male", "WD") - mean_of(gene, "female", "WD") - get(gene, "sex_WD")$effect,
    mean_of(gene, "male", "WD") - mean_of(gene, "male", "SD") - get(gene, "diet_male")$effect,
    mean_of(gene, "female", "WD") - mean_of(gene, "female", "SD") - get(gene, "diet_female")$effect))) < 1e-8)
  # What Figures S20E and S20F and the text say about Cers6 and Scd1.
  stopifnot("Cers6 is no longer female-biased on both diets, or less so on Western diet" =
      get("Cers6", "sex_SD")$high < 0 && get("Cers6", "sex_WD")$high < 0 &&
      abs(get("Cers6", "sex_WD")$effect) < abs(get("Cers6", "sex_SD")$effect),
    "Cers6 no longer rises on Western diet in males only" =
      get("Cers6", "diet_male")$effect > 0 && get("Cers6", "diet_male")$q <= .05 && get("Cers6", "diet_female")$p > .05,
    "Scd1 no longer rises on Western diet in both sexes, and more in males" =
      get("Scd1", "diet_female")$q <= .05 && get("Scd1", "diet_male")$q <= .05 &&
      get("Scd1", "diet_male")$effect > get("Scd1", "diet_female")$effect && get("Scd1", "diet_female")$effect > 0)
  list(enzymes = tests, enzyme_expression = per_mouse)
}

# The enzymes in counts per million of the whole-hepatocyte pseudobulk (TMM), averaged over the mice of each group.
sbd_enzyme_cpm <- function(counts, mice) {
  cpm <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)))[SBD_ENZYMES, mice$mouse_id]
  groups <- expand.grid(diet = c("SD", "WD"), sex = c("female", "male"), gene = SBD_ENZYMES, stringsAsFactors = FALSE)
  groups$mice <- mapply(function(d, s) sum(mice$diet == d & mice$sex == s), groups$diet, groups$sex)
  groups$mean_cpm <- mapply(function(g, d, s) mean(cpm[g, mice$diet == d & mice$sex == s]), groups$gene, groups$diet, groups$sex)
  groups[c("gene", "sex", "diet", "mice", "mean_cpm")]
}

# The Scd1 lipid set of Figure S8D and its comparison set, one mean for each mouse. label and lipid_class describe the
# rows of lipid. The third test asks whether the change of the sex difference is the same in the two sets, from the
# difference between them in each mouse: it is the three-way set x diet x sex contrast, and its change column is the
# quantity the Results quote as the extra growth of the gap in the species without a 16:1 or 18:1 chain.
# diet_female and diet_male are the Western-diet shift of the set in each sex, in log2, which the Results also quote;
# change is diet_male minus diet_female by construction, and that identity is asserted below.
SBD_SCD1_SETS <- c(with = "With 16:1 or 18:1", without = "Without")
# Every number of the committed table that this run has to reproduce, to 1e-8.
SBD_SCD1_CHECKED <- c("lipids", "SD", "SD_low", "SD_high", "WD", "WD_low", "WD_high", "change", "change_low",
  "change_high", "p", "p_freedman_lane", "diet_female", "diet_male")
sbd_scd1_lipids <- function(paths, lipid, label, lipid_class, mice, male, western) {
  chains <- ekd_chains(label)
  resolved <- lipid_class %in% c("TG", "DG") & chains$glycerolipid_chains_resolved
  sets <- list(with = which(resolved & chains$carries_16_1_or_18_1), without = which(resolved & !chains$carries_16_1_or_18_1))
  centered <- lipid - rowMeans(lipid[, !western])
  value <- t(vapply(sets, function(i) colMeans(centered[i, ]), numeric(ncol(lipid))))
  value <- rbind(value, `with minus without` = value["with", ] - value["without", ])
  # The Western-diet shift of a set within one sex. Subtracting one number per lipid cannot change it, so these are
  # the shifts in the raw log2 abundances as well as in the centred ones.
  shift <- function(v, in_male) mean(v[male == in_male & western]) - mean(v[male == in_male & !western])
  tests <- data.frame(set = c(unname(SBD_SCD1_SETS), "With minus without"), lipids = unname(c(lengths(sets), NA_integer_)),
    sbd_test(value, male, western),
    diet_female = unname(apply(value, 1L, shift, in_male = FALSE)),
    diet_male = unname(apply(value, 1L, shift, in_male = TRUE)), row.names = NULL)
  stopifnot("The Scd1 lipid set no longer holds 183 lipids beside 96" = identical(unname(lengths(sets)), c(183L, 96L)),
    "The male excess of a Scd1 lipid set no longer grows on Western diet" =
      all(tests$change[1:2] > 0 & tests$p[1:2] < .05 & tests$WD_low[1:2] > 0),
    "Glycerolipids carrying 16:1 or 18:1 no longer rise on Western diet in both sexes" =
      min(value["with", western]) > max(value["with", !western]),
    "The diet x sex term is no longer the male Western-diet shift minus the female one" =
      max(abs(tests$change - (tests$diet_male - tests$diet_female))) < 1e-10)
  # Figure S20G prints the p values of the committed table and the Results quote its estimates, so this run has to
  # reproduce it exactly; a data or code change that moved a number stops here instead of leaving the panel and the
  # text disagreeing. The same read-back as the Table S33 check in sbd_enzymes().
  saved <- utils::read.csv(paths[["scd1_tests"]])
  at <- match(tests$set, saved$set)
  stopifnot("The Scd1 lipid-set table has lost a row" = !anyNA(at) && nrow(saved) == nrow(tests),
    "The Scd1 lipid-set table has lost a column" = all(SBD_SCD1_CHECKED %in% names(saved)))
  for (column in SBD_SCD1_CHECKED) stopifnot("Figure S20G no longer matches the committed Scd1 lipid-set table" =
    identical(is.na(tests[[column]]), is.na(saved[[column]][at])) &&
      max(abs(tests[[column]] - saved[[column]][at]), na.rm = TRUE) < 1e-8)
  # Draw and publish the committed numbers themselves, not this run's copy of them.
  tests[SBD_SCD1_CHECKED] <- saved[at, SBD_SCD1_CHECKED]
  points <- do.call(rbind, lapply(names(sets), function(k) data.frame(set = SBD_SCD1_SETS[[k]], lipids = length(sets[[k]]),
    mouse_id = mice$mouse_id, sex = mice$sex, diet = mice$diet, mean_log2_from_standard_diet = unname(value[k, ]))))
  members <- data.frame(lipid = rownames(lipid), lipid_label = label, lipid_class)[unlist(sets), ]
  members$set <- rep(unname(SBD_SCD1_SETS), lengths(sets))
  list(scd1_lipid_sets = points, scd1_lipid_set_tests = tests, scd1_lipid_set_members = members)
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
  # Zone-resolved CF453. The zonation pseudobulk transport carries one periportal and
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
  # The three sets Figure S20B draws, as a level for each sex on each diet. The same sets, the same mice and the same
  # bootstrap as the rows of main.csv they are drawn beside; the p values are those of main.csv, which test half the gap.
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
    stopifnot("The per-sex levels of Figure S20B do not reproduce the differences main.csv tests" =
      max(abs(gap - from_main)) < 1e-10)
  }
  # Seven mice a sex on each diet, so the standard-diet centring is exact and the two sexes sit symmetrically
  # about zero there. Everything the panel shows beyond the gap is therefore in the Western-diet levels.
  at <- by_sex[by_sex$diet == "SD", ]
  stopifnot("The standard-diet levels of Figure S20B are not centred on zero" =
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
    sbd_enzymes(paths), list(enzyme_cpm = sbd_enzyme_cpm(counts, mice)),
    sbd_scd1_lipids(paths, as.matrix(lipid), sd$lipid_label, sd$lipid_class, mice, male, western))
}

# Colours of Figure 6E: blue, higher in males; red, higher in females. The two diets
# are told apart by msp_diet_fill(): SD filled, WD open.
sbd_sex_colours <- function() stats::setNames(unname(get_color_palette("gonadal")[c("Ovaries", "Testes")]), c("female", "male"))
sbd_points <- function(d, x_SD, x_WD, ...) {
  rbind(data.frame(x = x_SD, y = d$SD, low = d$SD_low, high = d$SD_high, diet = "SD", ...),
    data.frame(x = x_WD, y = d$WD, low = d$WD_low, high = d$WD_high, diet = "WD", ...))
}

# The four-colour zonation scheme of Figure 6 (ZONATION_GONAD_COLORS, as cf6_revised_colours in
# scripts/core/cf453_revised_figure6_plots.R draws S20C): dark red and dark blue for the pericentral zone, light red
# and light blue for the periportal one. The lipids are measured in whole liver and have no zone, so they keep the
# plain gonadal red and blue of 6E.
sbd_zone_colours <- function() {
  zone <- get_color_palette("zonation_gonad")
  list("Genes, pericentral" = c(female = unname(zone[["OPC"]]), male = unname(zone[["TPC"]])),
    "Genes, periportal" = c(female = unname(zone[["OPP"]]), male = unname(zone[["TPP"]])),
    "Lipids" = sbd_sex_colours())
}

# The page Figure S20B occupies, in points: the zone cartoons, the headings with their rules, the plot (its top and its
# height), and the diet key on one line at the foot.
SBD_LEVELS_PAGE <- c(width = 216, height = 166, top = 31, plot = 121)
SBD_LEVELS_HEAD <- c(baseline = 25.4, rule = 29, size = 8)
SBD_LEVELS_KEY_Y <- 159.5

# The four places a column of Figure S20B holds, as positions on its x axis: the two diets of the FCG male-biased
# features and then the two of the female-biased ones. The two diets of one feature set stand side by side,
# because the comparison the panel is making is between them; the 1.8 between the sets is more than twice the
# 0.8 inside one, so the four segments read as two pairs. The x axis names the feature set under each pair.
SBD_LEVELS_X <- c("FCG male-biased SD" = 1, "FCG male-biased WD" = 1.8,
  "FCG female-biased SD" = 3.6, "FCG female-biased WD" = 4.4)
# The sex of the feature set is named by its symbol alone on the first line, with "biased" centred under it on the
# second, so no hyphen is needed. The symbols stay black: red and blue inside this panel mean the sex that was
# measured, and a coloured symbol here would read as data rather than as the name of a feature set.
# The symbols are drawn in the strokes of msp_sex_symbol(), so the first line of each label is empty.
SBD_LEVELS_PAIRS <- c("FCG male-biased" = "\u2642", "FCG female-biased" = "\u2640")
SBD_LEVELS_SYMBOL_DROP <- 5.5      # points from the x axis to the middle of a symbol
SBD_LEVELS_LABEL_TOP <- 4          # points of white over the two lines of a label, which keeps the symbol clear of the word

# Where the p value is written, in the units of the y axis: above every interval, and clear of the top of the axis.
SBD_LEVELS_P_AT <- .715

# The slice of the lobule over each column, in points, and the shape Figure 4C draws under its x axis, with 4C's
# own boundary, short side and two greys. It was 48 x 12.912 pt - 4C's 55.24 x 14.86 at 0.869 - with the vein side
# at the TOP, until 28 December 2026, when James asked for "the same height and orientation as in M": the size is
# now MSP_COLUMN_SLICE_MM, the one slice Figures S20B and old 6M share (38.83 x 10.20 pt), and the vein side is at the
# bottom, as old 6M lays it. Only the cartoon changes; the colouring and the three zone names stay, and the names
# still fit, which is the measurement recorded beside that constant.
SBD_LEVELS_WEDGE <- c(msp_column_slice_pt(), top = 1)
SBD_LEVELS_WEDGE_SHAPE <- list(boundary = c(.554, .403), short = .848,
  colours = c(PC = "#666666", PP = "#BBBBBB"))

# The zone written on each cartoon, at the type size Figure 4C sets on its own slices. The ink follows the grey
# underneath it rather than the key: white on the dark pericentral wedge (#666666, 3.2:1) and black on the light
# periportal one (#BBBBBB, where white is 1.9:1 and unreadable). On the fused cartoon the name crosses the boundary,
# so it is set as runs of letters and each run takes the colour of the grey its own middle sits on.
SBD_LEVELS_WEDGE_LABEL <- list(names = c("PC", "PP", "PC+PP"), size = 7,
  ink = c(PC = "white", PP = "black"))

# The centre of area of an outline, where a name written on it looks centred, and where the outline begins and
# ends at one height, are msp_outline_centroid_x() and msp_outline_ends_x() in manuscript_panel_io.R from
# 28 December 2026: old Figure 6M writes a zone name on the same slice and has to measure it the same way.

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

# What each column of S20B measures, drawn over it: the shape Figure 4C sets under its own x axis, in
# 4C's two greys, with the zone written on it in white. The three shapes are the three pieces of ONE slice - the
# pericentral wedge, the periportal ring, and both together - so the third really is the first two fused,
# and the first two are the sizes they are because that is how much of a lobule each zone is.
sbd_levels_wedges <- function(centres, panel_width) {
  len <- SBD_LEVELS_WEDGE[["length"]]; wide <- SBD_LEVELS_WEDGE[["width"]]; top <- SBD_LEVELS_WEDGE[["top"]]
  shape <- SBD_LEVELS_WEDGE_SHAPE
  zones <- list("PC", "PP", c("PC", "PP"))
  grobs <- list()
  for (index in seq_along(zones)) {
    drawn <- zones[[index]]
    # A zone alone does not reach both ends of the slice, so each piece is centred on the ink it actually
    # draws rather than on the slice it is cut from. The slice is borrowed geometry: a wider one, or a
    # narrower column, fails here instead of printing over the column next to it.
    # The vein side is at the BOTTOM from 28 December 2026, as old Figure 6M lays the same slice, so the helper
    # measures DOWNWARDS from a corner that is now the slice's own foot: the piece's y values run from 0 to
    # -wide, and the corner the cartoon is drawn from is top + wide rather than top.
    piece <- msp_lobule_wedge_zones(0, 0, len, wide, "right", "bottom", shape$boundary, shape$short, drawn)
    span <- range(piece$x)
    stopifnot("A zone cartoon of Figure S20B is wider than the column it names" = diff(span) <= panel_width)
    grobs <- c(grobs, list(msp_lobule_wedge(centres[index] - mean(span), top + wide, len, wide, shape$colours,
      towards = "right", long_side = "bottom", boundary = shape$boundary, short = shape$short,
      zones = drawn, labels = rep(NA_character_, length(drawn)))))
    # With both zones the periportal piece is the whole slice, so its outline is the one the name is centred on.
    outline <- piece[piece$zone == if (length(drawn) == 2L) "PP" else drawn, ]
    label <- SBD_LEVELS_WEDGE_LABEL$names[index]; size <- SBD_LEVELS_WEDGE_LABEL$size
    # The name has to stay inside both slanted ends of its cartoon, at the foot and at the head of its capitals.
    # old Figure 6M writes its own zone names with the same measurement, on the same slice.
    fit <- msp_wedge_label_fit(outline, wide, label, size, depth = -1)
    at <- centres[index] - mean(span) + fit$centre
    stopifnot("A zone name of Figure S20B runs over the edge of its cartoon" = all(fit$clear > 1))
    # Where the dark wedge gives way to the light one at the height the name is set: the whole name is over one
    # zone on the first two cartoons and crosses this edge on the fused one.
    edge <- if (length(drawn) == 2L)
      msp_outline_ends_x(piece$x[piece$zone == "PC"], piece$y[piece$zone == "PC"], -wide / 2)[2L] else
      if (identical(drawn, "PC")) Inf else -Inf
    glyphs <- strsplit(label, "")[[1L]]
    # Letter by letter the widths add up to a shade more than the measured name, so they are scaled back onto it
    # and the runs sit where the single string would have sat.
    starts <- c(0, cumsum(vapply(glyphs, msp_width_pt, 0, size)))
    starts <- starts / starts[length(starts)] * msp_width_pt(label, size)
    middles <- fit$centre - msp_width_pt(label, size) / 2 +
      (starts[-length(starts)] + starts[-1L]) / 2
    ink <- unname(SBD_LEVELS_WEDGE_LABEL$ink[ifelse(middles < edge, "PC", "PP")])
    runs <- cumsum(c(TRUE, ink[-1L] != ink[-length(ink)]))
    for (run in unique(runs)) {
      take <- runs == run
      grobs <- c(grobs, list(msp_page_text(paste(glyphs[take], collapse = ""),
        at - msp_width_pt(label, size) / 2 + starts[which(take)[1L]],
        top + wide / 2 + .358 * size, size, ink[take][1L], hjust = 0)))
    }
  }
  grobs
}

# SD filled and WD open: the level of each sex in the features that are male- or female-biased in FCG, measured from
# their mean over all the standard-diet animals, with the two sexes of one diet joined into a segment whose length is
# the male-minus-female difference the p value tests. The genes are drawn once for each zone, in the colours of S20C,
# and each zone's measurement is made inside that zone: its own feature set, bootstrap and diet x sex test. The
# whole-hepatocyte gene row is in main.csv, where the text quotes it, and is not drawn.
sbd_panel_levels <- function(result) {
  sets <- c("Genes, pericentral", "Genes, periportal", "Lipids")
  page <- SBD_LEVELS_PAGE; head <- SBD_LEVELS_HEAD
  palette <- sbd_zone_colours()
  shown <- result$main[match(sets, result$main$set), ]
  stopifnot("Figure S20B is missing one of its three measurements" = !anyNA(shown$set))
  points <- result$levels_by_sex[result$levels_by_sex$set %in% sets, ]
  points$set <- factor(points$set, sets)
  points$x <- unname(SBD_LEVELS_X[paste(points$quantity, points$diet)])
  stopifnot("A measurement of Figure S20B has no place on its x axis" = !anyNA(points$x))
  colour_of <- function(set, sex) unname(mapply(function(s, x) palette[[s]][[x]], as.character(set), sex))
  points$colour <- colour_of(points$set, points$sex)
  points$fill <- msp_diet_fill(points$diet, points$colour)
  # One segment for each feature set on each diet, from the female level to the male level. The segments carry no
  # colour of their own: the two ends do.
  ends <- function(sex) points[points$sex == sex, c("set", "quantity", "diet", "x", "level")]
  bars <- merge(ends("female"), ends("male"), by = c("set", "quantity", "diet", "x"),
    suffixes = c("_female", "_male"))
  bars$set <- factor(as.character(bars$set), sets)
  stopifnot("Figure S20B no longer draws four segments in each column" = nrow(bars) == 4L * length(sets))
  tests <- result$main[result$main$set %in% sets & result$main$quantity == "half the gap", ]
  tests$set <- factor(tests$set, sets)
  tests$label <- sprintf("italic(p) == '%s'", ifelse(tests$p < .001, "<0.001", formatC(tests$p, digits = 2, format = "g", flag = "#")))
  range <- c(-.62, .8)
  stopifnot("A value of Figure S20B is outside its axis" =
    min(points$low) > range[1L] && max(points$high) < SBD_LEVELS_P_AT - .05)
  # Colour is the animals' sex, female red and male blue, in the shades of the zone: the dark pair pericentrally, the
  # light pair periportally, and the plain gonadal pair for the whole-liver lipids. Which pair of segments is the FCG
  # male-biased set and which the female-biased one is written under it, and the data have to agree: blue above red
  # in the first and red above blue in the second, on both diets.
  higher <- ifelse(bars$level_male > bars$level_female, "FCG male-biased", "FCG female-biased")
  stopifnot("A pair of Figure S20B is named for the sex that is lower in it" = all(higher == bars$quantity))
  pairs <- vapply(names(SBD_LEVELS_PAIRS), function(q) mean(SBD_LEVELS_X[paste(q, c("SD", "WD"))]), 0)
  # "biased" is wider than either symbol, and the two labels of a column stand 2.6 of its 4.8 x-units apart.
  stopifnot("The two x labels of a column of Figure S20B run into each other" =
    msp_width_pt("biased", 7) < 2.2 / 4.8 * (SBD_LEVELS_PAGE[["width"]] / 3))
  x_limits <- range(SBD_LEVELS_X) + c(-.7, .7)
  symbols <- lapply(names(pairs), function(q) ggplot2::annotation_custom(msp_sex_text(SBD_LEVELS_PAIRS[[q]],
    grid::unit((pairs[[q]] - x_limits[1L]) / diff(x_limits), "npc"), grid::unit(-SBD_LEVELS_SYMBOL_DROP - .358 * 7, "bigpts"),
    symbols = c(male = "black", female = "black"))))
  text <- function(...) ggplot2::geom_text(..., size = 7, size.unit = "pt", family = manuscript_panel_font)
  plot <- ggplot2::ggplot(points, ggplot2::aes(x, level, colour = colour)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_segment(data = bars, ggplot2::aes(x = x, xend = x, y = level_female, yend = level_male),
      inherit.aes = FALSE, colour = "grey45", linewidth = .35) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high), linewidth = .35) +
    ggplot2::geom_point(ggplot2::aes(fill = fill), shape = 21, size = 1.7, stroke = .45) +
    ggplot2::facet_wrap(~set, nrow = 1) +
    text(data = tests, ggplot2::aes(mean(SBD_LEVELS_X), SBD_LEVELS_P_AT, label = label), parse = TRUE, inherit.aes = FALSE, colour = "black") +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = x_limits, breaks = unname(pairs), labels = rep("\u00a0<br>biased", 2L), expand = c(0, 0)) +
    symbols + ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_y_continuous(limits = range, breaks = seq(-.5, .5, .25), labels = msp_sparse_labels(c(-.5, 0, .5)), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "Standard-diet centered (log2)") +
    msp_theme(8) +
    # The headings and the cartoons name the columns, so there is no strip. The x labels name a pair of segments and
    # not a position, so they carry no tick mark.
    ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.x = ggtext::element_markdown(size = 7, lineheight = .85, colour = "black", halign = .5,
        margin = ggplot2::margin(t = SBD_LEVELS_LABEL_TOP)))
  # The plot keeps the whole width of the page; the cartoons, the headings and the rules are drawn on the page above it,
  # each placed on the facet panels ggplot2 reports for its columns.
  facets <- sbd_facet_centres(plot, page[["width"]], page[["plot"]])
  stopifnot("Figure S20B no longer draws three columns" = length(facets$centres) == length(sets))
  left <- facets$centres - facets$panel_width / 2; right <- facets$centres + facets$panel_width / 2
  spans <- list(Genes = c(left[1L], right[2L]), Lipids = c(left[3L], right[3L]))
  headings <- do.call(c, lapply(names(spans), function(name) list(
    msp_page_text(name, mean(spans[[name]]), head[["baseline"]], head[["size"]], face = "bold", hjust = .5),
    msp_page_line(spans[[name]], rep(head[["rule"]], 2L), .5))))
  key <- msp_diet_key_row(c("Standard diet (SD)", "Western diet (WD)"), size = 8, radius = 3.4, gap = 16)
  stopifnot("The diet key of Figure S20B is wider than its columns" = key$width < right[3L] - left[1L],
    "The diet key of Figure S20B is no bigger than the points it explains" = 2 * 3.4 > 1.7 * ggplot2::.pt * 72.27 / 72)
  middle <- (left[1L] + right[3L]) / 2
  msp_page(page[["width"]], page[["height"]],
    c(sbd_levels_wedges(facets$centres, facets$panel_width), headings, key$draw(middle - key$width / 2, SBD_LEVELS_KEY_Y)),
    plot, c(0, page[["top"]], page[["width"]], page[["plot"]]))
}

sbd_panel_s19f <- function(result) {
  colours <- sbd_sex_colours()
  d <- result$classes
  d$x <- seq_len(nrow(d))
  offset <- .17
  points <- sbd_points(d, d$x - offset, d$x + offset)
  points$colour <- unname(colours[ifelse(points$y > 0, "male", "female")])
  points$fill <- msp_diet_fill(points$diet, points$colour)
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
      guide = ggplot2::guide_legend(override.aes = list(colour = "black", fill = c("black", "white")))) +
    ggplot2::scale_x_continuous(breaks = d$x, labels = sprintf("%s (%d)", d$lipid_class, d$lipids), expand = ggplot2::expansion(add = .6)) +
    ggplot2::scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    ggplot2::labs(x = NULL, y = "Log2 ratio") + ggplot2::coord_cartesian(clip = "off") + msp_y_end_symbols("male", "female", left = 19) + msp_theme(8) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      legend.position = "top", legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.5, "mm"))
}

sbd_panel_s19e <- function(result) {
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
    # Typographic minus, as in S20B and S19E.
    ggplot2::scale_x_continuous(labels = scales::label_number(style_negative = "minus")) +
    ggplot2::scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    ggplot2::coord_fixed(xlim = c(-limit, limit), ylim = c(-limit, limit), clip = "off") +
    # The symbols mark the direction of the diet effect on the sex difference: positive = the male-minus-female
    # difference is larger on Western diet.
    msp_x_end_symbols("female", "male", below = 15.5) + msp_y_end_symbols("male", "female", left = 20) +
    # The BOLD STAYS HERE, and in this figure only. James narrowed the rule on 28 December 2026 -
    # bold "should only be done for plots like old 2E and old 2D which show two similar measures and
    # bolding one word helps to distinguish them" - and this panel is exactly that case: both axes
    # are the same diet x sex effect in the same log2 units, on a coord_fixed square against the
    # identity line, and only "Diet x sex effect" against "Adjusted for body weight" tells the
    # reader which is which. S20B, S20D, S20G and S19E lost their bold the same day.
    ggplot2::labs(x = "**Diet × sex effect**<br>(log2)", y = "**Adjusted for body weight**<br>(log2)") +
    msp_theme(8) + msp_markdown_titles(c("x", "y")) +
    ggplot2::theme(legend.position = "top", legend.direction = "vertical", legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(1, "mm"), legend.key.spacing.y = grid::unit(.3, "mm"))
}

# S20D in the form of Figures 3J and S7D: median t of the species of each N-acyl chain length, red where the species
# are higher in females and blue where they are higher in males; SD filled and WD open, as in S19E. Stars mark the
# chain lengths whose mean sex difference changes with diet (diet x sex term, BH q <= 0.05 over the chain lengths).
# The key stands on one line over the curves and shows the line with the circle. Nothing else is written in the
# panel: which chain lengths matter is read off the axis and from the stars.
sbd_panel_chain <- function(result) {
  colours <- sbd_sex_colours()
  d <- result$chain_axis[result$chain_axis$contrast != "sex_diet", ]
  d$diet <- factor(sub("^sex_", "", d$contrast), levels = c("SD", "WD"))
  d$colour <- unname(colours[ifelse(d$median_t > 0, "male", "female")])
  d$fill <- msp_diet_fill(d$diet, d$colour)
  # Filled circles are drawn last, so that where the two diets nearly meet neither hides the line of the other.
  d <- d[order(d$diet, decreasing = TRUE), ]
  tests <- result$chain_lengths[result$chain_lengths$in_bh_family, ]
  # The star marks a chain length, not one point: the sex difference at that chain length is not the same on the two
  # diets. It is set below the lower of its two points, where no line of either diet passes. All three starred chain
  # lengths sit below zero, so below the pair is also away from the dashed zero line. 0.66 of the axis clears the
  # radius of a point; the asterisk's ink sits at the top of its line box, so vjust = 1 drops it just under that gap.
  stars <- tests[tests$q <= .05, ]
  lowest <- vapply(stars$C, function(c) min(d$median_t[d$C == c]), 0)
  stars$y <- lowest - .66
  range <- c(-10.5, 10.5)
  stopifnot("A value of Figure S20D is outside its axis" = min(d$median_t) > range[1L] + 1 && max(d$median_t) < 7.8,
    "A star of Figure S20D falls off the foot of its axis" = all(stars$y - 1.4 > range[1L]),
    # Below the pair only works while the pair is below zero; above zero the star would meet the dashed line.
    "A starred chain length of Figure S20D is no longer below the zero line" = all(lowest < -.5))
  ggplot2::ggplot(d, ggplot2::aes(C, median_t)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(group = diet, linetype = diet), colour = "grey45", linewidth = .3, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(colour = colour, fill = fill, shape = diet), size = 1.5, stroke = .4) +
    ggplot2::geom_text(data = stars, ggplot2::aes(C, y, label = "*"), size = 11, size.unit = "pt", vjust = 1,
      fontface = "bold", family = manuscript_panel_font) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_linetype_manual(values = c(SD = "solid", WD = "22")) +
    ggplot2::scale_shape_manual(values = c(SD = 21, WD = 21), guide = "none") +
    # The SD/WD key stood here until 28 December 2026. James: "drop the SD/WD key at the top because F one is very
    # close". S20B carries "Standard diet (SD)" and "Western diet (WD)" in full, and the filled/open and solid/dashed
    # convention is the same in every panel of this figure. S20B is 186 pt up the page, not in this row, so the legend
    # and not the layout is what now tells the reader which diet is which: the S20D legend sentence says it in words.
    ggplot2::scale_x_continuous(limits = c(15, 27), breaks = seq(16, 26, 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = range, breaks = c(-10, -5, 0, 5), labels = scales::label_number(style_negative = "minus"),
      expand = c(0, 0)) +
    ggplot2::labs(x = "N-acyl chain length (carbons)", y = "\u00a0<br>\u00a0") +  # two empty lines: the title is drawn, with its symbols
    ggplot2::annotation_custom(msp_sex_text("\u2642 \u2212 \u2640\n(median t)", grid::unit(-19.4, "bigpts"), grid::unit(.5, "npc"), 8,
      rot = 90, lineheight = .872)) +
    ggplot2::coord_cartesian(clip = "off") +
    msp_theme() + msp_markdown_titles("y") +
    # The x title is wider than the axis: set a little to the left, it stays on the page.
    ggplot2::theme(axis.title.x = ggtext::element_markdown(hjust = .8))
}

# S20E and S20F in the box format of Figures S20A and 6B: one facet for each sex, standard against Western diet, one point per
# mouse, filled on SD and open on WD. The p value above each pair is the diet effect in that sex in the Workflow 14 gene
# model. page is the size the panel is drawn at, against which the width of the p values is checked.
#
# from_zero says whether the y axis starts at zero. It does for S20F and it does not for S20E (James, 28 December 2026:
# "change y axis range to better emphasise differences"). Truncating is legitimate in this panel and would not be in a
# bar plot: the unit is the natural log of normalised expression, where zero is one normalised count and not an origin
# the differences are read against, and the panel draws boxes and one point per mouse, so there is no area whose length
# a cut axis would misstate. The limits are taken from the data with a small expansion rather than typed, so a data
# change moves the axis with the points instead of pushing one off the panel, and the assertion below says so.
sbd_panel_enzyme <- function(result, gene, page, from_zero = TRUE) {
  points <- result$enzyme_expression[result$enzyme_expression$gene == gene, ]
  points$facet <- factor(ifelse(points$sex == "female", "Female", "Male"), levels = c("Female", "Male"))
  points$diet <- factor(points$diet, levels = c("SD", "WD"))
  stopifnot("Figures S20E and S20F expect seven mice per sex and diet" = nrow(points) == 28L && all(table(points$facet, points$diet) == 7L))
  tests <- result$enzymes[result$enzymes$gene == gene & result$enzymes$zone == "mean of PC and PP", ]
  tests <- tests[match(c("diet_female", "diet_male"), tests$contrast), ]
  tests$facet <- factor(c("Female", "Male"), levels = c("Female", "Male"))
  colours <- stats::setNames(unname(sbd_sex_colours()[c("female", "male")]), c("Female", "Male"))
  top <- max(points$zone_mean); bottom <- min(points$zone_mean)
  # The axis, in the units of the data. From zero the span is the top value itself; truncated it is the span of the
  # mice, opened by a tenth of itself below the lowest mouse and by three tenths above the highest, which is where the
  # bracket and its p value go. Both forms put the bracket at the same fraction of the span above the data.
  span <- if (from_zero) top else top - bottom
  floor_y <- if (from_zero) 0 else bottom - .10 * span
  bracket_y <- if (from_zero) top * 1.12 else top + .13 * span
  ceiling_y <- if (from_zero) top * 1.28 else top + .32 * span
  stopifnot("A mouse of an enzyme panel of Figure 6 is outside its axis" =
    bottom > floor_y && top < bracket_y - .02 * span,
    "The bracket of an enzyme panel of Figure 6 runs off the top of its axis" = bracket_y + .07 * span < ceiling_y)
  plot <- ggplot2::ggplot(points, ggplot2::aes(diet, zone_mean, fill = facet)) +
    ggplot2::geom_boxplot(width = .55, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    msp_diet_points() +
    msp_box_bracket(tests$facet, msp_p_markdown(tests$p), y = bracket_y, drop = .04 * span, markdown = TRUE) +
    ggplot2::coord_cartesian(ylim = c(floor_y, ceiling_y), clip = "off") +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = sprintf("***%s*** expression<br>(ln normalized counts)", gene)) +
    msp_theme() + msp_box_format(colours, sex_symbols = TRUE) + msp_markdown_titles("y")
  facets <- sbd_facet_centres(plot, page[["width"]], page[["height"]])
  # An exponent is drawn at 0.8 of the type size, so the plain text is never narrower than the printed label.
  widest <- msp_width_pt(gsub("<[^>]*>|[*]", "", msp_p_markdown(tests$p)), 7)
  stopifnot("The two p values of an enzyme panel of Figure 6 run into each other" = widest < diff(facets$centres))
  plot
}

# S20G. The Western-diet response of each lipid set, one box for each sex, in two facets.
#
# Redrawn on 28 December 2026 (James: "come up with a way to show that data that better emphasises significant group
# differences", and "remove text from top of each column except p values"). It drew four raw group positions before -
# both sexes on both diets, in two facets - and both printed p values are diet x sex interactions, so the reader had
# to subtract two differences by eye to see the quantity that was tested. The axis had to run from -1 to 3 to hold the
# one group that moves far (the "with 16:1 or 18:1" pair under Western diet), which pressed the other six groups into
# a band around zero.
#
# What is drawn now is the tested quantity itself. Every mouse is measured from the mean of the standard-diet mice of
# its own sex in its own set, so a Western-diet mouse carries that set's diet response in that sex, the dashed zero
# line is the standard diet, and the distance between the two boxes of a facet IS the diet x sex interaction the p
# value above them tests. The standard-diet mice are not drawn: they are the origin. That halves the groups, so the
# set without a 16:1 or 18:1 chain is no longer crushed - its two sexes stand 0.83 log2 apart, a quarter of the axis,
# where the panel they replace showed a 0.60 log2 gap on a taller axis.
#
# The class names left the column heads for the legend when the heads were cleared that morning, and the set name and
# its species count came back to them the same evening (see the heading below); the p value stays, as asked.
sbd_panel_scd1_lipids <- function(result) {
  points <- result$scd1_lipid_sets
  sets <- unique(points[c("set", "lipids")])
  # THE COLUMNS ARE NAMED AGAIN, 28 December 2026. James: "fig. 7K: its not clear what the two
  # columns/m vs f comparisons represent so please put some concise headings above each". The class
  # names and counts went to the legend on the morning of the same day, when the heads were cleared of
  # everything but the p value - which left two unlabelled columns of boxes that the reader could only
  # tell apart by the legend. The heading is the set and its species count and nothing else, so the
  # head carries the set, its count and the interaction tested in it.
  # The count goes on its own line and "or" becomes a solidus, because the column is about 56 pt wide and the
  # name has to fit it: "With 16:1 or 18:1 (n = 183)" is 85 pt on one line and ran into the heading beside it.
  # Measured against the facet's own width below rather than left to the eye.
  sets$facet <- factor(sets$set, sets$set,
    labels = sprintf("%s<br>(n = %d)", sub(" or ", "/", sets$set, fixed = TRUE), sets$lipids))
  points$facet <- sets$facet[match(points$set, sets$set)]
  stopifnot("Figure S20G expects seven mice per sex and diet" =
    all(table(points$set, paste(points$sex, points$diet)) == 7L))
  # The standard-diet mean of a sex within a set is this panel's zero for that sex and set.
  origin <- tapply(points$mean_log2_from_standard_diet[points$diet == "SD"],
    paste(points$set, points$sex)[points$diet == "SD"], mean)
  points$y <- points$mean_log2_from_standard_diet - origin[paste(points$set, points$sex)]
  response <- points[points$diet == "WD", ]
  response$x <- unname(c(female = 1, male = 2)[response$sex])
  tests <- result$scd1_lipid_set_tests
  tests <- tests[match(sets$set, tests$set), ]
  tests$facet <- sets$facet
  tests$label <- paste0("diet × sex<br>", msp_p_markdown(tests$p))
  # The mean of each box has to be the Western-diet shift the committed table carries, because that is what the
  # printed interaction is the difference of. Subtracting one number per sex and set cannot change it; if it ever
  # does, the panel and the table have parted and the build stops here.
  drawn <- tapply(response$y, list(response$set, response$sex), mean)
  stopifnot("Figure S20G no longer draws the Western-diet shifts of the committed table" =
    max(abs(drawn[tests$set, "female"] - tests$diet_female), abs(drawn[tests$set, "male"] - tests$diet_male)) < 1e-10,
    "The two boxes of a facet of Figure S20G are no longer what its interaction tests" =
      max(abs((drawn[tests$set, "male"] - drawn[tests$set, "female"]) - tests$change)) < 1e-10)
  range <- c(-1.25, 3.3)
  stopifnot("A mouse of Figure S20G is outside its axis or behind the p value" =
    min(response$y) > range[1L] && max(response$y) < 2.6)
  colours <- sbd_sex_colours()
  under <- unique(response[c("facet", "sex", "x")])
  x_limits <- c(.35, 2.65)
  # The sex under each box, as the drawn symbol, 5.6 pt below the axis to its middle.
  symbols <- lapply(seq_len(nrow(under)), function(i) msp_sex_heading(c(female = "\u2640", male = "\u2642")[[under$sex[i]]],
    under["facet"][i, , drop = FALSE], grid::unit((under$x[i] - x_limits[1L]) / diff(x_limits), "npc"),
    grid::unit(-5.6 - .358 * 7, "bigpts"), symbols = colours))
  plot <- ggplot2::ggplot(response, ggplot2::aes(x, y, group = x, fill = sex)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = .2) +
    ggplot2::geom_boxplot(width = .62, outlier.shape = NA, linewidth = .2, median.linewidth = .2) +
    msp_diet_points() +
    ggtext::geom_richtext(data = tests, ggplot2::aes(1.5, range[2L], label = label), inherit.aes = FALSE, vjust = 1, lineheight = 1.05,
      fill = NA, label.colour = NA, label.padding = grid::unit(0, "pt"), size = 7 / ggplot2::.pt, family = manuscript_panel_font) +
    symbols +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(limits = x_limits, breaks = NULL, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = -1:2, labels = msp_minus, expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = range, clip = "off") +
    # "Western diet" and not "Western-diet" (James, 28 December 2026): the diet is a noun here, not a
    # compound modifier. The prose in the Doc still hyphenates it where it modifies a noun.
    ggplot2::labs(x = NULL, y = "Western diet response<br>(log2, from own-sex SD)") +
    msp_theme() + msp_plain_strips() + msp_markdown_titles("y") +
    ggplot2::theme(strip.text = ggtext::element_markdown(size = 7, colour = "black", lineheight = 1.05,
      margin = ggplot2::margin(0, 0, 1, 0, "mm")),
      panel.spacing.x = grid::unit(1.5, "mm"), plot.margin = ggplot2::margin(2, 2, 5.4, 2, "mm"))
  # A heading names one column, so it has to fit inside it: the two stand 4.25 pt apart and a name wider than its
  # own facet runs into its neighbour, which is what one line of "With 16:1 or 18:1 (n = 183)" did.
  columns <- sbd_facet_centres(plot, SBD_SCD1_LIPIDS_PAGE[["width"]], SBD_SCD1_LIPIDS_PAGE[["height"]])
  widest <- max(vapply(strsplit(levels(sets$facet), "<br>", fixed = TRUE),
    function(lines) max(vapply(lines, msp_width_pt, 0, size = 7)), 0))
  stopifnot("A heading of Figure S20G is wider than the column it names" = widest < columns$panel_width)
  plot
}

# The pages of Figures S20D to S20G in points: one row of the figure.
SBD_CHAIN_PAGE <- c(width = 140, height = 120)
SBD_CERS6_PAGE <- c(width = 110, height = 120)
SBD_SCD1_PAGE <- c(width = 139, height = 120)
SBD_SCD1_LIPIDS_PAGE <- c(width = 158, height = 120)

sbd_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args))) stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- sbd_paths()
  stopifnot(all(file.exists(paths)))
  result <- sbd_analysis(paths)
  for (name in setdiff(names(result), c("body_weight", "enzyme_expression", "scd1_lipid_sets", "scd1_lipid_set_members"))) { cat("\n", name, "\n", sep = ""); print(result[[name]], row.names = FALSE, digits = 3) }
  if (validate) return(invisible(result))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  dir.create(file.path(output, "panels"))
  for (name in names(result)) utils::write.csv(result[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  draw <- function(plot, name, page) manuscript_panel_graphics(plot, file.path(output, "panels", name),
    msp_page_mm(page[["width"]]), msp_page_mm(page[["height"]]))
  draw(sbd_panel_levels(result), "FigureS20B", SBD_LEVELS_PAGE)
  draw(sbd_panel_chain(result), "FigureS20D", SBD_CHAIN_PAGE)
  draw(sbd_panel_enzyme(result, "Cers6", SBD_CERS6_PAGE, from_zero = FALSE), "FigureS20E", SBD_CERS6_PAGE)
  draw(sbd_panel_enzyme(result, "Scd1", SBD_SCD1_PAGE), "FigureS20F", SBD_SCD1_PAGE)
  draw(sbd_panel_scd1_lipids(result), "FigureS20G", SBD_SCD1_LIPIDS_PAGE)
  manuscript_panel_graphics(sbd_panel_s19f(result), file.path(output, "panels/FigureS19E"), 101, 46)
  manuscript_panel_graphics(sbd_panel_s19e(result), file.path(output, "panels/FigureS19D"), 62, 70)
  # analysis_current() and analysis_path() resolve to absolute paths; record them relative to the
  # repository root so the promoted manifest does not carry this checkout's location.
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  message("Wrote Figures S20B, S20D, S20E, S20F, S20G, S19D, S19E and their tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) sbd_run()
