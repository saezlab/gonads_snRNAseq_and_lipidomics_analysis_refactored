#!/usr/bin/env Rscript
# Workflow 42 (revision control, Task 8): MALDI-MSI contrasts resampled at the core and the mouse level.
#
# Plan and prespecified decision rules: docs/workflow_plans/42_maldi_resampled_contrasts.md.
# The plan was fixed before any statistic here was computed; no threshold is revised after a result.
#
# Reviewer concern: the Figure 4H contrasts might treat MALDI pixels as independent replicates, so that
# many measurements of the same tissue core and the same animal pseudo-replicate.
#
# What this script does
#   A  Unit audit: which unit every Figure 4H statistic is computed on, and the pixels behind each mean.
#   B  Mouse-level (= core-level) bootstrap of the Figure 4H effects and category counts, 95 % intervals.
#   C  Leave-one-mouse-out refits.
#   D  Pixel-count-weighted versus equal-weight aggregation.
#   E  Pixel-level versus mouse-level testing where tracked per-pixel intensities exist
#      (taurocholate m/z 514.28, Experiment 4; the four Figure 4 lipids, Experiment 2).
#   F  Per-ion power at the mouse level (BH q < 0.05 counts, reported including zeros).
#   G  The n behind Figure 4G, counted from the tracked tables and cross-checked against Table S30.
#
# Inputs are the tracked tables under data/maldi_msi (see its README). The read-only upload folder
# DO-0012/maldi_msi is never read or written here. Nothing under data/, results/current/ or
# results/figure_panels/ is written.
#
# Usage: Rscript scripts/workflows/42_maldi_resampled_contrasts.R --output=FRESH_DIRECTORY
#        Rscript scripts/workflows/42_maldi_resampled_contrasts.R --validate-only

if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/maldi_msi/maldi_msi_analysis.R")

TASK08_SEED <- 42L
TASK08_B <- 2000L
TASK08_CATEGORIES <- names(MALDI_ZONE_SEX_COLOURS)[1:4]
TASK08_PUBLISHED <- "results/current/05_pericentral_and_periportal_hepatocyte_bias/maldi_msi"
TASK08_TAUROCHOLATE <- "rms_514.28"

# Prespecified decision rules (docs/workflow_plans/42_maldi_resampled_contrasts.md, section 3).
TASK08_RULES <- data.frame(
  rule = c("R1", "R2a", "R2b", "R3", "R4", "R5"),
  statement = c(
    "Every Figure 4H statistic takes one value per ion x mouse x zone, and the reproduction from core_zone_means.csv matches the published log2FC to < 1e-4",
    "At least 80 % of unflagged ions keep their published category in at least half of the bootstrap replicates",
    "Among ions in one of the four zoned-and-sex-biased quadrants, at least 80 % keep the sign of the combined zonation effect in at least 95 % of replicates",
    "Removing any one mouse changes none of the four category counts by more than 25 % of its published value",
    "Pearson correlation between pixel-weighted and equal-weight combined effects >= 0.99 for both effects",
    "The pixel-level p value is smaller than the mouse-level p value by more than three orders of magnitude at a comparable effect size"),
  stringsAsFactors = FALSE)

# ---------------------------------------------------------------- tidy statistics accumulator

t08_rows <- new.env(parent = emptyenv())
t08_rows$list <- list()

t08_record <- function(analysis, quantity, estimate, ci_low = NA_real_, ci_high = NA_real_,
                       zone_method = NA_character_, scope = NA_character_, id = NA_character_,
                       mz = NA_real_, n_units = NA_integer_, note = NA_character_) {
  t08_rows$list[[length(t08_rows$list) + 1L]] <- data.frame(
    analysis = analysis, zone_method = zone_method, scope = scope, id = as.character(id), mz = as.numeric(mz),
    quantity = quantity, estimate = as.numeric(estimate), ci_low = as.numeric(ci_low),
    ci_high = as.numeric(ci_high), n_units = as.integer(n_units), note = note, stringsAsFactors = FALSE)
  invisible(NULL)
}

# ---------------------------------------------------------------- effects on a set of mice

# Zone matrices (ions x mice) for one sex, in the order of `cores`.
t08_zone_matrices <- function(means, ids, cores) {
  list(pc = maldi_zone_matrix(means, ids, cores, "pericentral"),
       pp = maldi_zone_matrix(means, ids, cores, "periportal"))
}

# Equal-weight (default) or weighted mean across mice, then the manuscript's log2 ratio of means.
t08_lfc <- function(a, b, weights_a = NULL, weights_b = NULL) {
  mean_a <- if (is.null(weights_a)) rowMeans(a) else as.vector(a %*% weights_a) / sum(weights_a)
  mean_b <- if (is.null(weights_b)) rowMeans(b) else as.vector(b %*% weights_b) / sum(weights_b)
  log2((mean_a + MALDI_EPS) / (mean_b + MALDI_EPS))
}

# The four published log2 fold changes and the two combined effects, for a given set of mice per sex.
t08_effects <- function(mats_f, mats_m, weights = NULL) {
  w <- function(part, sex) if (is.null(weights)) NULL else weights[[sex]][[part]]
  zone_f <- t08_lfc(mats_f$pc, mats_f$pp, w("pc", "female"), w("pp", "female"))
  zone_m <- t08_lfc(mats_m$pc, mats_m$pp, w("pc", "male"), w("pp", "male"))
  sex_pc <- t08_lfc(mats_f$pc, mats_m$pc, w("pc", "female"), w("pc", "male"))
  sex_pp <- t08_lfc(mats_f$pp, mats_m$pp, w("pp", "female"), w("pp", "male"))
  list(zone_f = zone_f, zone_m = zone_m, sex_pc = sex_pc, sex_pp = sex_pp,
       zonation = (zone_f + zone_m) / 2, sex = (sex_pc + sex_pp) / 2)
}

# The manuscript's text rule, applied to combined effects.
t08_category <- function(zonation, sex) {
  zone_pass <- abs(zonation) > MALDI_ZONE_THRESHOLD
  sex_pass <- abs(sex) > MALDI_SEX_THRESHOLD
  ifelse(sex_pass & zone_pass, paste(ifelse(sex > 0, "Female", "Male"), ifelse(zonation > 0, "pericentral", "periportal")),
    ifelse(sex_pass, paste0(ifelse(sex > 0, "Female", "Male"), ", sex only"), "Not sex-biased"))
}

t08_counts <- function(category) as.integer(table(factor(category, levels = TASK08_CATEGORIES)))

t08_subset <- function(mats, keep) lapply(mats, function(m) m[keep, , drop = FALSE])

# ---------------------------------------------------------------- A: unit audit

t08_unit_audit <- function(means, samples, stats_published, output) {
  pixels <- unique(means[, c("zone_method", "core", "zone", "n_pixels")])
  pixels$sex <- samples$sex[match(pixels$core, samples$core)]
  pixels$mouse_note <- samples$mouse_note[match(pixels$core, samples$core)]
  pixels$ions_averaged <- vapply(seq_len(nrow(pixels)), function(i)
    sum(means$zone_method == pixels$zone_method[i] & means$core == pixels$core[i] & means$zone == pixels$zone[i]),
    integer(1))
  utils::write.csv(pixels[order(pixels$zone_method, pixels$core, pixels$zone), ],
    file.path(output, "A_unit_audit_pixels_per_mean.csv"), row.names = FALSE)
  for (i in seq_len(nrow(pixels))) {
    t08_record("A_unit_audit", "tissue_pixels_behind_one_mean", pixels$n_pixels[i], zone_method = pixels$zone_method[i],
      scope = paste(pixels$sex[i], pixels$zone[i]), id = pixels$core[i], n_units = 1L,
      note = "one mean intensity per ion x mouse x zone; this many pixels are averaged into it")
  }
  published <- utils::read.csv(file.path(TASK08_PUBLISHED, "source_data", "Figure4H_points.csv"),
    colClasses = c(id = "character"), stringsAsFactors = FALSE)
  ours <- stats_published[!stats_published$flagged, c("id", "zonation_log2fc_combined", "sex_log2fc_combined", "category")]
  stopifnot(setequal(ours$id, published$id))
  j <- match(ours$id, published$id)
  delta_zone <- max(abs(ours$zonation_log2fc_combined - published$zonation_log2fc_combined[j]))
  delta_sex <- max(abs(ours$sex_log2fc_combined - published$sex_log2fc_combined[j]))
  category_mismatch <- sum(ours$category != published$category[j])
  t08_record("A_unit_audit", "max_abs_difference_from_published_zonation_log2fc", delta_zone,
    zone_method = "fish_zone", scope = "497 unflagged ions", n_units = nrow(ours),
    note = "reproduction of Figure 4H from core_zone_means.csv")
  t08_record("A_unit_audit", "max_abs_difference_from_published_sex_log2fc", delta_sex,
    zone_method = "fish_zone", scope = "497 unflagged ions", n_units = nrow(ours),
    note = "reproduction of Figure 4H from core_zone_means.csv")
  t08_record("A_unit_audit", "ions_whose_published_category_changed", category_mismatch,
    zone_method = "fish_zone", scope = "497 unflagged ions", n_units = nrow(ours))
  list(max_delta = max(delta_zone, delta_sex), category_mismatch = category_mismatch, pixels = pixels)
}

# ---------------------------------------------------------------- B: mouse-level bootstrap

t08_bootstrap <- function(mats_f, mats_m, point, method, output) {
  n_f <- ncol(mats_f$pc); n_m <- ncol(mats_m$pc)
  n_ions <- nrow(mats_f$pc)
  set.seed(TASK08_SEED)
  zonation <- matrix(NA_real_, TASK08_B, n_ions)
  sex <- matrix(NA_real_, TASK08_B, n_ions)
  same_category <- matrix(FALSE, TASK08_B, n_ions)
  counts <- matrix(NA_integer_, TASK08_B, length(TASK08_CATEGORIES))
  for (b in seq_len(TASK08_B)) {
    take_f <- sample.int(n_f, n_f, replace = TRUE)
    take_m <- sample.int(n_m, n_m, replace = TRUE)
    # Pericentral and periportal of the same mouse are resampled together: the mouse is the unit.
    effects <- t08_effects(lapply(mats_f, function(m) m[, take_f, drop = FALSE]),
                           lapply(mats_m, function(m) m[, take_m, drop = FALSE]))
    zonation[b, ] <- effects$zonation
    sex[b, ] <- effects$sex
    category <- t08_category(effects$zonation, effects$sex)
    same_category[b, ] <- category == point$category
    counts[b, ] <- t08_counts(category)
  }
  quantiles <- function(m) t(apply(m, 2, stats::quantile, probs = c(.025, .975), names = FALSE))
  q_zone <- quantiles(zonation); q_sex <- quantiles(sex)
  table <- data.frame(id = point$id, mz = point$mz, category = point$category,
    zonation_log2fc_combined = point$zonation, zonation_ci_low = q_zone[, 1], zonation_ci_high = q_zone[, 2],
    zonation_sign_stability = colMeans(sign(zonation) == rep(sign(point$zonation), each = TASK08_B)),
    sex_log2fc_combined = point$sex, sex_ci_low = q_sex[, 1], sex_ci_high = q_sex[, 2],
    sex_sign_stability = colMeans(sign(sex) == rep(sign(point$sex), each = TASK08_B)),
    category_stability = colMeans(same_category), stringsAsFactors = FALSE)
  utils::write.csv(table, file.path(output, sprintf("B_bootstrap_ions_%s.csv", method)), row.names = FALSE)
  count_table <- data.frame(category = TASK08_CATEGORIES, published_count = t08_counts(point$category),
    bootstrap_median = apply(counts, 2, stats::median),
    bootstrap_ci_low = apply(counts, 2, stats::quantile, probs = .025, names = FALSE),
    bootstrap_ci_high = apply(counts, 2, stats::quantile, probs = .975, names = FALSE), stringsAsFactors = FALSE)
  utils::write.csv(count_table, file.path(output, sprintf("B_bootstrap_category_counts_%s.csv", method)), row.names = FALSE)
  for (i in seq_len(nrow(table))) {
    t08_record("B_bootstrap_mouse_level", "zonation_log2fc_combined", table$zonation_log2fc_combined[i],
      table$zonation_ci_low[i], table$zonation_ci_high[i], method, "ion", table$id[i], table$mz[i], n_f + n_m,
      "percentile bootstrap over mice within sex")
    t08_record("B_bootstrap_mouse_level", "sex_log2fc_combined", table$sex_log2fc_combined[i],
      table$sex_ci_low[i], table$sex_ci_high[i], method, "ion", table$id[i], table$mz[i], n_f + n_m,
      "percentile bootstrap over mice within sex")
    t08_record("B_bootstrap_mouse_level", "category_stability", table$category_stability[i],
      zone_method = method, scope = "ion", id = table$id[i], mz = table$mz[i], n_units = TASK08_B,
      note = paste("fraction of bootstrap replicates keeping category:", table$category[i]))
  }
  for (i in seq_len(nrow(count_table))) {
    t08_record("B_bootstrap_mouse_level", "category_count", count_table$published_count[i],
      count_table$bootstrap_ci_low[i], count_table$bootstrap_ci_high[i], method, count_table$category[i],
      n_units = n_f + n_m, note = sprintf("bootstrap median %.1f over %d replicates", count_table$bootstrap_median[i], TASK08_B))
  }
  zoned <- point$category %in% TASK08_CATEGORIES
  r2a <- mean(table$category_stability >= .5)
  r2b <- if (any(zoned)) mean(table$zonation_sign_stability[zoned] >= .95) else NA_real_
  t08_record("B_bootstrap_mouse_level", "fraction_ions_category_stability_at_least_0.5", r2a,
    zone_method = method, scope = "497 unflagged ions", n_units = nrow(table), note = "prespecified rule R2a, pass if >= 0.80")
  t08_record("B_bootstrap_mouse_level", "fraction_quadrant_ions_zonation_sign_stability_at_least_0.95", r2b,
    zone_method = method, scope = "ions in the four quadrants", n_units = sum(zoned), note = "prespecified rule R2b, pass if >= 0.80")
  list(table = table, counts = count_table, r2a = r2a, r2b = r2b, n_quadrant = sum(zoned))
}

# ---------------------------------------------------------------- C: leave one mouse out

t08_lomo <- function(mats_f, mats_m, point, samples, method, output) {
  female <- colnames(mats_f$pc); male <- colnames(mats_m$pc)
  rows <- lapply(c(female, male), function(core) {
    drop_f <- setdiff(female, core); drop_m <- setdiff(male, core)
    effects <- t08_effects(lapply(mats_f, function(m) m[, drop_f, drop = FALSE]),
                           lapply(mats_m, function(m) m[, drop_m, drop = FALSE]))
    category <- t08_category(effects$zonation, effects$sex)
    counts <- t08_counts(category)
    data.frame(dropped_core = core, dropped_sex = samples$sex[samples$core == core],
      n_female = length(drop_f), n_male = length(drop_m),
      pearson_zonation = stats::cor(effects$zonation, point$zonation),
      spearman_zonation = stats::cor(effects$zonation, point$zonation, method = "spearman"),
      pearson_sex = stats::cor(effects$sex, point$sex),
      spearman_sex = stats::cor(effects$sex, point$sex, method = "spearman"),
      ions_changing_category = sum(category != point$category),
      stats::setNames(as.data.frame(as.list(counts)), gsub("[ ,]+", "_", TASK08_CATEGORIES)),
      stringsAsFactors = FALSE, check.names = FALSE)
  })
  table <- do.call(rbind, rows)
  published <- t08_counts(point$category)
  worst <- max(abs(as.matrix(table[, gsub("[ ,]+", "_", TASK08_CATEGORIES)]) -
    matrix(published, nrow(table), length(published), byrow = TRUE)) /
    matrix(published, nrow(table), length(published), byrow = TRUE))
  utils::write.csv(table, file.path(output, sprintf("C_leave_one_mouse_out_%s.csv", method)), row.names = FALSE)
  for (i in seq_len(nrow(table))) {
    for (quantity in c("pearson_zonation", "spearman_zonation", "pearson_sex", "spearman_sex", "ions_changing_category")) {
      t08_record("C_leave_one_mouse_out", quantity, table[[quantity]][i], zone_method = method,
        scope = paste("dropped", table$dropped_sex[i], "mouse"), id = table$dropped_core[i],
        n_units = table$n_female[i] + table$n_male[i], note = "versus the full six-mouse estimate")
    }
    for (k in seq_along(TASK08_CATEGORIES)) {
      t08_record("C_leave_one_mouse_out", "category_count", table[[gsub("[ ,]+", "_", TASK08_CATEGORIES)[k]]][i],
        zone_method = method, scope = TASK08_CATEGORIES[k], id = table$dropped_core[i],
        n_units = table$n_female[i] + table$n_male[i],
        note = sprintf("published %d; dropped core %s", published[k], table$dropped_core[i]))
    }
  }
  t08_record("C_leave_one_mouse_out", "largest_relative_change_in_any_category_count", worst, zone_method = method,
    scope = "six refits", n_units = 6L, note = "prespecified rule R3, pass if <= 0.25")
  list(table = table, worst = worst)
}

# ---------------------------------------------------------------- D: pixel-count weighting

t08_weighted <- function(means, ids, samples, point, method, output) {
  weight <- function(cores, zone) {
    part <- unique(means[means$zone == zone & means$core %in% cores, c("core", "n_pixels")])
    stats::setNames(part$n_pixels[match(cores, part$core)], cores)
  }
  female <- samples$core[samples$sex == "Female"]; male <- samples$core[samples$sex == "Male"]
  mats_f <- t08_zone_matrices(means, ids, female); mats_m <- t08_zone_matrices(means, ids, male)
  weights <- list(female = list(pc = weight(female, "pericentral"), pp = weight(female, "periportal")),
                  male = list(pc = weight(male, "pericentral"), pp = weight(male, "periportal")))
  effects <- t08_effects(mats_f, mats_m, weights)
  category <- t08_category(effects$zonation, effects$sex)
  table <- data.frame(id = point$id, mz = point$mz, equal_weight_zonation = point$zonation,
    pixel_weighted_zonation = effects$zonation, equal_weight_sex = point$sex, pixel_weighted_sex = effects$sex,
    equal_weight_category = point$category, pixel_weighted_category = category, stringsAsFactors = FALSE)
  utils::write.csv(table, file.path(output, sprintf("D_pixel_weighted_%s.csv", method)), row.names = FALSE)
  r_zone <- stats::cor(effects$zonation, point$zonation)
  r_sex <- stats::cor(effects$sex, point$sex)
  t08_record("D_pixel_weighting", "pearson_r_zonation_weighted_vs_equal", r_zone, zone_method = method,
    scope = "497 unflagged ions", n_units = nrow(table), note = "prespecified rule R4, pass if >= 0.99")
  t08_record("D_pixel_weighting", "pearson_r_sex_weighted_vs_equal", r_sex, zone_method = method,
    scope = "497 unflagged ions", n_units = nrow(table), note = "prespecified rule R4, pass if >= 0.99")
  t08_record("D_pixel_weighting", "ions_changing_category", sum(category != point$category), zone_method = method,
    scope = "497 unflagged ions", n_units = nrow(table))
  published <- t08_counts(point$category); weighted_counts <- t08_counts(category)
  for (k in seq_along(TASK08_CATEGORIES)) {
    t08_record("D_pixel_weighting", "category_count_pixel_weighted", weighted_counts[k], zone_method = method,
      scope = TASK08_CATEGORIES[k], n_units = nrow(table), note = sprintf("equal weight %d", published[k]))
  }
  list(r_zone = r_zone, r_sex = r_sex, changed = sum(category != point$category), counts = weighted_counts)
}

# ---------------------------------------------------------------- E: pixel versus mouse level

t08_ci <- function(test) as.numeric(test$conf.int)

t08_pixel_vs_mouse <- function(paths, samples, sections, output) {
  rows <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)

  # Experiment 4, taurocholate m/z 514.28: the only ion with tracked per-pixel intensities for all six cores.
  pixels <- utils::read.csv(paths[["expt4/pixels.csv.gz"]], colClasses = c(core = "character"), stringsAsFactors = FALSE)
  pixels <- pixels[pixels$tissue_pixel == 1 & pixels$fish_zone %in% c("pericentral", "periportal"), , drop = FALSE]
  pixels$sex <- samples$sex[match(pixels$core, samples$core)]
  stopifnot(!anyNA(pixels$sex), TASK08_TAUROCHOLATE %in% names(pixels))
  value <- pixels[[TASK08_TAUROCHOLATE]]
  for (sex in c("Female", "Male", "Both sexes")) {
    keep <- if (sex == "Both sexes") rep(TRUE, nrow(pixels)) else pixels$sex == sex
    pc <- value[keep & pixels$fish_zone == "pericentral"]
    pp <- value[keep & pixels$fish_zone == "periportal"]
    pixel_test <- stats::t.test(pc, pp, var.equal = FALSE)
    cores <- unique(pixels$core[keep])
    mouse_pc <- vapply(cores, function(c) mean(value[pixels$core == c & pixels$fish_zone == "pericentral"]), numeric(1))
    mouse_pp <- vapply(cores, function(c) mean(value[pixels$core == c & pixels$fish_zone == "periportal"]), numeric(1))
    mouse_test <- stats::t.test(mouse_pc, mouse_pp, paired = TRUE)
    add(experiment = "Experiment 4", ion = "taurocholate m/z 514.28", contrast = "pericentral vs periportal",
      scope = sex, level = "pixel (pseudo-replicated)", n_units = length(pc) + length(pp),
      estimate = unname(diff(rev(pixel_test$estimate))), ci_low = t08_ci(pixel_test)[1], ci_high = t08_ci(pixel_test)[2],
      p_value = pixel_test$p.value, log2fc = log2((mean(pc) + MALDI_EPS) / (mean(pp) + MALDI_EPS)))
    add(experiment = "Experiment 4", ion = "taurocholate m/z 514.28", contrast = "pericentral vs periportal",
      scope = sex, level = "mouse (Figure 4H design)", n_units = length(cores),
      estimate = unname(mouse_test$estimate), ci_low = t08_ci(mouse_test)[1], ci_high = t08_ci(mouse_test)[2],
      p_value = mouse_test$p.value, log2fc = log2((mean(mouse_pc) + MALDI_EPS) / (mean(mouse_pp) + MALDI_EPS)))
  }
  # Sex contrast per zone, same two levels.
  for (zone in c("pericentral", "periportal")) {
    keep <- pixels$fish_zone == zone
    f <- value[keep & pixels$sex == "Female"]; m <- value[keep & pixels$sex == "Male"]
    pixel_test <- stats::t.test(f, m, var.equal = FALSE)
    mouse_value <- function(sex) vapply(samples$core[samples$sex == sex],
      function(c) mean(value[pixels$core == c & keep]), numeric(1))
    mf <- mouse_value("Female"); mm <- mouse_value("Male")
    mouse_test <- stats::t.test(mf, mm, var.equal = FALSE)
    add(experiment = "Experiment 4", ion = "taurocholate m/z 514.28", contrast = "female vs male",
      scope = zone, level = "pixel (pseudo-replicated)", n_units = length(f) + length(m),
      estimate = unname(diff(rev(pixel_test$estimate))), ci_low = t08_ci(pixel_test)[1], ci_high = t08_ci(pixel_test)[2],
      p_value = pixel_test$p.value, log2fc = log2((mean(f) + MALDI_EPS) / (mean(m) + MALDI_EPS)))
    add(experiment = "Experiment 4", ion = "taurocholate m/z 514.28", contrast = "female vs male",
      scope = zone, level = "mouse (Figure 4H design)", n_units = length(mf) + length(mm),
      estimate = unname(diff(rev(mouse_test$estimate))), ci_low = t08_ci(mouse_test)[1], ci_high = t08_ci(mouse_test)[2],
      p_value = mouse_test$p.value, log2fc = log2((mean(mf) + MALDI_EPS) / (mean(mm) + MALDI_EPS)))
  }
  rm(pixels); invisible(gc(verbose = FALSE))

  # Experiment 2: one whole section per sex, four Figure 4 lipids with tracked per-pixel intensities.
  # With one mouse per sex there is no mouse-level test; the pixel-level p values below are reported
  # only to show how small they become when pixels are treated as units.
  pixels2 <- utils::read.csv(paths[["expt2/pixels.csv.gz"]], stringsAsFactors = FALSE)
  pixels2 <- pixels2[pixels2$tissue_pixel == 1 & pixels2$fish_zone %in% c("pericentral", "periportal"), , drop = FALSE]
  pixels2$sex <- sections$sex[match(pixels2$section, sections$section)]
  for (k in seq_len(nrow(MALDI_FIG4))) {
    column <- MALDI_FIG4$expt2_pixel_column[k]
    for (sex in c("Female", "Male")) {
      keep <- pixels2$sex == sex
      pc <- pixels2[[column]][keep & pixels2$fish_zone == "pericentral"]
      pp <- pixels2[[column]][keep & pixels2$fish_zone == "periportal"]
      test <- stats::t.test(pc, pp, var.equal = FALSE)
      add(experiment = "Experiment 2", ion = MALDI_FIG4$lipid[k], contrast = "pericentral vs periportal",
        scope = sex, level = "pixel (pseudo-replicated; n = 1 mouse)", n_units = length(pc) + length(pp),
        estimate = unname(diff(rev(test$estimate))), ci_low = t08_ci(test)[1], ci_high = t08_ci(test)[2],
        p_value = test$p.value, log2fc = log2((mean(pc) + MALDI_EPS) / (mean(pp) + MALDI_EPS)))
    }
  }
  rm(pixels2); invisible(gc(verbose = FALSE))

  table <- do.call(rbind, rows)
  utils::write.csv(table, file.path(output, "E_pixel_vs_mouse_level.csv"), row.names = FALSE)
  for (i in seq_len(nrow(table))) {
    t08_record("E_pixel_vs_mouse", "difference_in_means", table$estimate[i], table$ci_low[i], table$ci_high[i],
      zone_method = "fish_zone", scope = paste(table$experiment[i], table$ion[i], table$contrast[i], table$scope[i],
        table$level[i], sep = " | "), n_units = table$n_units[i], note = sprintf("log2 ratio %.4f", table$log2fc[i]))
    t08_record("E_pixel_vs_mouse", "p_value", table$p_value[i], zone_method = "fish_zone",
      scope = paste(table$experiment[i], table$ion[i], table$contrast[i], table$scope[i], table$level[i], sep = " | "),
      n_units = table$n_units[i], note = "two-sided t-test")
  }
  # A pixel-level p value can underflow double precision (reported as 0). Floor it at the smallest
  # normal double so the inflation is a finite, conservative lower bound. This is a reporting fix for
  # an underflow, not a change to the prespecified R5 threshold of three orders of magnitude.
  floor_p <- function(p) pmax(p, .Machine$double.xmin)
  both <- table[table$experiment == "Experiment 4" & table$scope == "Both sexes", ]
  orders <- log10(floor_p(both$p_value[both$level == "mouse (Figure 4H design)"])) -
    log10(floor_p(both$p_value[both$level == "pixel (pseudo-replicated)"]))
  t08_record("E_pixel_vs_mouse", "orders_of_magnitude_p_inflation_taurocholate_zonation", orders,
    zone_method = "fish_zone", scope = "Experiment 4, both sexes", n_units = 6L,
    note = paste("prespecified rule R5, declared anticonservative if > 3;",
      "lower bound, the pixel-level p underflows double precision (< 2.2e-308)"))
  # The sex contrast is the sharper demonstration: null between mice, strongly "significant" between pixels.
  sex_rows <- table[table$contrast == "female vs male", ]
  for (zone in unique(sex_rows$scope)) {
    part <- sex_rows[sex_rows$scope == zone, ]
    t08_record("E_pixel_vs_mouse", "orders_of_magnitude_p_inflation_taurocholate_sex",
      log10(floor_p(part$p_value[part$level == "mouse (Figure 4H design)"])) -
        log10(floor_p(part$p_value[part$level == "pixel (pseudo-replicated)"])),
      zone_method = "fish_zone", scope = paste("Experiment 4,", zone), n_units = 6L,
      note = "the mouse-level test of this contrast is null; the pixel-level test is not")
  }
  list(table = table, orders = orders)
}

# ---------------------------------------------------------------- F: mouse-level power

t08_power <- function(stats_table, method, output) {
  contrasts <- c("pericentral_vs_periportal_female", "pericentral_vs_periportal_male",
                 "female_vs_male_pericentral", "female_vs_male_periportal", "interaction")
  keep <- !stats_table$flagged
  rows <- do.call(rbind, lapply(contrasts, function(contrast) {
    q <- stats_table[[paste0("padj_", contrast)]][keep]
    p <- stats_table[[paste0("pval_", contrast)]][keep]
    data.frame(contrast = contrast, ions = sum(keep), q_below_0.05 = sum(q < .05, na.rm = TRUE),
      q_below_0.10 = sum(q < .10, na.rm = TRUE), nominal_p_below_0.05 = sum(p < .05, na.rm = TRUE),
      smallest_q = min(q, na.rm = TRUE), stringsAsFactors = FALSE)
  }))
  utils::write.csv(rows, file.path(output, sprintf("F_mouse_level_power_%s.csv", method)), row.names = FALSE)
  for (i in seq_len(nrow(rows))) {
    for (quantity in c("q_below_0.05", "q_below_0.10", "nominal_p_below_0.05", "smallest_q")) {
      t08_record("F_mouse_level_power", quantity, rows[[quantity]][i], zone_method = method,
        scope = rows$contrast[i], n_units = rows$ions[i], note = "three mice per sex; BH across unflagged ions")
    }
  }
  rows
}

# ---------------------------------------------------------------- G: the n behind Figure 4G

t08_figure4g_n <- function(samples, sections, paths, output) {
  pixels4 <- utils::read.csv(paths[["expt4/pixels.csv.gz"]], colClasses = c(core = "character"), stringsAsFactors = FALSE)
  pixels2 <- utils::read.csv(paths[["expt2/pixels.csv.gz"]], stringsAsFactors = FALSE)
  rows <- data.frame(
    quantity = c("Experiment 4: mice (one TMA core each)", "Experiment 4: female mice", "Experiment 4: male mice",
      "Experiment 4: TMA cores", "Experiment 4: MALDI pixels (all)", "Experiment 4: tissue pixels zoned by FISH",
      "Experiment 2: mice (one whole section each)", "Experiment 2: female mice", "Experiment 2: male mice",
      "Experiment 2: MALDI pixels (all)", "Experiment 2: tissue pixels zoned by FISH"),
    value = c(nrow(samples), sum(samples$sex == "Female"), sum(samples$sex == "Male"),
      length(unique(samples$core)), nrow(pixels4),
      sum(pixels4$tissue_pixel == 1 & pixels4$fish_zone %in% c("pericentral", "periportal")),
      nrow(sections), sum(sections$sex == "Female"), sum(sections$sex == "Male"), nrow(pixels2),
      sum(pixels2$tissue_pixel == 1 & pixels2$fish_zone %in% c("pericentral", "periportal"))),
    source = c(rep("data/maldi_msi/expt4/samples.csv", 4), rep("data/maldi_msi/expt4/pixels.csv.gz", 2),
      rep("data/maldi_msi/expt2/sections.csv", 3), rep("data/maldi_msi/expt2/pixels.csv.gz", 2)),
    stringsAsFactors = FALSE)
  table_s30 <- file.path("results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/TableS30.csv")
  s30 <- utils::read.csv(table_s30, check.names = FALSE, stringsAsFactors = FALSE)
  row_g <- s30[s30$Figure == "Figure 4" & s30$Panel == "G", , drop = FALSE]
  rows$table_s30_row <- NA_character_
  if (nrow(row_g) == 1L) rows$table_s30_row[1] <- paste(row_g$`n per group`, "|", row_g$`Total n`)
  utils::write.csv(rows, file.path(output, "G_figure4g_n.csv"), row.names = FALSE)
  for (i in seq_len(nrow(rows))) {
    t08_record("G_figure4g_n", rows$quantity[i], rows$value[i], scope = "Figure 4G schematic cohort",
      n_units = rows$value[i], note = rows$source[i])
  }
  rm(pixels4, pixels2); invisible(gc(verbose = FALSE))
  list(rows = rows, table_s30 = if (nrow(row_g) == 1L) row_g else NULL)
}

# ---------------------------------------------------------------- panel

t08_panel <- function(bootstrap, output) {
  counts <- bootstrap$counts
  counts$category <- factor(counts$category, levels = TASK08_CATEGORIES)
  a <- ggplot2::ggplot(counts, ggplot2::aes(category, published_count, colour = category)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = bootstrap_ci_low, ymax = bootstrap_ci_high), linewidth = .4) +
    ggplot2::geom_point(size = 1.3) +
    ggplot2::scale_colour_manual(values = MALDI_ZONE_SEX_COLOURS, guide = "none") +
    ggplot2::scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = NULL, y = "Ions in category") +
    msp_theme()
  b <- ggplot2::ggplot(bootstrap$table, ggplot2::aes(category_stability)) +
    ggplot2::geom_histogram(binwidth = .05, boundary = 0, fill = "grey70", colour = "white", linewidth = .2) +
    ggplot2::geom_vline(xintercept = .5, linetype = "dashed", colour = "grey32", linewidth = .24) +
    ggplot2::labs(x = "Category stability (fraction of mouse-level\nbootstrap replicates)", y = "Ions") +
    msp_theme()
  manuscript_panel_graphics(patchwork::wrap_plots(a, b, nrow = 1, widths = c(1, 1)),
    file.path(output, "panels", "Task08_resampling"), 150, 58)
}

# ---------------------------------------------------------------- main

run_task08 <- function(args = commandArgs(TRUE)) {
  usage <- "Rscript scripts/workflows/42_maldi_resampled_contrasts.R --output=FRESH_DIRECTORY | --validate-only"
  if (identical(args, "--help")) { cat(usage, "\n"); return(invisible(NULL)) }
  validate <- "--validate-only" %in% args
  output <- sub("^--output=", "", grep("^--output=", args, value = TRUE))
  if (!validate && length(output) != 1L) stop(usage, call. = FALSE)
  unknown <- setdiff(args, c("--validate-only", grep("^--output=", args, value = TRUE)))
  if (length(unknown)) stop("Unknown arguments: ", paste(unknown, collapse = " "), "\n", usage, call. = FALSE)
  if (!validate) {
    protected <- c("results/current", "results/figure_panels", "data", "scripts")
    target <- normalizePath(output, mustWork = FALSE)
    if (any(startsWith(target, normalizePath(protected, mustWork = FALSE))))
      stop("Refusing to write under ", target, call. = FALSE)
    dir.create(file.path(output, "panels"), recursive = TRUE, showWarnings = FALSE)
  }

  paths <- maldi_inputs(pixels = TRUE)
  samples <- maldi_read("expt4/samples.csv")
  means_all <- maldi_read("expt4/core_zone_means.csv")
  notebook <- list(fish_zone = maldi_read("expt4/notebook_results_fish.csv"),
                   maldi_zone = maldi_read("expt4/notebook_results_leiden.csv"))
  sections <- maldi_read("expt2/sections.csv")
  stopifnot(nrow(samples) == 6L, nrow(sections) == 2L, nrow(notebook$fish_zone) == 564L,
    all(grepl("one tissue-microarray core per mouse", samples$mouse_note)))

  if (validate) {
    for (method in names(notebook)) {
      stats_table <- expt4_statistics(means_all, samples, notebook[[method]], method)
      expt4_validate(stats_table, notebook[[method]], method)
      message(sprintf("  %s: %d of %d ions unflagged", method, sum(!stats_table$flagged), nrow(stats_table)))
    }
    message("Validation passed: Experiment 4 statistics reproduce the notebook; core and mouse are the same unit (6 cores, 6 mice).")
    return(invisible(NULL))
  }

  results <- list()
  for (method in names(notebook)) {
    message("== zone method: ", method)
    stats_table <- expt4_statistics(means_all, samples, notebook[[method]], method)
    expt4_validate(stats_table, notebook[[method]], method)
    means <- means_all[means_all$zone_method == method, , drop = FALSE]
    keep <- !stats_table$flagged
    ids <- stats_table$id
    female <- samples$core[samples$sex == "Female"]; male <- samples$core[samples$sex == "Male"]
    mats_f <- t08_subset(t08_zone_matrices(means, ids, female), keep)
    mats_m <- t08_subset(t08_zone_matrices(means, ids, male), keep)
    point <- list(id = stats_table$id[keep], mz = stats_table$mz[keep],
      zonation = stats_table$zonation_log2fc_combined[keep], sex = stats_table$sex_log2fc_combined[keep],
      category = stats_table$category[keep])
    stopifnot(identical(point$category, t08_category(point$zonation, point$sex)))

    if (method == "fish_zone") results$audit <- t08_unit_audit(means_all, samples, stats_table, output)
    results[[paste0("bootstrap_", method)]] <- t08_bootstrap(mats_f, mats_m, point, method, output)
    results[[paste0("lomo_", method)]] <- t08_lomo(mats_f, mats_m, point, samples, method, output)
    results[[paste0("weighted_", method)]] <- t08_weighted(means, ids[keep], samples, point, method, output)
    results[[paste0("power_", method)]] <- t08_power(stats_table, method, output)
  }
  results$pixel <- t08_pixel_vs_mouse(paths, samples, sections, output)
  results$figure4g <- t08_figure4g_n(samples, sections, paths, output)
  t08_panel(results$bootstrap_fish_zone, output)

  rules <- TASK08_RULES
  rules$observed <- c(
    sprintf("max |difference| from published log2FC = %.3g; %d of 497 categories changed",
      results$audit$max_delta, results$audit$category_mismatch),
    sprintf("%.3f", results$bootstrap_fish_zone$r2a),
    sprintf("%.3f (%d quadrant ions)", results$bootstrap_fish_zone$r2b, results$bootstrap_fish_zone$n_quadrant),
    sprintf("%.3f", results$lomo_fish_zone$worst),
    sprintf("zonation r = %.4f, sex r = %.4f", results$weighted_fish_zone$r_zone, results$weighted_fish_zone$r_sex),
    sprintf("%.1f orders of magnitude", results$pixel$orders))
  rules$passed <- c(results$audit$max_delta < 1e-4, results$bootstrap_fish_zone$r2a >= .80,
    results$bootstrap_fish_zone$r2b >= .80, results$lomo_fish_zone$worst <= .25,
    min(results$weighted_fish_zone$r_zone, results$weighted_fish_zone$r_sex) >= .99,
    results$pixel$orders > 3)
  utils::write.csv(rules, file.path(output, "prespecified_rules_outcome.csv"), row.names = FALSE)
  for (i in seq_len(nrow(rules))) {
    t08_record("decision_rules", rules$rule[i], as.numeric(rules$passed[i]), scope = rules$statement[i],
      note = rules$observed[i])
  }

  tidy <- do.call(rbind, t08_rows$list)
  utils::write.csv(tidy, file.path(output, "task08_statistics.csv"), row.names = FALSE, na = "")
  provenance <- data.frame(path = unname(paths), bytes = file.size(paths),
    sha256 = vapply(paths, function(p) digest::digest(file = p, algo = "sha256"), character(1)))
  utils::write.csv(provenance, file.path(output, "input_provenance.csv"), row.names = FALSE)
  writeLines(capture.output(utils::sessionInfo()), file.path(output, "session_info.txt"))

  message("\n---- prespecified rules ----")
  for (i in seq_len(nrow(rules)))
    message(sprintf("%s %s: %s", rules$rule[i], if (rules$passed[i]) "PASS" else "FAIL", rules$observed[i]))
  message("\nWrote ", normalizePath(output), " (", nrow(tidy), " tidy statistics)")
  invisible(results)
}

if (sys.nframe() == 0L) run_task08()
