# Helpers for Workflow 11 phase 4: per-mouse P4562 protein / KO lipid pairing.
# Sourcing defines functions only. Source scripts/support_functions.R,
# cyp2c38_models.R and cyp2c38_ulm_bootstrap.R first.
#
# The 32 CSB327 mice were measured once by the proteomics facility (P4562) and
# once by lipidomics. data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv
# joins the two by CSB327 tube number (lipid mouse_id Cyp-N = csb327-N).

wp1_pairing_paths <- function() {
  root <- "data/proteomics/cyp2c38ko"
  list(matrix = file.path(root, "P4562_QuantUMS_PGlevel1_filtered_report_uniqueGenes_maxLFQ_matrix.tsv"),
       metadata = file.path(root, "P4562_metadata.csv"),
       key = file.path(root, "P4562_sample_key_csb327.csv"),
       manifest = file.path(root, "P4562_input_manifest.csv"))
}

#' Validate the CSB327 key against the facility metadata and its own rules.
wp1_pairing_key <- function(paths = wp1_pairing_paths()) {
  key <- utils::read.csv(paths$key, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- utils::read.csv(paths$metadata, check.names = FALSE, stringsAsFactors = FALSE)
  i <- match(key$facility_matrix_column, meta$col.name)
  checks <- c(
    rows = nrow(key) == 32L && nrow(meta) == 32L,
    unique = !anyDuplicated(key$mouse_id) && !anyDuplicated(key$csb327_id) &&
      !anyDuplicated(key$facility_matrix_column) && !anyDuplicated(key$facility_ID),
    tubes = identical(sort(as.integer(key$tube)), 1:32) &&
      identical(key$mouse_id, paste0("Cyp-", key$tube)) &&
      identical(key$csb327_id, paste0("csb327-", key$tube)),
    facility_columns = !anyNA(i) && setequal(key$facility_matrix_column, meta$col.name),
    facility_ID = identical(key$facility_ID, meta$ID[i]),
    facility_condition = identical(key$facility_condition, meta$condition[i]) &&
      identical(key$facility_condition,
                paste0(ifelse(key$sex == "F", "Female", "Male"), "_", key$genotype)),
    group = identical(key$group, paste(key$sex, key$genotype, sep = "_")) &&
      identical(key$sheet_group, paste0(key$sex, "-", ifelse(key$genotype == "KO", "KO", "Ctrl"))),
    lipid_id = identical(key$lipidomics_sample_id, paste0(key$mouse_id, "_", key$sheet_group)),
    counts = identical(as.integer(table(factor(key$group, levels = wp1_group_levels()))),
                       c(8L, 8L, 7L, 9L)))
  # The facility numbered replicates in sheet order within each condition.
  rep_order <- vapply(split(key, key$facility_condition), function(k) {
    k <- k[order(k$tube), , drop = FALSE]
    r <- as.integer(sub("^.*_rep", "", k$facility_ID))
    all(diff(r) > 0)
  }, logical(1L))
  checks["replicate_order"] <- all(rep_order)
  if (!all(checks)) stop("CSB327 key checks failed: ", paste(names(checks)[!checks], collapse = ", "))
  key
}

#' Facility protein filter and normalisation (P4562 Methods_V1).
#'
#' Razor.Peptides >= 2; quantified in >= 75% of replicates of at least one
#' facility condition; log2 with zeros as missing; limma::normalizeQuantiles on
#' the retained proteins. This reproduces the facility's 8,349 normalised
#' proteins, so CYP2C38 per mouse equals the values plotted in Figure 3I.
wp1_pairing_protein <- function(paths = wp1_pairing_paths(), key = wp1_pairing_key(paths)) {
  m <- utils::read.delim(paths$matrix, check.names = FALSE, stringsAsFactors = FALSE)
  columns <- grep("^Intensity_", names(m), value = TRUE)
  stopifnot(setequal(columns, key$facility_matrix_column), "Razor.Peptides" %in% names(m))
  x <- as.matrix(m[, columns, drop = FALSE])
  storage.mode(x) <- "double"
  x[!is.finite(x) | x <= 0] <- NA_real_
  condition <- key$facility_condition[match(columns, key$facility_matrix_column)]
  quantified <- vapply(split(seq_along(columns), condition),
                       function(j) rowMeans(!is.na(x[, j, drop = FALSE])), numeric(nrow(x)))
  keep <- m$Razor.Peptides >= 2 & apply(quantified, 1L, max) >= 0.75
  if (sum(keep) != 8349L || anyDuplicated(m$Gene[keep]) || sum(m$Gene[keep] == "Cyp2c38") != 1L) {
    stop("P4562 protein filter no longer reproduces the facility's 8,349 unique proteins.")
  }
  y <- limma::normalizeQuantiles(log2(x[keep, , drop = FALSE]))
  rownames(y) <- m$Gene[keep]
  list(y = y, key = key,
       n_supplied = nrow(m), n_retained = sum(keep))
}

#' Join each lipidomics mouse to its own proteome through the key.
wp1_pairing_join <- function(meta, protein) {
  key <- protein$key[match(meta$mouse_id, protein$key$mouse_id), , drop = FALSE]
  if (anyNA(key$mouse_id) ||
      !identical(key$lipidomics_sample_id, meta$sample_id) ||
      !identical(key$group, meta$group) ||
      !identical(key$sex, meta$sex) || !identical(key$genotype, meta$genotype)) {
    stop("Lipidomics mice and the CSB327 proteomics key disagree.")
  }
  cyp <- unname(protein$y["Cyp2c38", key$facility_matrix_column])
  d <- data.frame(sample_id = meta$sample_id, mouse_id = meta$mouse_id,
                  csb327_id = key$csb327_id, mouse_label = key$mouse_label,
                  sex = meta$sex, genotype = meta$genotype, group = meta$group,
                  facility_matrix_column = key$facility_matrix_column,
                  facility_ID = key$facility_ID,
                  log2_CYP2C38 = cyp, CYP2C38_measured = is.finite(cyp),
                  stringsAsFactors = FALSE)
  missing <- d$group[!d$CYP2C38_measured]
  if (length(missing) != 3L || any(missing != "M_KO")) {
    stop("Expected exactly three undetected CYP2C38 values, all male hetKO.")
  }
  # Left-censoring sensitivity: an undetected value is set to the lowest
  # CYP2C38 measured in the same sex. The per-sample MinDet floor (~5 log2
  # below any measured male value) would let three points set the male slope.
  censor_floor <- stats::ave(cyp, d$sex, FUN = function(v) min(v, na.rm = TRUE))
  d$log2_CYP2C38_floor <- ifelse(d$CYP2C38_measured, cyp, censor_floor)
  d
}

#' Sex-specific intercepts (or four group means) plus sex-specific slopes.
#'
#' The covariate is centred within sex, or within sex x genotype when
#' adjust_genotype is TRUE, so slopes are lipid log2 change per log2 unit of
#' CYP2C38 protein. The genotype-adjusted slope uses only variation in CYP2C38
#' among mice of the same sex and genotype.
wp1_pairing_design <- function(d, covariate, adjust_genotype = FALSE) {
  if (adjust_genotype) {
    strata <- d$group
    base <- stats::model.matrix(~ 0 + factor(d$group, levels = wp1_group_levels()))
    colnames(base) <- wp1_group_levels()
  } else {
    strata <- d$sex
    base <- stats::model.matrix(~ 0 + factor(d$sex, levels = c("F", "M")))
    colnames(base) <- c("F", "M")
  }
  centred <- covariate - stats::ave(covariate, strata)
  design <- cbind(base, F_slope = centred * (d$sex == "F"), M_slope = centred * (d$sex == "M"))
  if (qr(design)$rank != ncol(design)) stop("Dose-response design is not full rank.")
  design
}

wp1_pairing_contrasts <- function(design) {
  contrasts <- matrix(0, ncol(design), 4L, dimnames = list(colnames(design),
    c("pooled_slope", "female_slope", "male_slope", "interaction_M_minus_F_slope")))
  contrasts["F_slope", ] <- c(0.5, 1, 0, -1)
  contrasts["M_slope", ] <- c(0.5, 0, 1, 1)
  contrasts
}

#' Weighted limma dose-response fit on the mice with a covariate value.
#' Weighting and moderation follow wp1_fit(): sex precision weights,
#' robust trend eBayes.
wp1_pairing_fit <- function(y, d, covariate, adjust_genotype = FALSE, weighted = TRUE) {
  use <- is.finite(covariate)
  y <- y[, use, drop = FALSE]
  d <- d[use, , drop = FALSE]
  wp1_validate_model_input(y, d)
  design <- wp1_pairing_design(d, covariate[use], adjust_genotype)
  weights <- rep(1, ncol(y))
  if (weighted) weights <- limma::arrayWeights(y, design = design, var.group = factor(d$sex))
  if (any(!is.finite(weights)) || any(weights <= 0)) stop("Sample precision weights must be positive and finite.")
  names(weights) <- colnames(y)
  fit <- limma::lmFit(y, design = design, weights = weights)
  fit <- limma::contrasts.fit(fit, contrasts = wp1_pairing_contrasts(design))
  fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  list(fit = fit, weights = weights, design = design, n_mice = ncol(y))
}

#' Network alignment specifications, mirroring the Workflow 11 ULM phase.
#' A positive score means lipids that correlate positively with Cyp2c38 in the
#' FCG reference rise with CYP2C38 protein (alignment). This is the opposite
#' sign to the KO-minus-WT scores, because hetKO lowers CYP2C38.
wp1_pairing_specs <- function() {
  do.call(rbind, lapply(c("full", "fixed828"), function(universe) {
    data.frame(reference_universe = universe,
               contrast = c("pooled_slope", "female_slope", "male_slope", "female_slope", "male_slope"),
               reference_set = c("pooled", "female", "male", "pooled", "pooled"),
               primary_comparison = c(TRUE, TRUE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
  }))
}

wp1_pairing_ulm <- function(tmat, map, specs = wp1_pairing_specs()) {
  vapply(seq_len(nrow(specs)), function(i) {
    selected <- if (specs$reference_universe[i] == "full") rep(TRUE, nrow(map)) else map$fixed_reference
    wp1_ulm_stats(map[[paste0("r_", specs$reference_set[i])]][selected],
                  tmat[map$feature_id[selected], specs$contrast[i]])[["score"]]
  }, numeric(1L))
}

#' Per-mouse Cyp2c38-network lipid score.
#'
#' Within each sex, every lipid is standardised across that sex's mice. A
#' mouse's score is the ULM t of its standardised profile on the sex-matched
#' FCG Cyp2c38 correlations. Positive = the mouse's lipids sit where high
#' Cyp2c38 predicts. Lipids are correlated, so the score is an index, not a test.
wp1_pairing_mouse_scores <- function(y, d, map) {
  do.call(rbind, lapply(c("F", "M"), function(s) {
    j <- which(d$sex == s)
    z <- y[map$feature_id, j, drop = FALSE]
    z <- (z - rowMeans(z)) / apply(z, 1L, stats::sd)
    set <- if (s == "F") "female" else "male"
    do.call(rbind, lapply(c("full", "fixed828"), function(universe) {
      selected <- if (universe == "full") rep(TRUE, nrow(map)) else map$fixed_reference
      r <- map[[paste0("r_", set)]][selected]
      score <- vapply(seq_along(j), function(k) wp1_ulm_stats(r, z[selected, k])[["score"]], numeric(1L))
      data.frame(sample_id = d$sample_id[j], reference_universe = universe, reference_set = set,
                 n_matched_lipids = sum(selected), network_score = score, stringsAsFactors = FALSE)
    }))
  }))
}

#' Per-mouse score against CYP2C38 protein, one panel per sex.
wp1_pairing_plot <- function(file, d, scores, palette) {
  s <- scores[scores$reference_universe == "full", , drop = FALSE]
  p <- merge(d, s, by = "sample_id")
  grDevices::cairo_pdf(file, width = 7.2, height = 3.6, family = "Arial")
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(1L, 2L), mar = c(4.2, 4.4, 3.4, 0.8), las = 1, cex = 0.85)
  for (sx in c("F", "M")) {
    a <- p[p$sex == sx, , drop = FALSE]
    colour <- palette[[if (sx == "F") "Ovaries" else "Testes"]]
    xr <- range(a$log2_CYP2C38_floor)
    graphics::plot(NA, xlim = xr + c(-0.1, 0.1) * diff(xr), ylim = range(p$network_score) * 1.08,
                   xlab = "log2 CYP2C38 protein (normalised)", ylab = "Cyp2c38-network lipid score")
    graphics::title(main = if (sx == "F") "Female" else "Male", line = 1.8, font.main = 1)
    graphics::abline(h = 0, col = "grey80")
    m <- a$CYP2C38_measured
    graphics::points(a$log2_CYP2C38[m], a$network_score[m], col = colour,
                     pch = ifelse(a$genotype[m] == "WT", 16, 17), cex = 1.2)
    if (any(!m)) {
      graphics::points(a$log2_CYP2C38_floor[!m], a$network_score[!m], col = colour, pch = 2, cex = 1.2)
    }
    rho <- suppressWarnings(stats::cor(a$log2_CYP2C38[m], a$network_score[m], method = "spearman"))
    graphics::mtext(sprintf("Spearman rho = %.2f (n = %d measured)", rho, sum(m)), side = 3, line = 0.2, cex = 0.75)
    graphics::legend("topleft", bty = "n", cex = 0.8, col = colour,
                     pch = c(16, 17, if (any(!m)) 2),
                     legend = c("+/+", "+/−", if (any(!m)) "+/− not detected (at male floor)"))
  }
  invisible(file)
}

#' Generated README with the run's own numbers.
wp1_pairing_readme <- function(out, d, protein, ulm, concordance, score_cor, discovery, P) {
  fmt_p <- function(p) ifelse(is.na(p), "", formatC(p, format = "g", digits = 2))
  u <- ulm[ulm$primary_comparison & ulm$model %in% c("primary_measured_sex_weighted", "genotype_adjusted_within_group"), ]
  ulm_rows <- sprintf("| %s | %s | %s | %d | %d | %.2f | %s | %s |", u$model, u$reference_universe, u$contrast,
                      as.integer(u$n_mice), as.integer(u$n_matched_lipids), u$ULM_score,
                      fmt_p(u$ULM_nominal_p), fmt_p(u$permutation_p_two_sided))
  sc <- score_cor[score_cor$reference_universe == "full", ]
  score_rows <- sprintf("| %s | %s | %d | %.2f | %s |", sc$reference_set, sc$genotype, as.integer(sc$n_mice),
                        sc$spearman_rho, fmt_p(sc$spearman_p))
  dsc <- discovery[discovery$contrast %in% c("female_slope", "male_slope", "pooled_slope"), ]
  disc_rows <- sprintf("| %s | %s | %d | %d | %d | %d |", dsc$model, dsc$contrast, as.integer(dsc$n_mice),
                       as.integer(dsc$FDR_le_005), as.integer(dsc$rise_with_CYP2C38), as.integer(dsc$fall_with_CYP2C38))
  conc_rows <- sprintf("| %s | %s | %.2f | %.2f |", concordance$dose_response_contrast, concordance$KO_contrast,
                       concordance$pearson_r_t, concordance$spearman_r_t)
  undetected <- paste(d$csb327_id[!d$CYP2C38_measured], collapse = ", ")
  text <- c(
    "# Cyp2c38 hetKO: per-mouse protein-lipid pairing (Workflow 11, phase 4)",
    "",
    "Generated by `Rscript scripts/workflows/11_cyp2c38_in_vivo_validation.R --pairing-only`.",
    "Read `docs/workflow_plans/11_cyp2c38_in_vivo_validation.md` for the specification.",
    "",
    "## What this does",
    "",
    sprintf("Each of the %d CSB327 mice has a P4562 liver proteome and a KO lipidome. `data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv` joins them by tube number. CYP2C38 protein uses the facility's filter and quantile normalisation (%d of %d proteins retained), which reproduces the Figure 3I values. CYP2C38 was not detected in %d male hetKO mice (%s).",
            nrow(d), protein$n_retained, protein$n_supplied, sum(!d$CYP2C38_measured), undetected),
    "",
    "Within each sex, every one of the 1,237 primary KO lipids is regressed on the mouse's own log2 CYP2C38. The weighting and moderation are as in the Workflow 11 KO model. Slopes are log2 lipid change per log2 unit (two-fold) of CYP2C38. The slope t-values are then scored against the FCG Cyp2c38-lipid correlations (ULM, same networks as `ulm_followup/`).",
    "",
    "**Sign:** a positive ULM score means alignment. Lipids that track Cyp2c38 in the FCG reference also rise with CYP2C38 protein here. The KO-minus-WT scores in `ulm_followup/` have the opposite sign, because hetKO lowers CYP2C38.",
    "",
    "## Network alignment of the dose-response",
    "",
    sprintf("Permutation p: CYP2C38 values shuffled among mice of the same sex (primary) or the same sex and genotype (genotype-adjusted); %d draws each, models refitted per draw. The nominal ULM p treats correlated lipids as independent; use the permutation p.", P),
    "",
    "| model | universe | contrast | mice | lipids | ULM score | nominal p | permutation p |",
    "|---|---|---|---:|---:|---:|---:|---:|",
    ulm_rows,
    "",
    "The primary slope combines the genotype difference with variation within genotype. The genotype-adjusted slope uses only variation among mice of the same sex and genotype, so it asks whether protein level matters beyond the genotype label. It has much less spread in CYP2C38 and less power.",
    "",
    "## Agreement with the KO-minus-WT contrast",
    "",
    "Correlation across the 1,237 lipids between dose-response slope t and KO-minus-WT t. A negative value is expected, because hetKO lowers CYP2C38.",
    "",
    "| dose-response | KO contrast | Pearson r | Spearman r |",
    "|---|---|---:|---:|",
    conc_rows,
    "",
    "## Per-mouse network score against CYP2C38",
    "",
    "Each mouse's lipid profile, standardised within sex, scored on the sex-matched FCG Cyp2c38 network (full universe). The score is an index across correlated lipids, not a test. Spearman correlation with CYP2C38 is over mice with measured protein. See `plots/per_mouse_network_score_vs_CYP2C38.pdf`.",
    "",
    "| network | genotype | mice | Spearman rho | p |",
    "|---|---|---:|---:|---:|",
    score_rows,
    "",
    "## Single-lipid discoveries (BH FDR <= 0.05)",
    "",
    "| model | contrast | mice | FDR <= 0.05 | rise with CYP2C38 | fall with CYP2C38 |",
    "|---|---|---:|---:|---:|---:|",
    disc_rows,
    "",
    "## Files",
    "",
    "- `sample_pairing_manifest.csv`: one row per mouse with CSB327 ID, facility column, log2 CYP2C38, left-censoring floor value and primary precision weight.",
    "- `dose_response_primary_all.csv`, `dose_response_sensitivities_all.csv`: per-lipid slopes (genotype-adjusted, undetected at the male floor with all 32, unweighted).",
    "- `network_alignment_ULM_summary.csv`, `permutation_draws_*.csv`: ULM scores, nominal and permutation p.",
    "- `dose_response_vs_KO_contrast_concordance.csv`, `per_mouse_network_scores.csv`, `per_mouse_score_vs_CYP2C38_correlations.csv`, `network_lipid_map.csv`.",
    "- `input_and_code_SHA256.csv`, `provenance.json`, `sessionInfo.txt`.",
    "",
    "## Limits",
    "",
    "Heterozygous knockout, so CYP2C38 is reduced rather than absent. The three undetected male values are left-censored. Excluding them removes the lowest male values, and the floor sensitivity puts them back at the lowest measured male value. The lipids are correlated, so only the animal-level permutation p supports a network-level claim. Batch, litter and run order are unknown.")
  writeLines(text, file.path(out, "README.md"))
  invisible(file.path(out, "README.md"))
}
