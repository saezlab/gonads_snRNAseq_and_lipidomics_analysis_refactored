#!/usr/bin/env Rscript
# Workflow 59: the GDXHR plasma steroids, and what they say about the size of the hepatic
# response to gonadectomy (manuscript Results section 2 and Methods; reviewer points 1.7,
# 7, 8, 1.5 and 1.14, on activational versus organisational hormone action).
#
# THE QUESTION. Gonadectomy moves the male hepatocyte sex programme a long way and the
# female one hardly at all. Two readings are possible: the female LIVER responds weakly,
# or the female PERTURBATION is weak. The plasma steroids decide between them, because
# they measure the perturbation directly. They also supply what the activational responses
# currently argue from the surgery design alone - evidence that the intended hormone
# exposure was achieved - so that a null replacement arm cannot be dismissed as a failed
# pump.
#
# INPUT. data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv, written by
# Workflow 58 from 20250727_EMBL_James_Steroids_Plasma_JPC.xlsx. THAT RUN CARRIES NO
# EXTERNAL CALIBRATION, so every value is a peak-area ratio to the isotope-labelled
# internal standard: comparable within this cohort, never quotable in ng/mL, never
# comparable in absolute terms with the calibrated FCG or CF453 runs.
#
# WHICH MICE - THE REPOSITORY'S OWN TWO RULES, from gdx_hormone_fit()
# (scripts/reports/cohort_panels_gdx.R), so that no third convention is created:
#   RULE A  the 38 mice that still had a pump, for the four REPLACEMENT contrasts
#           (each pump against the vehicle-treated gonadectomised animals of its sex).
#   RULE B  all 22 VEHICLE mice, for sham-versus-gonadectomy and sham male versus sham
#           female. No hormone was intended for a vehicle mouse, so a lost pump is no
#           reason to drop it and the comparison controls for the surgery.
# Every row of every output table carries `rule` and `n_mice`, and no quantity is ever
# compared across the two. The six mice without a pump are csb177_19, _26, _29, _31, _35
# and _37, all male; THE EXCLUSION IS ON THE RECORDED PUMP STATUS AND NEVER ON A HORMONE
# VALUE, and gs_assert_exclusion() below enforces exactly that set. Rule A arm sizes:
# f_s_v 6, f_g_v 5, f_g_t 6, f_g_e 6, m_s_v 4, m_g_v 4, m_g_t 4, m_g_e 3 - every loss is
# male, so the male estradiol arm is three animals and anything resting on it says so.
# Rule B: f_g_v 5, f_s_v 6, m_g_v 5, m_s_v 6.
# The hormones corroborate the flag without having been used to set it: the two excluded
# testosterone-arm males sat at vehicle level (9.2e-05 and 3.6e-05 against a vehicle median
# of 4.3e-05). One did not - csb177_31 still carried high estradiol - so a lost pump did
# not always mean lost exposure, and the flag is not "no delivery".
#
# CENSORING COMES FIRST. 11 of 44 estradiol and 5 of 44 testosterone values are "n.d.",
# and they fall exactly where they hurt: 2 of 6 sham and 2 of 5 ovariectomised females for
# estradiol, the two arms that make the ovariectomy contrast. Dropping them complete-case
# analyses each arm among the animals in which the analyte happened to clear the limit,
# which is a high-biased subsample. The workbook reports no numeric limit, so Workflow 58
# takes the LOWEST DETECTED PEAK AREA of each analyte as the limit, an upper bound on the
# true one; because the analysed quantity is a ratio to the internal standard, each animal
# has its OWN limit in ratio units. That is left-censoring with MULTIPLE limits, and it is
# handled with a Tobit model,
#   survreg(Surv(lo, hi, type = "interval2") ~ 0 + arm, dist = "gaussian")
# on log2 area ratio, so a non-detect enters as the information it is. The estimand is a
# geometric mean, not a median, which is also why it is stable where a four-animal median
# is not: the complete-case male sham / castrated ratio is 137.9x on four animals spanning
# 1.77e-04 to 1.88e-02 and must never be quoted bare. --half-limit halves every limit as a
# sensitivity; --all-animals ignores the pump exclusion, for the same purpose.
#
# THE RESPONSE AXES ARE EXTERNAL TO THIS COHORT, so the scaling test is not circular:
#   expression  top 250 up and 250 down by "Testes vs Ovaries_tval_Hepatocytes" in
#               TableS3_FCG_sciRNAseq_as_run.csv, applied to GDXHR hepatocyte pseudobulk
#               logCPM (filterByExpr -> calcNormFactors -> cpm(log = TRUE)), row z-scored
#   lipid       the same with the top 100 each way by "Testes vs Ovaries_tval" in
#               TableS1_FCG_lipids_as_run.csv, applied to log2 of
#               data/metabolomics/gdx_hormone_csb177_merged.csv (635 of 1,129 GDXHR lipids
#               carry an FCG weight)
# Rule A reads the 38-mouse transport gdx_hormone_cell_types; rule B reads the 22-mouse
# gdx_cell_types, for the same reason gdx_vehicle_gene_fit() does - the three pumpless
# vehicle males are not in the eight-group object. Both axes are scaled by the cohort's own
# intact shams: 0 = mean(f_s_v), 1 = mean(m_s_v), so a response of 0.71 is "71% of the way
# from an intact female liver to an intact male one". The span is estimated from the same
# shams that enter the castration contrast, so numerator and denominator are correlated;
# the bootstrap resamples animals within arm and carries that correlation into the interval.
#
# THE DECISIVE COMPARISON. Male sensitivity = male response / male perturbation, in span
# units per log2 unit of hormone lost. Multiply it by the measured female perturbation and
# you get the response ovariectomy SHOULD have produced if the female liver were as
# sensitive per log2 unit as the male one. Compare with the observed female response. The
# gap, not the female response alone, is what distinguishes a weak liver from a weak
# perturbation.
#
# WHAT THIS CANNOT SETTLE, and the script's output must be read with it. The prediction
# interval is wide enough to contain both the male sensitivity and zero, so the test shows
# the female null is CONSISTENT with a weak perturbation and cannot exclude that murine
# ovarian estradiol contributes little to the hepatic sex phenotype. Intact males and
# intact females do not differ measurably in plasma estradiol in this assay at all
# (sham_sex estradiol 1.2x, 95% CI 0.47 to 3.1), so the assay may simply not resolve mouse
# plasma estradiol, and the ovariectomy contrast may be bounded by the instrument rather
# than by biology. Comparing the sexes in "span per log2 unit of hormone lost" assumes one
# log2 unit of testosterone and one of estradiol are comparable perturbations, which they
# are almost certainly not: it is a scaling argument, not a potency claim. And gonadectomy
# at 6 weeks says nothing about organisational effects laid down before 6 weeks or during
# puberty.
#
# Run from the repository root:
#   Rscript scripts/workflows/59_gdxhr_steroid_response.R --validate-only
#   Rscript scripts/workflows/59_gdxhr_steroid_response.R --output=FRESH_DIR [--panels]
#   Rscript scripts/workflows/59_gdxhr_steroid_response.R --output=FRESH_DIR --all-animals
#   Rscript scripts/workflows/59_gdxhr_steroid_response.R --output=FRESH_DIR --half-limit
# Seconds to run. See docs/workflow_plans/59_gdxhr_steroid_response.md.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/reports/manuscript_panel_io.R")
suppressPackageStartupMessages({
  library(survival)
  library(edgeR)
})

GS_STEROIDS <- "data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv"
GS_LIPIDS <- "data/metabolomics/gdx_hormone_csb177_merged.csv"
GS_COUNTS_A <- "data/RNA/cell_type_counts/gdx_hormone_cell_types"
GS_COUNTS_B <- "data/RNA/cell_type_counts/gdx_cell_types"
GS_SEX_GENES <- paste0("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/",
  "supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv")
GS_SEX_LIPIDS <- paste0("results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/",
  "supplementary_tables/TableS1_FCG_lipids_as_run.csv")
GS_PANEL_DIR <- "results/figure_panels/_candidates"
GS_ARMS <- c("f_s_v", "f_g_v", "f_g_t", "f_g_e", "m_s_v", "m_g_v", "m_g_t", "m_g_e")
GS_VEHICLE_ARMS <- c("f_s_v", "f_g_v", "m_s_v", "m_g_v")
GS_ARM_LABELS <- c(f_s_v = "sham", f_g_v = "GDX", f_g_t = "GDX+T", f_g_e = "GDX+E",
  m_s_v = "sham", m_g_v = "GDX", m_g_t = "GDX+T", m_g_e = "GDX+E")
# The repository's own sizes, gdx_hormone_group_sizes and gdx_vehicle_group_sizes.
GS_SIZES_A <- c(f_s_v = 6L, f_g_v = 5L, f_g_t = 6L, f_g_e = 6L,
  m_s_v = 4L, m_g_v = 4L, m_g_t = 4L, m_g_e = 3L)
GS_SIZES_B <- c(f_s_v = 6L, f_g_v = 5L, m_s_v = 6L, m_g_v = 5L)
# The six mice the GDXHR cohort excludes, by recorded pump status and nothing else.
GS_NO_PUMP <- c("CSB177_19", "CSB177_26", "CSB177_29", "CSB177_31", "CSB177_35", "CSB177_37")
GS_HORMONES <- c("Testosterone", "Estradiol", "Progesterone", "Estrone", "Corticosterone", "DHT")
# Each sex's own gonadal hormone: the one gonadectomy is expected to remove.
GS_SEX_HORMONE <- c(m = "Testosterone", f = "Estradiol")
GS_NTOP_GENES <- 250L
GS_NTOP_LIPIDS <- 100L
GS_BOOT <- 20000L
GS_SEED <- 20270102L
# Rule A: each pump against the vehicle arm of its own sex. Rule B: gonadectomy against
# sham, and the two shams against each other.
GS_CONTRASTS_A <- list(c("f_g_t", "f_g_v"), c("f_g_e", "f_g_v"),
  c("m_g_t", "m_g_v"), c("m_g_e", "m_g_v"))
GS_CONTRASTS_B <- list(c("f_g_v", "f_s_v"), c("m_g_v", "m_s_v"), c("m_s_v", "f_s_v"))

# Values the documents cite that this workflow reproduces. A change here is a change to the
# manuscript, so the check below fails loudly rather than quietly moving them.
GS_EXPECTED <- list(
  n_mice_rule_a = 38, n_mice_rule_b = 22, n_excluded_no_pump = 6,
  castration_testosterone_fold = 30.3, ovariectomy_estradiol_fold = 1.71,
  sham_sex_testosterone_fold = 25.5, sham_sex_estradiol_fold = 1.21,
  testosterone_pump_fold = 13.6, estradiol_pump_fold = 13.0,
  male_expression_response_span = 0.706, female_expression_response_span = 0.093,
  male_sensitivity_span_per_log2 = 0.144, predicted_female_expression_span = 0.111)
GS_TOLERANCE <- 0.02

gs_animal_id <- function(x) sprintf("csb177_%d", as.integer(sub("^.*[_-]0*([0-9]+).*$", "\\1", x)))

# The exclusion must be enforced by the code, not left to a comment: this is the only place
# that decides which mice a rule keeps, and it fails if the excluded set is not exactly the
# six recorded pumpless animals or if an arm has the wrong size.
gs_assert_exclusion <- function(d, rule) {
  dropped <- sort(unique(d$sample[d$pump_status != "yes"]))
  if (!identical(dropped, sort(GS_NO_PUMP))) {
    stop("The pumpless set has moved: ", paste(dropped, collapse = ", "), call. = FALSE)
  }
  kept <- if (rule == "A") d[d$pump_status == "yes", ] else d[d$arm %in% GS_VEHICLE_ARMS, ]
  sizes <- if (rule == "A") GS_SIZES_A else GS_SIZES_B
  seen <- table(factor(unique(kept[c("sample", "arm")])$arm, levels = names(sizes)))
  if (!identical(as.integer(seen), unname(sizes))) {
    stop("Rule ", rule, " arm sizes are ", paste(seen, collapse = "/"), ", expected ",
      paste(sizes, collapse = "/"), call. = FALSE)
  }
  kept
}

gs_steroids <- function(rule = "A", all_animals = FALSE, half_limit = FALSE) {
  d <- utils::read.csv(GS_STEROIDS, stringsAsFactors = FALSE)
  d$id <- gs_animal_id(d$sample)
  if (length(unique(d$id)) != 44L) {
    stop("Expected 44 GDXHR animals, found ", length(unique(d$id)), call. = FALSE)
  }
  d <- if (all_animals) d[d$arm %in% if (rule == "A") GS_ARMS else GS_VEHICLE_ARMS, ] else
    gs_assert_exclusion(d, rule)
  d$limit <- d$detection_limit_area_ratio * if (half_limit) 0.5 else 1
  d$arm <- factor(d$arm, levels = if (rule == "A") GS_ARMS else GS_VEHICLE_ARMS)
  d$sex <- substr(as.character(d$arm), 1L, 1L)
  d$rule <- rule
  d
}

# Tobit arm means and contrasts on log2 area ratio, with the censored animals entered as
# "somewhere below this animal's own limit".
gs_censored_fits <- function(d, contrasts) {
  rule <- d$rule[[1L]]
  mice <- length(unique(d$id))
  out <- list()
  for (h in GS_HORMONES) {
    x <- droplevels(d[d$hormone == h, ])
    if (sum(!x$censored) < 6L) next
    y <- ifelse(x$censored, NA_real_, log2(x$ratio))
    fit <- survreg(Surv(ifelse(x$censored, -Inf, y), ifelse(x$censored, log2(x$limit), y),
      type = "interval2") ~ 0 + arm, data = x, dist = "gaussian")
    b <- stats::coef(fit)
    V <- stats::vcov(fit)[seq_along(b), seq_along(b), drop = FALSE]
    arms <- sub("^arm", "", names(b))
    out[[length(out) + 1L]] <- data.frame(rule = rule, n_mice = mice, hormone = h,
      quantity = "arm_mean_log2", arm = arms, reference = NA_character_,
      n = as.integer(table(x$arm)[arms]),
      n_detected = as.integer(table(factor(as.character(x$arm[!x$censored]), levels = arms))[arms]),
      estimate = unname(b), se = sqrt(diag(V)), stringsAsFactors = FALSE)
    for (p in contrasts) {
      if (!all(p %in% arms)) next
      k <- replace(numeric(length(b)), match(p, arms), c(1, -1))
      e <- as.numeric(k %*% b)
      s <- sqrt(as.numeric(t(k) %*% V %*% k))
      out[[length(out) + 1L]] <- data.frame(rule = rule, n_mice = mice, hormone = h,
        quantity = "log2_fold_change", arm = p[1L], reference = p[2L],
        n = sum(x$arm %in% p), n_detected = sum(x$arm %in% p & !x$censored),
        estimate = e, se = s, stringsAsFactors = FALSE)
    }
  }
  r <- do.call(rbind, out)
  r$ci_low <- r$estimate - 1.96 * r$se
  r$ci_high <- r$estimate + 1.96 * r$se
  r$fold <- 2^r$estimate
  r$fold_low <- 2^r$ci_low
  r$fold_high <- 2^r$ci_high
  r$p_value <- ifelse(r$quantity == "log2_fold_change",
    2 * stats::pnorm(-abs(r$estimate / r$se)), NA_real_)
  r
}

# The complete-case medians the same arms give, so a reader can see where censoring and the
# pump exclusion each moved a number rather than being told that they did.
gs_complete_case <- function(d) {
  k <- d[!d$censored, ]
  m <- stats::aggregate(ratio ~ hormone + arm, k, stats::median)
  names(m)[3] <- "median_detected"
  n <- stats::aggregate(censored ~ hormone + arm, d, function(z) c(n = length(z), det = sum(!z)))
  out <- merge(m, data.frame(n[1:2], n = n$censored[, "n"], n_detected = n$censored[, "det"]),
    by = c("hormone", "arm"))
  out$rule <- d$rule[[1L]]
  out[order(out$hormone, out$arm), ]
}

gs_score <- function(mat, weights, ntop) {
  w <- weights[names(weights) %in% rownames(mat)]
  if (length(w) < 2L * ntop) {
    stop("Too few weighted features shared with the GDXHR matrix: ", length(w), call. = FALSE)
  }
  z <- t(scale(t(mat)))
  up <- names(sort(w, decreasing = TRUE))[seq_len(ntop)]
  down <- names(sort(w))[seq_len(ntop)]
  colMeans(z[up, , drop = FALSE], na.rm = TRUE) - colMeans(z[down, , drop = FALSE], na.rm = TRUE)
}

gs_expression_score <- function(dir) {
  counts <- utils::read.csv(file.path(dir, "counts.csv"), row.names = 1L, check.names = FALSE)
  profiles <- utils::read.csv(file.path(dir, "profiles.csv"), stringsAsFactors = FALSE)
  profiles <- profiles[profiles$cell_type == "Hepatocytes", ]
  m <- as.matrix(counts[, profiles$profile_id])
  colnames(m) <- gs_animal_id(profiles$sample_name)
  y <- calcNormFactors(DGEList(m)[filterByExpr(DGEList(m)), , keep.lib.sizes = FALSE])
  s3 <- utils::read.csv(GS_SEX_GENES, stringsAsFactors = FALSE, check.names = FALSE)
  w <- stats::setNames(s3[["Testes vs Ovaries_tval_Hepatocytes"]], s3[[1L]])
  gs_score(cpm(y, log = TRUE), w[!is.na(w)], GS_NTOP_GENES)
}

gs_lipid_score <- function(ids) {
  lip <- utils::read.csv(GS_LIPIDS, stringsAsFactors = FALSE, check.names = FALSE)
  cols <- grep("^csb177.", names(lip), value = TRUE)
  m <- as.matrix(lip[, cols])
  # The GDXHR matrix writes "BMP 16:1_18:1"; the FCG tables write "BMP(16:1_18:1)".
  rownames(m) <- sub("^([A-Za-z0-9-]+) (.*)$", "\\1(\\2)", lip$lipid)
  colnames(m) <- gs_animal_id(cols)
  if (!all(ids %in% colnames(m))) {
    stop("Lipid columns missing for ", paste(setdiff(ids, colnames(m)), collapse = ", "), call. = FALSE)
  }
  m <- log2(m + min(m[m > 0], na.rm = TRUE) / 2)
  s1 <- utils::read.csv(GS_SEX_LIPIDS, stringsAsFactors = FALSE, check.names = FALSE)
  w <- stats::setNames(s1[["Testes vs Ovaries_tval"]], s1$ID)
  # The axis is built on the mice of the rule in hand, so that a score is never a mixture.
  gs_score(m[, ids, drop = FALSE], w[!is.na(w)], GS_NTOP_LIPIDS)
}

gs_scores <- function(d, counts_dir) {
  animals <- unique(d[c("id", "sample", "arm", "sex", "pump_status")])
  animals$rule <- d$rule[[1L]]
  e <- gs_expression_score(counts_dir)
  if (!all(animals$id %in% names(e))) {
    stop("Hepatocyte profiles missing for ",
      paste(setdiff(animals$id, names(e)), collapse = ", "), call. = FALSE)
  }
  animals$expression <- unname(e[animals$id])
  animals$lipid <- unname(gs_lipid_score(animals$id)[animals$id])
  animals[order(animals$arm, animals$id), ]
}

# Response, perturbation, sensitivity and the predicted female response, all with intervals.
# Rule B throughout: these are vehicle-only contrasts. The response is signed as movement
# TOWARD THE OPPOSITE gonadal phenotype, so both sexes are positive when gonadectomy does
# what it is expected to do.
gs_scaling <- function(scores, fits, axis) {
  set.seed(GS_SEED)
  s <- scores[!is.na(scores[[axis]]), ]
  f <- function(x) {
    mu <- tapply(x[[axis]], x$arm, mean)
    span <- mu[["m_s_v"]] - mu[["f_s_v"]]
    c(male = (mu[["m_s_v"]] - mu[["m_g_v"]]) / span,
      female = (mu[["f_g_v"]] - mu[["f_s_v"]]) / span, span = span)
  }
  obs <- f(s)
  idx <- split(seq_len(nrow(s)), droplevels(s$arm))
  boot <- t(replicate(GS_BOOT, {
    r <- unlist(lapply(idx, function(i) sample(i, length(i), replace = TRUE)))
    tryCatch(f(s[r, ]), error = function(e) c(NA_real_, NA_real_, NA_real_))
  }))
  pull <- function(sex) {
    row <- fits[fits$quantity == "log2_fold_change" & fits$hormone == GS_SEX_HORMONE[[sex]] &
      fits$arm == paste0(sex, "_g_v") & fits$reference == paste0(sex, "_s_v"), ]
    if (nrow(row) != 1L) stop("No ", GS_SEX_HORMONE[[sex]], " contrast for ", sex, call. = FALSE)
    row
  }
  pm <- pull("m")
  pf <- pull("f")
  lost_m <- -stats::rnorm(GS_BOOT, pm$estimate, pm$se)
  lost_f <- -stats::rnorm(GS_BOOT, pf$estimate, pf$se)
  sens <- boot[, "male"] / lost_m
  predicted <- sens * lost_f
  gap <- boot[, "female"] - predicted
  q <- function(v) stats::quantile(v, c(0.025, 0.975), na.rm = TRUE)
  tail_p <- mean(gap > 0, na.rm = TRUE)
  data.frame(rule = "B", n_mice = nrow(s), axis = axis,
    quantity = c("male_response_span", "female_response_span", "sham_span_score_units",
      "male_perturbation_log2", "female_perturbation_log2", "male_sensitivity_span_per_log2",
      "predicted_female_response_span", "observed_minus_predicted_female"),
    estimate = c(obs[["male"]], obs[["female"]], obs[["span"]], -pm$estimate, -pf$estimate,
      obs[["male"]] / -pm$estimate, (obs[["male"]] / -pm$estimate) * -pf$estimate,
      obs[["female"]] - (obs[["male"]] / -pm$estimate) * -pf$estimate),
    ci_low = c(q(boot[, "male"])[1L], q(boot[, "female"])[1L], q(boot[, "span"])[1L],
      -pm$ci_high, -pf$ci_high, q(sens)[1L], q(predicted)[1L], q(gap)[1L]),
    ci_high = c(q(boot[, "male"])[2L], q(boot[, "female"])[2L], q(boot[, "span"])[2L],
      -pm$ci_low, -pf$ci_low, q(sens)[2L], q(predicted)[2L], q(gap)[2L]),
    p_value = c(rep(NA_real_, 7L), 2 * min(tail_p, 1 - tail_p)),
    row.names = NULL, stringsAsFactors = FALSE)
}

# Per-sex response, and the smallest response each pair of arms could have resolved. Under
# rule B the two comparisons are 6 against 5 either way, and the female one still resolves
# a SMALLER fraction of the span, so the female null is not the weaker test.
gs_power <- function(scores, scaling, axis) {
  span <- scaling$estimate[scaling$axis == axis & scaling$quantity == "sham_span_score_units"]
  do.call(rbind, lapply(c("f", "m"), function(sex) {
    a <- scores[[axis]][scores$arm == paste0(sex, "_s_v") & !is.na(scores[[axis]])]
    b <- scores[[axis]][scores$arm == paste0(sex, "_g_v") & !is.na(scores[[axis]])]
    tt <- stats::t.test(a, b)
    sd_pooled <- sqrt(((length(a) - 1) * stats::var(a) + (length(b) - 1) * stats::var(b)) /
      (length(a) + length(b) - 2))
    mde <- stats::power.t.test(n = min(length(a), length(b)), power = 0.8, sig.level = 0.05)$delta
    data.frame(rule = "B", axis = axis, sex = c(f = "female", m = "male")[[sex]],
      n_sham = length(a), n_gonadectomised = length(b), difference = mean(a) - mean(b),
      ci_low = tt$conf.int[1L], ci_high = tt$conf.int[2L], p_value = tt$p.value,
      pooled_sd = sd_pooled, min_detectable_difference = mde * sd_pooled,
      min_detectable_span_fraction = mde * sd_pooled / abs(span), stringsAsFactors = FALSE)
  }))
}

# Second, independent reading of the same question, on rule A: across the eight arms, does
# the hepatic score track the arm's hormone level? Eight points, arms differing in more than
# one way, so this is corroboration and not a test of its own.
gs_arm_level <- function(scores, fits, axis) {
  h <- fits[fits$quantity == "arm_mean_log2" & fits$hormone %in% c("Testosterone", "Estradiol"), ]
  w <- stats::reshape(h[c("arm", "hormone", "estimate")], idvar = "arm", timevar = "hormone",
    direction = "wide")
  names(w) <- sub("^estimate\\.", "", names(w))
  m <- stats::aggregate(scores[[axis]], list(arm = scores$arm), function(z) mean(z, na.rm = TRUE))
  n <- stats::aggregate(scores[[axis]], list(arm = scores$arm), function(z) sum(!is.na(z)))
  tab <- merge(w, data.frame(arm = m$arm, score = m$x, n = n$x), by = "arm")
  fit <- stats::lm(score ~ Testosterone + Estradiol, data = tab, weights = tab$n)
  cf <- summary(fit)$coefficients
  ci <- stats::confint(fit)
  list(table = data.frame(rule = "A", tab),
    fit = data.frame(rule = "A", axis = axis, term = c("Testosterone", "Estradiol"),
      estimate = cf[c("Testosterone", "Estradiol"), 1L],
      ci_low = ci[c("Testosterone", "Estradiol"), 1L],
      ci_high = ci[c("Testosterone", "Estradiol"), 2L],
      p_value = cf[c("Testosterone", "Estradiol"), 4L],
      adj_r_squared = summary(fit)$adj.r.squared, row.names = NULL, stringsAsFactors = FALSE))
}

gs_statistics <- function(a, b, fits_a, fits_b, scaling) {
  get <- function(q) scaling$estimate[scaling$axis == "expression" & scaling$quantity == q]
  fold <- function(fits, h, x, r) fits$fold[fits$quantity == "log2_fold_change" &
    fits$hormone == h & fits$arm == x & fits$reference == r]
  data.frame(id = c("n_mice_rule_a", "n_mice_rule_b", "n_excluded_no_pump",
    "castration_testosterone_fold", "ovariectomy_estradiol_fold", "sham_sex_testosterone_fold",
    "sham_sex_estradiol_fold", "testosterone_pump_fold", "estradiol_pump_fold",
    "male_expression_response_span", "female_expression_response_span",
    "male_sensitivity_span_per_log2", "predicted_female_expression_span"),
    value = c(length(unique(a$id)), length(unique(b$id)), 44L - length(unique(a$id)),
      1 / fold(fits_b, "Testosterone", "m_g_v", "m_s_v"),
      1 / fold(fits_b, "Estradiol", "f_g_v", "f_s_v"),
      fold(fits_b, "Testosterone", "m_s_v", "f_s_v"),
      fold(fits_b, "Estradiol", "m_s_v", "f_s_v"),
      fold(fits_a, "Testosterone", "m_g_t", "m_g_v"),
      fold(fits_a, "Estradiol", "f_g_e", "f_g_v"),
      get("male_response_span"), get("female_response_span"),
      get("male_sensitivity_span_per_log2"), get("predicted_female_response_span")),
    stringsAsFactors = FALSE)
}

gs_check <- function(st) {
  expected <- unlist(GS_EXPECTED)[st$id]
  tol <- ifelse(grepl("^n_", st$id), 0, GS_TOLERANCE * pmax(1, abs(expected)))
  st$expected <- unname(expected)
  st$matches <- abs(st$value - st$expected) <= tol
  if (!all(st$matches)) {
    stop("Cited GDXHR steroid values no longer reproduce: ",
      paste(st$id[!st$matches], collapse = ", "), call. = FALSE)
  }
  st
}

gs_panel_steroids <- function(d) {
  p <- d
  p$hormone <- factor(p$hormone, levels = GS_HORMONES)
  # A non-detect has no value. It is drawn as an open symbol at the animal's own limit, which
  # is a ceiling on where it sits, never a measurement; the facet strip counts them.
  p$plotted <- ifelse(p$censored, p$limit, p$ratio)
  p$label <- factor(GS_ARM_LABELS[as.character(p$arm)], levels = unique(unname(GS_ARM_LABELS)))
  p$sex_label <- ifelse(p$sex == "m", "male", "female")
  counts <- stats::aggregate(censored ~ hormone, p, sum)
  strip <- stats::setNames(ifelse(counts$censored > 0,
    sprintf("%s (%d n.d.)", counts$hormone, counts$censored), as.character(counts$hormone)),
    counts$hormone)
  colours <- c(female = MSP_SEX_COLORS[["female"]], male = MSP_SEX_COLORS[["male"]])
  plot <- ggplot2::ggplot(p, ggplot2::aes(label, plotted)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = sex_label), outlier.shape = NA, linewidth = 0.22,
      colour = "black", width = 0.62, alpha = 0.3) +
    ggplot2::geom_point(ggplot2::aes(shape = censored, colour = sex_label),
      position = ggplot2::position_jitter(width = 0.13, height = 0, seed = GS_SEED),
      size = 0.8, stroke = 0.3) +
    ggplot2::facet_grid(hormone ~ sex_label, scales = "free_y",
      labeller = ggplot2::labeller(hormone = strip)) +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), guide = "none") +
    ggplot2::labs(x = NULL, y = msp_axis_title("Plasma", "steroid (area ratio)")) +
    msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 6.4, colour = "black"),
      axis.text = ggplot2::element_text(size = 6.2),
      axis.title = ggplot2::element_text(size = 7.5))
  list(plot = plot, width = 105, height = 165,
    data = p[c("id", "arm", "sex", "hormone", "ratio", "censored", "limit", "plotted")])
}

gs_panel_perturbation <- function(fits_a, fits_b) {
  keep <- function(f, refs) f[f$quantity == "log2_fold_change" & f$reference %in% refs &
    f$hormone %in% c("Testosterone", "Estradiol"), ]
  k <- rbind(keep(fits_b, c("f_s_v", "m_s_v")), keep(fits_a, c("f_g_v", "m_g_v")))
  k <- k[k$arm != "m_s_v", ]
  k$sex_label <- ifelse(substr(k$arm, 1L, 1L) == "m", "male", "female")
  k$row <- ifelse(k$reference %in% c("f_s_v", "m_s_v"), "GDX vs sham",
    paste(GS_ARM_LABELS[k$arm], "vs GDX"))
  k$row <- factor(k$row, levels = rev(c("GDX vs sham", "GDX+T vs GDX", "GDX+E vs GDX")))
  plot <- ggplot2::ggplot(k, ggplot2::aes(estimate, row, colour = sex_label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = 0.24) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), orientation = "y",
      width = 0, linewidth = 0.3) +
    ggplot2::geom_point(size = 1.1) +
    ggplot2::facet_grid(sex_label ~ hormone) +
    ggplot2::scale_colour_manual(values = MSP_SEX_COLORS[c("female", "male")], guide = "none") +
    ggplot2::labs(x = msp_axis_title("Hormone", "change (log2)"), y = NULL) +
    msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 6.4, colour = "black"),
      axis.text = ggplot2::element_text(size = 6.2),
      axis.title = ggplot2::element_text(size = 7.5))
  list(plot = plot, width = 105, height = 62, data = k)
}

gs_panel_scaling <- function(scaling) {
  k <- scaling[scaling$quantity %in% c("male_response_span", "female_response_span",
    "predicted_female_response_span"), ]
  k$label <- c(male_response_span = "castration,\nobserved",
    female_response_span = "ovariectomy,\nobserved",
    predicted_female_response_span = "ovariectomy, predicted\nat male sensitivity")[k$quantity]
  k$label <- factor(k$label, levels = rev(unique(k$label)))
  k$axis <- factor(c(expression = "Hepatocyte expression", lipid = "Liver lipidome")[k$axis],
    levels = c("Hepatocyte expression", "Liver lipidome"))
  k$kind <- ifelse(k$quantity == "predicted_female_response_span", "predicted", "observed")
  plot <- ggplot2::ggplot(k, ggplot2::aes(estimate, label, colour = kind)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey32", linewidth = 0.24) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), orientation = "y",
      width = 0, linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(shape = kind), size = 1.2) +
    ggplot2::facet_wrap(~axis, ncol = 1L) +
    ggplot2::scale_colour_manual(values = c(observed = "black", predicted = "grey55"),
      guide = "none") +
    ggplot2::scale_shape_manual(values = c(observed = 16, predicted = 1), guide = "none") +
    ggplot2::labs(y = NULL,
      x = msp_axis_title("Response", "(fraction of the sham \u2640 to sham \u2642 span)")) +
    msp_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 6.4, colour = "black"),
      axis.text = ggplot2::element_text(size = 6.2),
      axis.title = ggplot2::element_text(size = 7.5))
  list(plot = plot, width = 95, height = 62, data = k)
}

gs_panels <- function(a, fits_a, fits_b, scaling) {
  panels <- list(gdxhr_plasma_steroids_by_arm = gs_panel_steroids(a),
    gdxhr_hormone_perturbation = gs_panel_perturbation(fits_a, fits_b),
    gdxhr_response_vs_perturbation = gs_panel_scaling(scaling))
  dir.create(GS_PANEL_DIR, recursive = TRUE, showWarnings = FALSE)
  for (id in names(panels)) {
    manuscript_panel_graphics(panels[[id]]$plot, file.path(GS_PANEL_DIR, id),
      panels[[id]]$width, panels[[id]]$height)
  }
  message("Wrote ", length(panels), " candidate panels to ", GS_PANEL_DIR)
  panels
}

run_gdxhr_steroid_response <- function(args = commandArgs(TRUE)) {
  usage <- paste("Rscript scripts/workflows/59_gdxhr_steroid_response.R --validate-only |",
    "--output=FRESH_DIR [--panels] [--all-animals] [--half-limit]")
  if (identical(args, "--help")) return(cat(usage, "\n"))
  validate <- "--validate-only" %in% args
  panels <- "--panels" %in% args
  all_animals <- "--all-animals" %in% args
  half_limit <- "--half-limit" %in% args
  out_arg <- grep("^--output=.+$", args, value = TRUE)
  if (!validate && length(out_arg) != 1L) stop(usage, call. = FALSE)
  if (!validate) {
    output <- analysis_assert_not_approved_output(sub("^--output=", "", out_arg))
    if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  }
  a <- gs_steroids("A", all_animals, half_limit)
  b <- gs_steroids("B", all_animals, half_limit)
  fits_a <- gs_censored_fits(a, GS_CONTRASTS_A)
  fits_b <- gs_censored_fits(b, GS_CONTRASTS_B)
  scores_a <- gs_scores(a, GS_COUNTS_A)
  scores_b <- gs_scores(b, GS_COUNTS_B)
  scaling <- do.call(rbind, lapply(c("expression", "lipid"),
    function(x) gs_scaling(scores_b, fits_b, x)))
  power <- do.call(rbind, lapply(c("expression", "lipid"),
    function(x) gs_power(scores_b, scaling, x)))
  arms <- lapply(c("expression", "lipid"), function(x) gs_arm_level(scores_a, fits_a, x))
  st <- gs_statistics(a, b, fits_a, fits_b, scaling)
  print(st, row.names = FALSE, digits = 4)
  print(scaling, row.names = FALSE, digits = 3)
  print(power, row.names = FALSE, digits = 3)
  print(do.call(rbind, lapply(arms, `[[`, "fit")), row.names = FALSE, digits = 3)
  # The cited values are those of the default run; a sensitivity run moves them on purpose.
  check <- if (all_animals || half_limit) st else gs_check(st)
  if (validate) {
    return(invisible(list(statistics = st, scaling = scaling, power = power,
      fits_a = fits_a, fits_b = fits_b)))
  }
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(paste0(".", basename(output), "-"), tmpdir = dirname(output))
  dir.create(file.path(staging, "tables"), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  w <- function(x, f) utils::write.csv(x, file.path(staging, "tables", f), row.names = FALSE, na = "")
  w(rbind(fits_a, fits_b), "hormone_censored_estimates.csv")
  w(rbind(gs_complete_case(a), gs_complete_case(b)), "hormone_complete_case_medians.csv")
  w(unique(a[c("hormone", "detection_limit_area")]), "hormone_detection_limits.csv")
  w(rbind(scores_a, scores_b), "gdxhr_sex_axis_scores.csv")
  w(scaling, "response_vs_perturbation.csv")
  w(power, "per_sex_response_power.csv")
  w(do.call(rbind, lapply(arms, `[[`, "fit")), "arm_level_hormone_regression.csv")
  w(arms[[1L]]$table, "arm_level_expression_table.csv")
  w(arms[[2L]]$table, "arm_level_lipid_table.csv")
  w(st, "gdxhr_steroid_statistics.csv")
  w(check, "gdxhr_steroid_cited_values.csv")
  paths <- c(GS_STEROIDS, GS_LIPIDS, GS_SEX_GENES, GS_SEX_LIPIDS,
    file.path(c(GS_COUNTS_A, GS_COUNTS_B), "counts.csv"))
  utils::write.csv(data.frame(path = paths,
    sha256 = vapply(paths, digest::digest, character(1L), file = TRUE, algo = "sha256")),
    file.path(staging, "input_provenance.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(staging, "session_info.txt"))
  if (file.exists(output) || !file.rename(staging, output)) {
    stop("Could not publish to fresh directory: ", output, call. = FALSE)
  }
  message("Wrote the GDXHR steroid response tables to ", output)
  if (panels) gs_panels(a, fits_a, fits_b, scaling)
  invisible(st)
}

if (sys.nframe() == 0L) run_gdxhr_steroid_response()
