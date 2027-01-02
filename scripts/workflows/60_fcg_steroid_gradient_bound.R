#!/usr/bin/env Rscript
# Workflow 60: does plasma steroid titre grade the hepatic sex programme WITHIN a gonadal
# state, and if not, how large an effect do the data still allow? (Reviewer point 1.7,
# "How much of such differences is due to developmental effects of gonads vs activational
# effects of hormones?", which asks for a quantity and not a direction.)
#
# THE QUESTION, AND WHY IT NEEDS A BOUND. Workflow 59 shows the gonadectomy cohort answers
# the activational question by REMOVING a hormone. It cannot answer "how much", because
# every animal in it is at one of a few designed hormone levels and the gradient it does
# show is pump-delivered over 8-10 fold, which is pharmacological. The Four Core Genotypes
# cohort has the complementary property: nothing was administered, so its spread of plasma
# testosterone is natural between-animal variation, about a hundredfold WITHIN gonadal
# males. If the hepatic sex programme were graded by circulating titre, it would show here.
# It does not - and a null is worth nothing without the size of the effect it excludes, so
# the deliverable of this workflow is an upper bound, not a p value.
#
# THE CIRCULARITY, STATED UP FRONT, because it runs the wrong way for us. The score axis is
# the Testes-versus-Ovaries hepatocyte contrast of TableS3, computed on THESE 43 animals,
# and the span that every bound is divided by is the ovaries-to-testes distance in the same
# animals. Selecting the features that best separate the gonads, then measuring the gonad
# separation in the same mice, inflates that span; an inflated span makes any fixed slope a
# SMALLER fraction of it and so makes the bound look tighter than it is. The conditional
# slope itself is much less exposed, since it is estimated within gonad after the gonad term
# is fitted, but the denominator is. gb_crossfit() therefore re-derives weights, span and
# slope by repeated split-half cross-fitting - weights from the training mice, score, span
# and slope from the held-out mice, which no training mouse entered - and the reported bound
# is accompanied by the cross-fitted one. If the two disagree materially, the cross-fitted
# number is the one to quote.
#
# WHICH MICE. The repository's 43-mouse rule: the Four Core Genotypes animals only. The six
# XYM (WT) wild-type males of the steroid workbooks are not in data/cohorts/fcg/sci_metadata.csv
# and are dropped by the join, which is also the rule's own definition. gb_assert_cohort()
# enforces 43 and the 10/11/11/11 group sizes rather than leaving it to this comment.
#
# THE HORMONE VALUES ARE CALIBRATED HERE, unlike the GDXHR run: the FCG workbooks carry
# "Calculated Concentration" for testosterone and estradiol, so these are ng/mL and the
# ranges are quotable as concentrations. They still must not be compared in absolute terms
# with the GDXHR area ratios (see the README beside the data).
#
# NON-DETECTS. Testosterone is detected in all 63 assayed animals and estradiol in 61 of 63,
# so unlike Workflow 59 this workflow does not need a Tobit model for its primary result;
# it drops the non-detects of an analyte and records how many it dropped. That is a
# complete-case analysis and it is only defensible because the loss is 0 of 43 for the
# headline hormone. The estradiol strata lose two animals and say so in every row.
#
# OUTPUTS (results/current/60_fcg_steroid_gradient/):
#   fcg_steroid_scores.csv    per animal: gonad, allosome, hormones, score, span-scaled score
#   fcg_gradient_models.csv   every model: slope per doubling, CI, p, n, circular flag
#   fcg_gradient_bounds.csv   THE DELIVERABLE: per doubling and over the observed range
#   fcg_crossfit_bound.csv    the split-half cross-fitted bound, guarding the span above
#   fcg_headline_bound.csv    THE ROW A DOC QUOTES: the bound corrected for that circularity
#
# USAGE
#   Rscript scripts/workflows/60_fcg_steroid_gradient_bound.R --validate-only
#   Rscript scripts/workflows/60_fcg_steroid_gradient_bound.R

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

GB_STEROIDS <- "data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv"
GB_META <- "data/cohorts/fcg/sci_metadata.csv"
GB_COUNTS <- "data/RNA/cell_type_counts/fcg_cell_types"
GB_SEX_GENES <- paste0("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/",
  "supplementary_tables/TableS3_FCG_sciRNAseq_as_run.csv")
GB_OUT <- "results/current/60_fcg_steroid_gradient"

GB_NTOP_GENES <- 250L
GB_SEED <- 20270102L
GB_CROSSFIT_SPLITS <- 200L
GB_GROUP_SIZES <- c(XXO = 10L, XXT = 11L, XYO = 11L, XYT = 11L)
GB_HORMONES <- c("Testosterone", "Estradiol", "Progesterone")

# Values the reviewer response quotes. A change here is a change to a Doc sentence, so the
# check fails loudly rather than letting the number drift.
GB_EXPECTED <- list(
  n_mice = 43,
  conditional_t_slope = 0.0057,
  conditional_t_bound_per_doubling_pct = 2.50,
  conditional_t_bound_over_range_pct = 16.6,
  observed_log2_range = 6.66)
GB_TOLERANCE <- 0.15

gb_norm_id <- function(x) gsub("-", "_", x)

# The cohort rule, enforced: 43 Four Core Genotypes animals in the documented group sizes.
gb_assert_cohort <- function(d) {
  if (nrow(d) != GB_EXPECTED$n_mice) {
    stop("Expected ", GB_EXPECTED$n_mice, " FCG animals, joined ", nrow(d), call. = FALSE)
  }
  seen <- table(factor(d$group, levels = names(GB_GROUP_SIZES)))
  if (!identical(as.integer(seen), unname(GB_GROUP_SIZES))) {
    stop("FCG group sizes are ", paste(seen, collapse = "/"), ", expected ",
      paste(GB_GROUP_SIZES, collapse = "/"), call. = FALSE)
  }
  d
}

# Steroids joined to the RNA samples. The workbook's own sample label IS the mouse label,
# and the wild-type males have labels (M1..M6) that no FCG metadata row carries, so the
# join itself applies the 43-mouse rule.
gb_steroids <- function() {
  s <- utils::read.csv(GB_STEROIDS, stringsAsFactors = FALSE)
  s <- s[s$cohort == "FCG" & s$analyte %in% GB_HORMONES, ]
  # The two FCG runs are two measurements of the same animals and agree in every shared
  # cell (README); take the first occurrence so that no animal is counted twice.
  s <- s[!duplicated(s[c("sample", "analyte")]), ]
  meta <- utils::read.csv(GB_META, stringsAsFactors = FALSE)
  meta$id <- gb_norm_id(meta$sequencing_name)
  w <- stats::reshape(s[c("sample", "analyte", "value", "censored")],
    idvar = "sample", timevar = "analyte", direction = "wide")
  names(w) <- sub("^value\\.", "", sub("^censored\\.", "cens_", names(w)))
  d <- merge(meta, w, by.x = "mouse_label", by.y = "sample")
  d$gonad <- factor(d$gonadal_type, levels = c("Ovaries", "Testes"))
  gb_assert_cohort(d[order(d$id), ])
}

# Hepatocyte sex score: the same construction as Workflow 59, so the two cohorts are
# measured on one ruler - top 250 up minus top 250 down by the Testes-vs-Ovaries hepatocyte
# t statistic, on row z-scored logCPM.
gb_logcpm <- function() {
  counts <- utils::read.csv(file.path(GB_COUNTS, "counts.csv"), row.names = 1L,
    check.names = FALSE)
  profiles <- utils::read.csv(file.path(GB_COUNTS, "profiles.csv"), stringsAsFactors = FALSE)
  profiles <- profiles[profiles$cell_type == "Hepatocytes", ]
  m <- as.matrix(counts[, profiles$profile_id])
  colnames(m) <- gb_norm_id(profiles$sample_name)
  y <- DGEList(m)
  y <- calcNormFactors(y[filterByExpr(y), , keep.lib.sizes = FALSE])
  cpm(y, log = TRUE)
}

gb_score <- function(mat, weights, ntop = GB_NTOP_GENES) {
  w <- weights[names(weights) %in% rownames(mat)]
  if (length(w) < 2L * ntop) {
    stop("Too few weighted genes shared with the FCG matrix: ", length(w), call. = FALSE)
  }
  z <- t(scale(t(mat)))
  up <- names(sort(w, decreasing = TRUE))[seq_len(ntop)]
  down <- names(sort(w))[seq_len(ntop)]
  colMeans(z[up, , drop = FALSE], na.rm = TRUE) - colMeans(z[down, , drop = FALSE], na.rm = TRUE)
}

gb_table_weights <- function() {
  s3 <- utils::read.csv(GB_SEX_GENES, stringsAsFactors = FALSE, check.names = FALSE)
  w <- stats::setNames(s3[["Testes vs Ovaries_tval_Hepatocytes"]], s3[[1L]])
  w[!is.na(w)]
}

# Span scaling: 0 at the gonadal-female mean, 1 at the gonadal-male mean, so every slope
# below reads as "fraction of the ovaries-to-testes difference per doubling of hormone".
gb_scale <- function(score, gonad) {
  mu <- tapply(score, gonad, mean)
  (score - mu[["Ovaries"]]) / (mu[["Testes"]] - mu[["Ovaries"]])
}

# One linear model. `adjust_gonad` is the whole point: without it the slope simply
# rediscovers that males have more testosterone AND a male liver, which is not a gradient
# but the gonad effect wearing a hormone's clothes. Those rows are kept and flagged
# circular so that the contrast between the two is visible rather than asserted.
gb_model <- function(d, hormone, adjust_gonad, label, stratum_note = NA_character_) {
  x <- d[!is.na(d[[hormone]]) & !d[[paste0("cens_", hormone)]], ]
  x$lh <- log2(x[[hormone]])
  x <- x[is.finite(x$lh) & is.finite(x$score_span), ]
  ok <- nrow(x) >= 8L && (!adjust_gonad || nlevels(droplevels(x$gonad)) == 2L)
  if (!ok) {
    return(data.frame(model = label, hormone = hormone, circular = !adjust_gonad,
      n = nrow(x), slope_per_doubling = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
      se = NA_real_, p_value = NA_real_, observed_log2_range = NA_real_,
      note = "too few animals", stringsAsFactors = FALSE))
  }
  fit <- if (adjust_gonad) stats::lm(score_span ~ gonad + lh, data = x) else
    stats::lm(score_span ~ lh, data = x)
  b <- summary(fit)$coefficients["lh", ]
  ci <- stats::confint(fit)["lh", ]
  # The range a bound is projected over is the range the model can actually see. With gonad
  # in the model that is the spread WITHIN a gonadal state, not the gap between them, so
  # take the largest within-gonad range rather than the pooled one, which would borrow the
  # between-gonad separation the model has already removed.
  rng <- if (adjust_gonad) {
    max(tapply(x$lh, droplevels(x$gonad), function(z) diff(range(z))))
  } else {
    diff(range(x$lh))
  }
  data.frame(model = label, hormone = hormone, circular = !adjust_gonad, n = nrow(x),
    slope_per_doubling = unname(b[[1L]]), ci_low = unname(ci[[1L]]),
    ci_high = unname(ci[[2L]]), se = unname(b[[2L]]), p_value = unname(b[[4L]]),
    observed_log2_range = rng, note = stratum_note, stringsAsFactors = FALSE)
}

# The bound: the largest graded effect the interval still permits, in span units per
# doubling and projected over the hormone range actually observed.
gb_bounds <- function(models) {
  m <- models[!is.na(models$ci_low) & !models$circular, ]
  worst <- pmax(abs(m$ci_low), abs(m$ci_high))
  data.frame(model = m$model, hormone = m$hormone, n = m$n,
    slope_per_doubling = m$slope_per_doubling, ci_low = m$ci_low, ci_high = m$ci_high,
    observed_log2_range = m$observed_log2_range,
    max_pct_of_span_per_doubling = 100 * worst,
    max_pct_of_span_over_range = 100 * worst * m$observed_log2_range,
    stringsAsFactors = FALSE)
}

# Split-half cross-fitting, the guard on the circularity named at the top. Weights are
# recomputed by limma on the training half with the same gonadal contrast TableS3 uses;
# the score, the span and the slope are then computed only on the held-out half, so no
# animal contributes to both the features it is scored on and its own score.
#
# A HALVED SAMPLE WIDENS AN INTERVAL WHETHER OR NOT ANYTHING IS CIRCULAR, so comparing a
# 21-mouse cross-fitted bound with the 43-mouse headline would charge the circularity for
# the sample size and overstate the problem. Each split therefore fits the SAME held-out
# animals twice: once with the cross-fitted weights and once with the published TableS3
# weights, which those animals helped to compute. The two differ only in the weights, so
# their ratio is the circularity on its own, and `inflation_ratio` is the factor by which
# the headline bound should be widened.
gb_crossfit <- function(d, lcpm, hormone = "Testosterone", splits = GB_CROSSFIT_SPLITS) {
  set.seed(GB_SEED)
  ids <- d$id
  tw <- gb_table_weights()
  out <- vector("list", splits)
  for (i in seq_len(splits)) {
    train <- unlist(lapply(split(ids, d$group), function(g) sample(g, ceiling(length(g) / 2))))
    test <- setdiff(ids, train)
    dt <- d[match(test, d$id), ]
    if (nlevels(droplevels(dt$gonad)) < 2L) next
    g <- droplevels(d$gonad[match(train, d$id)])
    des <- stats::model.matrix(~ g)
    fit <- eBayes(lmFit(lcpm[, train, drop = FALSE], des))
    w <- stats::setNames(fit$t[, 2L], rownames(lcpm))
    sub <- lcpm[, test, drop = FALSE]
    fit_one <- function(weights, label) {
      x <- dt
      x$score_span <- gb_scale(unname(gb_score(sub, weights)[x$id]), x$gonad)
      gb_model(x, hormone, TRUE, label)
    }
    cf <- fit_one(w[!is.na(w)], "crossfit")
    ins <- fit_one(tw, "in_sample_same_animals")
    out[[i]] <- data.frame(split = i, n = cf$n, range = cf$observed_log2_range,
      cf_slope = cf$slope_per_doubling,
      cf_worst = max(abs(cf$ci_low), abs(cf$ci_high)),
      ins_worst = max(abs(ins$ci_low), abs(ins$ci_high)))
  }
  r <- do.call(rbind, out)
  r <- r[stats::complete.cases(r), ]
  q <- function(z, p) 100 * stats::quantile(z, p, names = FALSE)
  data.frame(hormone = hormone, splits = nrow(r),
    median_n_held_out = stats::median(r$n),
    median_slope_per_doubling = stats::median(r$cf_slope),
    crossfit_median_pct_per_doubling = 100 * stats::median(r$cf_worst),
    same_animals_in_sample_median_pct_per_doubling = 100 * stats::median(r$ins_worst),
    inflation_ratio = stats::median(r$cf_worst / r$ins_worst),
    inflation_ratio_q90 = stats::quantile(r$cf_worst / r$ins_worst, 0.9, names = FALSE),
    crossfit_median_pct_over_range = 100 * stats::median(r$cf_worst * r$range),
    crossfit_q90_pct_over_range = q(r$cf_worst * r$range, 0.9),
    stringsAsFactors = FALSE)
}

# The single number reviewer point 1.7 quotes. The raw bound divides by a span estimated
# with the same animals that chose the genes, so it is optimistic; gb_crossfit() measures
# that optimism at equal sample size and this applies it. QUOTE THE CORRECTED ROW.
gb_headline <- function(bounds, cross) {
  b <- bounds[bounds$model == "all 43, ~gonad + hormone" & bounds$hormone == "Testosterone", ]
  data.frame(
    quantity = c("pct_of_span_per_doubling", "pct_of_span_over_observed_range"),
    raw = c(b$max_pct_of_span_per_doubling, b$max_pct_of_span_over_range),
    circularity_inflation_ratio = cross$inflation_ratio,
    corrected = c(b$max_pct_of_span_per_doubling, b$max_pct_of_span_over_range) *
      cross$inflation_ratio,
    n = b$n, observed_log2_range = b$observed_log2_range,
    basis = "raw = TableS3 weights on all 43; corrected = raw x the split-half inflation ratio",
    stringsAsFactors = FALSE)
}

gb_check <- function(models, bounds) {
  row <- models[models$model == "all 43, ~gonad + hormone" & models$hormone == "Testosterone", ]
  bd <- bounds[bounds$model == row$model & bounds$hormone == "Testosterone", ]
  got <- c(conditional_t_slope = row$slope_per_doubling,
    conditional_t_bound_per_doubling_pct = bd$max_pct_of_span_per_doubling,
    conditional_t_bound_over_range_pct = bd$max_pct_of_span_over_range,
    observed_log2_range = row$observed_log2_range)
  for (k in names(got)) {
    want <- GB_EXPECTED[[k]]
    if (abs(got[[k]] - want) > GB_TOLERANCE * max(abs(want), 1e-3)) {
      stop("Workflow 60 moved a number the reviewer response quotes: ", k, " is ",
        signif(got[[k]], 4), ", expected about ", want,
        ". Check before changing any Doc.", call. = FALSE)
    }
  }
  invisible(got)
}

gb_main <- function(validate_only = FALSE) {
  d <- gb_steroids()
  lcpm <- gb_logcpm()
  if (!all(d$id %in% colnames(lcpm))) {
    stop("Hepatocyte profiles missing for ",
      paste(setdiff(d$id, colnames(lcpm)), collapse = ", "), call. = FALSE)
  }
  lcpm <- lcpm[, d$id, drop = FALSE]
  d$score_raw <- unname(gb_score(lcpm, gb_table_weights())[d$id])
  d$score_span <- gb_scale(d$score_raw, d$gonad)

  f <- d[d$gonad == "Ovaries", ]
  m <- d[d$gonad == "Testes", ]
  models <- do.call(rbind, list(
    gb_model(d, "Testosterone", FALSE, "all 43, hormone only"),
    gb_model(d, "Testosterone", TRUE, "all 43, ~gonad + hormone"),
    gb_model(f, "Testosterone", FALSE, "gonadal females"),
    gb_model(m, "Testosterone", FALSE, "gonadal males"),
    gb_model(d, "Estradiol", FALSE, "all 43, hormone only"),
    gb_model(d, "Estradiol", TRUE, "all 43, ~gonad + hormone"),
    gb_model(f, "Estradiol", FALSE, "gonadal females"),
    gb_model(m, "Estradiol", FALSE, "gonadal males"),
    gb_model(f, "Progesterone", FALSE, "gonadal females")))
  # A within-gonad stratum is not circular in the sense the flag marks: no gonad contrast
  # is being rediscovered inside one gonadal state.
  models$circular <- models$circular & !grepl("^gonadal ", models$model)
  bounds <- gb_bounds(models)
  got <- gb_check(models, bounds)
  cross <- gb_crossfit(d, lcpm)
  headline <- gb_headline(bounds, cross)

  cat("\nFCG gradient models (span units per doubling)\n")
  print(models[c("model", "hormone", "circular", "n", "slope_per_doubling", "ci_low",
    "ci_high", "p_value")], row.names = FALSE, digits = 3)
  cat("\nBounds\n")
  print(bounds[c("model", "hormone", "n", "max_pct_of_span_per_doubling",
    "max_pct_of_span_over_range")], row.names = FALSE, digits = 3)
  cat("\nSplit-half cross-fit, guarding the span denominator\n")
  print(cross, row.names = FALSE, digits = 3)
  cat("\nHeadline bound, raw and corrected for the circular span\n")
  print(headline[c("quantity", "raw", "circularity_inflation_ratio", "corrected")],
    row.names = FALSE, digits = 3)
  cat("\nFor reviewer point 1.7, QUOTE THE CORRECTED COLUMN: within a gonadal state the\n",
    "data exclude any graded testosterone effect larger than ",
    signif(headline$corrected[[1L]], 2),
    "% of the ovaries-to-testes\n span per doubling, that is ",
    signif(headline$corrected[[2L]], 2), "% over the ",
    signif(got[["observed_log2_range"]], 3),
    " doublings of testosterone actually observed.\n", sep = "")

  if (validate_only) {
    cat("\n--validate-only: nothing written.\n")
    return(invisible(list(models = models, bounds = bounds, crossfit = cross,
      headline = headline)))
  }
  dir.create(GB_OUT, recursive = TRUE, showWarnings = FALSE)
  keep <- c("mouse_label", "id", "group", "gonadal_type", "allosome_type", GB_HORMONES,
    "score_raw", "score_span")
  utils::write.csv(d[keep], file.path(GB_OUT, "fcg_steroid_scores.csv"), row.names = FALSE)
  utils::write.csv(models, file.path(GB_OUT, "fcg_gradient_models.csv"), row.names = FALSE)
  utils::write.csv(bounds, file.path(GB_OUT, "fcg_gradient_bounds.csv"), row.names = FALSE)
  utils::write.csv(cross, file.path(GB_OUT, "fcg_crossfit_bound.csv"), row.names = FALSE)
  utils::write.csv(headline, file.path(GB_OUT, "fcg_headline_bound.csv"), row.names = FALSE)
  cat("\nWritten to ", GB_OUT, "\n", sep = "")
  invisible(list(models = models, bounds = bounds, crossfit = cross, headline = headline))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  gb_main(validate_only = "--validate-only" %in% args)
}
