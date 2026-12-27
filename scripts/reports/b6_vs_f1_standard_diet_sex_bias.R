#!/usr/bin/env Rscript
# Does the standard-diet lipid sex difference of Figure 7 survive in pure C57BL/6J of the same age?
#
# The Figure 7 cohort (CF453) is a 38-week-old F1 hybrid on standard or Western diet. A reviewer can
# say its standard-diet sex differences are an artefact of the F1 background or of the age. CSB343
# is an independent 38-week-old pure C57BL/6J liver lipidome, six females and six males, standard
# diet only, measured in its own batch. This script asks whether the same lipids differ by sex in
# the same direction there.
#
# What it computes, one table each:
#   effects          Every lipid measured in both cohorts: the B6 male-minus-female log2 effect and
#                    the CF453 standard-diet and Western-diet effects, with the Workflow 50 status
#                    of each cohort's annotation and the harmonised lipid class.
#   agreement        Direction agreement over the lipids that are sex-biased on CF453 standard diet
#                    (BH q <= 0.05), overall and split by which sex they favour, with the
#                    permutation p value below.
#   agreement_rt     The same, over the subset whose annotation is retention-time confirmed against
#                    the FCG panel in BOTH cohorts (Workflow 50 status rt_matched_same_name or
#                    rt_matched_renamed). A name match alone can pair two different compounds; this
#                    is the conservative read of the same question.
#   opposite         The lipids that are sex-biased on CF453 standard diet and go the other way in
#                    B6, one row each, and `opposite_classes`, their count by lipid class against
#                    the class's share of the tested set. These are the disagreements, listed so
#                    they can be read rather than summarised away.
#   gap              The Figure 7F quantity -- half the gap between the FCG male-biased and the FCG
#                    female-biased lipids -- computed per mouse in each cohort and arm, so the B6
#                    standard-diet gap can be put beside CF453's two diets on one axis.
#   classes          Mean male-minus-female effect of each lipid class with at least five species in
#                    the shared set, in all three arms.
#
# Test. Agreement is tested by permuting the B6 sex labels: with six mice per sex the sex effect is
# a plain difference of group means, so all choose(12, 6) = 924 relabellings are enumerated exactly
# by one matrix product and no sampling is involved. The p value is the share of relabellings whose
# agreement count is at least the observed one. A binomial test is NOT used: the lipids are
# strongly correlated with one another, so its independence assumption fails and it would give a
# p value far too small. The permutation keeps that correlation intact, because it relabels mice.
#
# Limits, to be stated wherever these numbers are used:
#   - The two cohorts were measured in separate batches, on different backgrounds (F1 hybrid vs pure
#     C57BL/6J). Effect sizes are therefore not directly comparable; direction is.
#   - CSB343 has no Western-diet arm. Nothing here tests whether Western diet widens the sex
#     difference. That claim rests on CF453 alone and must keep saying so.
#   - The lipids tested are chosen by their CF453 significance, so their B6 effects are shrunk
#     towards zero by regression to the mean. Direction agreement is not affected by this; the
#     ratio of the two effect sizes is.
#
# Written for both the FCG manuscript (Figure 7 robustness) and the Blakytny manuscript's last
# figure, which makes the same point; the output names are deliberately cohort-neutral.
#
# Usage: Rscript scripts/reports/b6_vs_f1_standard_diet_sex_bias.R --output=FRESH_DIR | --validate-only
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))
source("scripts/config/analysis_release.R")
source("scripts/config/plotting_themes.R")
source("scripts/reports/manuscript_panel_io.R")
source("scripts/core/lipid_crosswalk.R")
source("scripts/core/lipid_classes.R")

B6_EXPERIMENT <- "b6_38wk_liver_csb343"
F1_EXPERIMENT <- "cf453_liver_diet_20260617"
# Workflow 50 statuses in which the annotation was checked against the FCG panel by retention time.
RT_CONFIRMED <- c("rt_matched_same_name", "rt_matched_renamed")
QC_CV_MAX <- 30

bvf_paths <- function() c(
  b6_lipids = sprintf("data/metabolomics/%s/%s_lipids.csv", B6_EXPERIMENT, B6_EXPERIMENT),
  b6_samples = sprintf("data/metabolomics/%s/%s_samples.csv", B6_EXPERIMENT, B6_EXPERIMENT),
  f1_lipids = sprintf("data/metabolomics/%s/%s_lipids.csv", F1_EXPERIMENT, F1_EXPERIMENT),
  f1_samples = sprintf("data/metabolomics/%s/%s_samples.csv", F1_EXPERIMENT, F1_EXPERIMENT),
  crosswalk = "data/metabolomics/lipid_crosswalk.csv",
  fcg_lipids = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic/ttop_full_list.RData")

# One experiment's Workflow 49 table as a log2 matrix with Workflow 50 names, keeping only lipids
# that pass the QC-CV cut and are positive and finite in every sample.
bvf_read <- function(experiment, lipids_path, samples_path, cw) {
  d <- utils::read.csv(lipids_path, check.names = FALSE, stringsAsFactors = FALSE)
  s <- utils::read.csv(samples_path, stringsAsFactors = FALSE)
  msp_require(d, c("lipid", "qc_cv_percent"))
  msp_require(s, c("sample_id", "class"))
  stopifnot(all(s$sample_id %in% names(d)), !anyDuplicated(s$sample_id))
  x <- as.matrix(d[, s$sample_id, drop = FALSE])
  keep <- d$qc_cv_percent <= QC_CV_MAX & rowSums(!is.finite(x) | x <= 0) == 0L
  stopifnot(any(keep))
  d <- d[keep, , drop = FALSE]
  x <- log2(x[keep, , drop = FALSE])
  rownames(x) <- lipid_crosswalk_names(experiment, d$lipid, cw = cw)
  e <- cw[cw$experiment == experiment, , drop = FALSE]
  list(x = x, samples = s, status = e$status[match(d$lipid, e$lipid)],
    n_read = nrow(x), n_dropped = sum(!keep))
}

# Male minus female within one group of mice, lipid by lipid: a plain difference of group means.
bvf_difference <- function(x, male) rowMeans(x[, male, drop = FALSE]) - rowMeans(x[, !male, drop = FALSE])

# limma's moderated test of the same contrast, for the q values.
bvf_fit <- function(x, design, contrasts) {
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(x, design), contrasts))
  out <- lapply(colnames(contrasts), function(k)
    limma::topTable(fit, coef = k, number = Inf, sort.by = "none")[c("logFC", "t", "P.Value", "adj.P.Val")])
  stats::setNames(out, colnames(contrasts))
}

# All choose(n, n/2) relabellings of a balanced two-group design, as a +-1/n contrast matrix: one
# column per relabelling, so x %*% M gives every permuted group-mean difference at once.
bvf_relabellings <- function(n) {
  stopifnot(n %% 2L == 0L)
  half <- n %/% 2L
  sets <- utils::combn(n, half)
  m <- matrix(-1 / half, nrow = n, ncol = ncol(sets))
  m[cbind(as.vector(sets), rep(seq_len(ncol(sets)), each = half))] <- 1 / half
  m
}

# Share of relabellings whose direction-agreement count reaches the observed one. The observed
# labelling is one of the 924, so the p value can never be zero.
bvf_permutation_p <- function(x, reference_sign, relabellings) {
  permuted <- x %*% relabellings
  counts <- colSums(sign(permuted) == reference_sign)
  list(p = mean(counts >= counts[1L]), observed = counts[1L], null_mean = mean(counts),
    null_lo = unname(stats::quantile(counts, .025)), null_hi = unname(stats::quantile(counts, .975)),
    n_relabellings = ncol(relabellings))
}

# Direction agreement of one subset of lipids, with its exact permutation p value.
bvf_agreement <- function(subset, b6, f1_effect, male, relabellings, label) {
  stopifnot(any(subset))
  reference <- sign(f1_effect[subset])
  perm <- bvf_permutation_p(b6$x[subset, , drop = FALSE], reference, relabellings)
  data.frame(set = label, lipids = sum(subset), agree = perm$observed,
    pct_agree = 100 * perm$observed / sum(subset), null_mean_pct = 100 * perm$null_mean / sum(subset),
    null_lo_pct = 100 * perm$null_lo / sum(subset), null_hi_pct = 100 * perm$null_hi / sum(subset),
    perm_p = perm$p, n_relabellings = perm$n_relabellings,
    mean_f1_effect = mean(f1_effect[subset]),
    mean_b6_effect = mean(bvf_difference(b6$x, male)[subset]), stringsAsFactors = FALSE)
}

# Figure 7F's quantity in one cohort: per mouse, half the gap between the FCG male-biased and the
# FCG female-biased lipids. A shift of every lipid towards one sex cancels out.
bvf_gap <- function(x, fcg, lipids) {
  use <- lipids[lipids %in% rownames(x)]
  direction <- sign(fcg$logFC[match(use, fcg$ID)])
  up <- colMeans(x[use[direction > 0], , drop = FALSE])
  down <- colMeans(x[use[direction < 0], , drop = FALSE])
  data.frame(sample_id = colnames(x), lipids = length(use), male_biased = up,
    female_biased = down, gap = (up - down) / 2, stringsAsFactors = FALSE, row.names = NULL)
}

bvf_analysis <- function(paths) {
  cw <- lipid_crosswalk_table(paths[["crosswalk"]])
  b6 <- bvf_read(B6_EXPERIMENT, paths[["b6_lipids"]], paths[["b6_samples"]], cw)
  f1 <- bvf_read(F1_EXPERIMENT, paths[["f1_lipids"]], paths[["f1_samples"]], cw)
  stopifnot(setequal(b6$samples$class, c("F_SD", "M_SD")),
    setequal(f1$samples$class, c("F_SD", "F_WD", "M_SD", "M_WD")))
  male <- startsWith(b6$samples$class, "M")
  stopifnot(sum(male) == 6L, sum(!male) == 6L)

  b6_fit <- bvf_fit(b6$x, cbind(`(Intercept)` = 1, male = as.integer(male)),
    cbind(sex = c(0, 1)))[["sex"]]
  f1_group <- factor(f1$samples$class, levels = c("F_SD", "F_WD", "M_SD", "M_WD"))
  f1_fit <- bvf_fit(f1$x, stats::model.matrix(~ 0 + f1_group),
    cbind(sex_SD = c(-1, 0, 1, 0), sex_WD = c(0, -1, 0, 1)))
  # One BH family over both diet contrasts, as Workflow 15 does.
  f1_q <- matrix(stats::p.adjust(c(f1_fit$sex_SD$P.Value, f1_fit$sex_WD$P.Value), "BH"), ncol = 2L,
    dimnames = list(NULL, c("sex_SD", "sex_WD")))

  shared <- intersect(rownames(b6$x), rownames(f1$x))
  stopifnot(length(shared) > 100L)
  ib <- match(shared, rownames(b6$x))
  i1 <- match(shared, rownames(f1$x))
  effects <- data.frame(lipid = shared, lipid_class = harmonised_lipid_class(shared),
    b6_effect = b6_fit$logFC[ib], b6_p = b6_fit$P.Value[ib], b6_q = b6_fit$adj.P.Val[ib],
    f1_sd_effect = f1_fit$sex_SD$logFC[i1], f1_sd_q = f1_q[i1, "sex_SD"],
    f1_wd_effect = f1_fit$sex_WD$logFC[i1], f1_wd_q = f1_q[i1, "sex_WD"],
    b6_status = b6$status[ib], f1_status = f1$status[i1], stringsAsFactors = FALSE)
  effects$same_direction <- sign(effects$b6_effect) == sign(effects$f1_sd_effect)
  effects$rt_confirmed_both <- effects$b6_status %in% RT_CONFIRMED & effects$f1_status %in% RT_CONFIRMED

  relabellings <- bvf_relabellings(ncol(b6$x))
  stopifnot(ncol(relabellings) == choose(12L, 6L))
  # Column 1 of combn(12, 6) is mice 1-6, the six females, so flip the sign to put the observed
  # labelling first: the permutation set is symmetric, so this only chooses which column is index 1.
  relabellings[, 1L] <- -relabellings[, 1L]
  stopifnot(isTRUE(all.equal(unname(as.vector(b6$x[1L, , drop = FALSE] %*% relabellings[, 1L])),
    unname(bvf_difference(b6$x, male)[1L]))))
  b6_shared <- list(x = b6$x[ib, , drop = FALSE])

  sd_biased <- effects$f1_sd_q <= .05
  agreement <- rbind(
    bvf_agreement(sd_biased, b6_shared, effects$f1_sd_effect, male, relabellings,
      "CF453 standard-diet sex-biased (q <= 0.05)"),
    bvf_agreement(sd_biased & effects$f1_sd_effect > 0, b6_shared, effects$f1_sd_effect, male,
      relabellings, "... of those, higher in males"),
    bvf_agreement(sd_biased & effects$f1_sd_effect < 0, b6_shared, effects$f1_sd_effect, male,
      relabellings, "... of those, higher in females"),
    bvf_agreement(rep(TRUE, nrow(effects)), b6_shared, effects$f1_sd_effect, male, relabellings,
      "every shared lipid"))
  agreement$agree_and_b6_significant <- c(
    sum(sd_biased & effects$same_direction & effects$b6_q <= .05),
    sum(sd_biased & effects$f1_sd_effect > 0 & effects$same_direction & effects$b6_q <= .05),
    sum(sd_biased & effects$f1_sd_effect < 0 & effects$same_direction & effects$b6_q <= .05),
    sum(effects$same_direction & effects$b6_q <= .05))

  rt <- effects$rt_confirmed_both
  agreement_rt <- rbind(
    bvf_agreement(sd_biased & rt, b6_shared, effects$f1_sd_effect, male, relabellings,
      "RT-confirmed in both, CF453 standard-diet sex-biased"),
    bvf_agreement(rt, b6_shared, effects$f1_sd_effect, male, relabellings,
      "RT-confirmed in both, every shared lipid"))

  # Two senses of "disagrees": the B6 effect merely points the other way, or it points the other way
  # AND is itself BH-significant in B6, which is the contradiction a reviewer would press on.
  is_opposite <- sd_biased & !effects$same_direction
  opposite <- effects[is_opposite,
    c("lipid", "lipid_class", "f1_sd_effect", "f1_sd_q", "b6_effect", "b6_q",
      "rt_confirmed_both", "b6_status", "f1_status")]
  opposite$b6_significant <- opposite$b6_q <= .05
  opposite <- opposite[order(!opposite$b6_significant, opposite$b6_q), ]
  tested <- table(effects$lipid_class[sd_biased])
  cnt <- function(sel) as.integer(table(factor(effects$lipid_class[sel], levels = names(tested))))
  opposite_classes <- data.frame(lipid_class = names(tested), tested = as.integer(tested),
    agree = cnt(sd_biased & effects$same_direction), opposite = cnt(is_opposite),
    opposite_and_b6_significant = cnt(is_opposite & effects$b6_q <= .05), stringsAsFactors = FALSE)
  opposite_classes$pct_opposite <- 100 * opposite_classes$opposite / opposite_classes$tested
  opposite_classes$pct_opposite_overall <- 100 * sum(is_opposite) / sum(sd_biased)
  opposite_classes$pct_opposite_and_significant_overall <-
    100 * sum(is_opposite & effects$b6_q <= .05) / sum(sd_biased)
  opposite_classes <- opposite_classes[order(-opposite_classes$opposite_and_b6_significant,
    -opposite_classes$opposite, opposite_classes$lipid_class), ]

  env <- new.env(parent = emptyenv())
  load(paths[["fcg_lipids"]], envir = env)
  fcg <- env$ttop_full_list[["Testes vs Ovaries"]][["Testes vs Ovaries"]]
  msp_require(fcg, c("logFC", "adj.P.Val"), "ID")
  fcg_biased <- fcg$ID[fcg$adj.P.Val <= .05]
  fcg_biased <- fcg_biased[fcg_biased %in% shared]
  stopifnot(length(fcg_biased) > 50L)
  gap_b6 <- bvf_gap(b6$x[ib, , drop = FALSE], fcg, fcg_biased)
  gap_b6$cohort <- "C57BL/6J 38 wk (CSB343)"
  gap_b6$arm <- b6$samples$class[match(gap_b6$sample_id, b6$samples$sample_id)]
  gap_f1 <- bvf_gap(f1$x[i1, , drop = FALSE], fcg, fcg_biased)
  gap_f1$cohort <- "F1 hybrid 38 wk (CF453)"
  gap_f1$arm <- f1$samples$class[match(gap_f1$sample_id, f1$samples$sample_id)]
  per_mouse <- rbind(gap_b6, gap_f1)
  gap <- do.call(rbind, lapply(split(per_mouse, list(per_mouse$cohort, per_mouse$arm), drop = TRUE),
    function(d) data.frame(cohort = d$cohort[1L], arm = d$arm[1L], mice = nrow(d),
      lipids = d$lipids[1L], mean_gap = mean(d$gap), sd_gap = stats::sd(d$gap),
      stringsAsFactors = FALSE)))
  gap <- gap[order(gap$cohort, gap$arm), ]
  rownames(gap) <- NULL
  # The sex difference of the gap within each cohort and arm pairing, which is what Figure 7F plots.
  gap_sex <- do.call(rbind, lapply(split(per_mouse, paste(per_mouse$cohort, sub("^._", "", per_mouse$arm))),
    function(d) { m <- startsWith(d$arm, "M")
      data.frame(cohort = d$cohort[1L], diet = sub("^._", "", d$arm[1L]),
        male_gap = mean(d$gap[m]), female_gap = mean(d$gap[!m]),
        male_minus_female = mean(d$gap[m]) - mean(d$gap[!m]),
        p = stats::t.test(d$gap ~ m)$p.value, stringsAsFactors = FALSE) }))
  rownames(gap_sex) <- NULL

  size <- table(effects$lipid_class)
  shown <- names(size)[size >= 5L]
  classes <- data.frame(lipid_class = shown, lipids = as.integer(size[shown]),
    b6 = vapply(shown, function(k) mean(effects$b6_effect[effects$lipid_class == k]), 0),
    f1_sd = vapply(shown, function(k) mean(effects$f1_sd_effect[effects$lipid_class == k]), 0),
    f1_wd = vapply(shown, function(k) mean(effects$f1_wd_effect[effects$lipid_class == k]), 0),
    stringsAsFactors = FALSE, row.names = NULL)
  classes$b6_vs_f1_sd_same_direction <- sign(classes$b6) == sign(classes$f1_sd)
  classes <- classes[order(-classes$f1_sd), ]

  cohorts <- data.frame(
    cohort = c(B6_EXPERIMENT, F1_EXPERIMENT),
    mice = c(ncol(b6$x), ncol(f1$x)),
    lipids_passing_qc = c(b6$n_read, f1$n_read),
    lipids_dropped = c(b6$n_dropped, f1$n_dropped),
    shared_with_other = length(shared),
    rt_confirmed_both = sum(rt), stringsAsFactors = FALSE)

  list(cohorts = cohorts, agreement = agreement, agreement_rt = agreement_rt,
    opposite_classes = opposite_classes, gap = gap, gap_sex = gap_sex, classes = classes,
    opposite = opposite, effects = effects, gap_per_mouse = per_mouse)
}

bvf_run <- function(args = commandArgs(TRUE)) {
  validate <- identical(args, "--validate-only")
  if (!validate && (length(args) != 1L || !grepl("^--output=.+$", args)))
    stop("Usage: --output=FRESH_DIR | --validate-only", call. = FALSE)
  paths <- bvf_paths()
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing inputs:\n  ", paste(missing, collapse = "\n  "), call. = FALSE)
  result <- bvf_analysis(paths)
  for (name in c("cohorts", "agreement", "agreement_rt", "opposite_classes", "gap", "gap_sex", "classes"))
    { cat("\n", name, "\n", sep = ""); print(result[[name]], row.names = FALSE, digits = 3) }
  cat("\nopposite (", nrow(result$opposite), " lipids)\n", sep = "")
  print(result$opposite, row.names = FALSE, digits = 3)
  if (validate) return(invisible(result))
  output <- analysis_assert_not_approved_output(sub("^--output=", "", args))
  if (file.exists(output)) stop("Choose a fresh output directory: ", output, call. = FALSE)
  dir.create(file.path(output, "tables"), recursive = TRUE)
  for (name in names(result))
    utils::write.csv(result[[name]], file.path(output, "tables", paste0(name, ".csv")), row.names = FALSE)
  utils::write.csv(analysis_portable_manifest(data.frame(role = names(paths), path = unname(paths),
    sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))),
    file.path(output, "input_sha256.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(output, "sessionInfo.txt"))
  message("Wrote ", length(result), " tables to ", output)
  invisible(result)
}

if (sys.nframe() == 0L) bvf_run()
